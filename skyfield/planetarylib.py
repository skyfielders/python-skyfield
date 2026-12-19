# -*- coding: utf-8 -*-
"""Open a BPC file, read its angles, and produce rotation matrices."""

from numpy import (array, asarray, broadcast_arrays, cos, empty, inf, nan,
                   nextafter, ones, result_type, sin, where)
from jplephem.pck import DAF, PCK
from .constants import ASEC2RAD, AU_KM, DAY_S, T0, tau
from .data import text_pck
from .functions import _T, mxv, mxm, mxmxm, rot_x, rot_y, rot_z
from .units import Angle, Distance
from .vectorlib import VectorFunction

_TEXT_MAGIC_NUMBERS = b'KPL/FK', b'KPL/PCK'
_NAN3 = array((nan, nan, nan))
_halftau = tau / 2.0
_quartertau = tau / 4.0

class PlanetaryConstants(object):
    """Planetary constants manager.

    You can use this class to build working models of Solar System
    bodies by loading text planetary constant files and binary
    orientation kernels.  For a full description of how to use this, see
    :doc:`planetary`.

    """
    def __init__(self):
        self.variables = {}
        self._binary_files = []
        self._segment_list = []
        self._segment_map = {}

    def __repr__(self):
        r = []
        a = r.append
        a('PlanetaryConstants')
        a('  {} key-values in .variables dict'.format(len(self.variables)))
        a('  {} segments loaded'.format(len(self._segment_list)))
        for segment in self._segment_list:
            a('    {}'.format(segment))
        return '\n'.join(r)

    @property
    def assignments(self):  # deprecated original name for the variables dict
        return self.variables

    def read_text(self, file):
        """Read frame variables from a KPL/FK file.

        Appropriate files will typically have the extension ``.tf`` or
        ``.tpc`` and will define a series of names and values that will
        be loaded into this object's ``.variables`` dictionary.

        >>> from skyfield.api import load
        >>> pc = PlanetaryConstants()
        >>> pc.read_text(load('moon_080317.tf'))
        >>> pc.variables['FRAME_31006_NAME']
        'MOON_PA_DE421'

        """
        file.seek(0)
        try:
            if not file.read(7).startswith(_TEXT_MAGIC_NUMBERS):
                raise ValueError('file must start with one of the patterns:'
                                 ' {0}'.format(_TEXT_MAGIC_NUMBERS))
            text_pck.load(file, self.variables)
        finally:
            file.close()

    def read_binary(self, file):
        """Read binary segments descriptions from a DAF/PCK file.

        Binary segments live in ``.bpc`` files and predict how a body
        like a planet or moon will be oriented on a given date.

        """
        file.seek(0)
        if file.read(7) != b'DAF/PCK':
            raise ValueError('file must start with the bytes "DAF/PCK"')
        pck = PCK(DAF(file))
        self._binary_files.append(pck)
        for segment in pck.segments:
            self._segment_list.append(segment)
            self._segment_map[segment.body] = segment

    def _get_assignment(self, key):
        """Do .variables[key] but with a pretty exception on failure."""
        try:
            return self.variables[key]
        except KeyError:
            e = ValueError(_missing_name_message.format(key))
            e.__cause__ = None
            raise e

    def build_frame_named(self, name):
        """Given a frame name, return a :class:`Frame` object."""
        integer = self._get_assignment('FRAME_{0}'.format(name))
        return self.build_frame(integer)

    def build_frame(self, integer, _segment=None):
        """Given a frame integer code, return a :class:`Frame` object."""
        center = self._get_assignment('FRAME_{0}_CENTER'.format(integer))
        spec = self.variables.get('TKFRAME_{0}_SPEC'.format(integer))
        if spec is None:
            matrix = None
        else:
            if spec == 'ANGLES':
                angles = self.variables['TKFRAME_{0}_ANGLES'.format(integer)]
                axes = self.variables['TKFRAME_{0}_AXES'.format(integer)]
                units = self.variables['TKFRAME_{0}_UNITS'.format(integer)]
                scale = _unit_scales[units]
                matrix = 1,0,0, 0,1,0, 0,0,1
                matrix = array(matrix)
                matrix.shape = 3, 3
                for angle, axis in list(zip(angles, axes)):
                    rot = _rotations[axis]
                    matrix = mxm(rot(angle * scale), matrix)
            elif spec == 'MATRIX':
                matrix = self.variables['TKFRAME_{0}_MATRIX'.format(integer)]
                matrix = array(matrix)
                matrix.shape = 3, 3
            else:
                raise NotImplementedError('spec %r not yet implemented' % spec)
            relative = self.variables['TKFRAME_{0}_RELATIVE'.format(integer)]
            integer = self.variables['FRAME_{0}'.format(relative)]

        if _segment is None:
            segment = self._segment_map.get(integer)
        else:
            segment = _segment

        if segment is None:
            raise LookupError('you have not yet loaded a binary PCK file that'
                              ' has a segment for frame {0}'.format(integer))
        if _segment is None:
            segments = [s for s in self._segment_list if s.body == integer]
            # Respect existing workarounds that pin an earlier segment
            # by hand in _segment_map (see issue #960).
            if len(segments) > 1 and segments[-1] is segment:
                return _MultiSegmentFrame(center, segments, matrix)
        _check_base_frame(segment)
        return Frame(center, segment, matrix)

    def build_latlon_degrees(self, frame, latitude_degrees, longitude_degrees,
                             elevation_m=0.0):
        """Build an object representing a location on a body's surface."""
        lat = Angle.from_degrees(latitude_degrees)
        lon = Angle.from_degrees(longitude_degrees)
        radii = self._get_assignment('BODY{0}_RADII'.format(frame.center))
        if not radii[0] == radii[1] == radii[2]:
            raise ValueError('only spherical bodies are supported,'
                             ' but the radii of this body are: %s' % radii)
        au = (radii[0] + elevation_m * 1e-3) / AU_KM
        distance = Distance(au)
        return PlanetTopos.from_latlon_distance(frame, lat, lon, distance)

_rotations = None, rot_x, rot_y, rot_z
_unit_scales = {'ARCSECONDS': ASEC2RAD}
_missing_name_message = """unknown planetary constant {0!r}

You should either use this object's `.read_text()` method to load an
additional "*.tf" PCK text file that defines the missing name, or
manually provide a value by adding the name and value to the this
object's `.variables` dictionary."""

class Frame(object):
    """Planetary constants frame, for building rotation matrices."""

    def __init__(self, center, segment, matrix):
        self.center = center
        self._segment = segment
        self._matrix = matrix

    def _compute(self, t, derivative):
        if derivative:
            return self._segment.compute(t.whole, t.tdb_fraction, True)
        return self._segment.compute(t.tdb, 0.0, False)

    def rotation_at(self, t):
        """Return the rotation matrix for this frame at time ``t``."""
        ra, dec, w = self._compute(t, False)
        R = mxm(rot_z(-w), mxm(rot_x(-dec), rot_z(-ra)))
        if self._matrix is not None:
            R = mxm(self._matrix, R)
        return R

    def rotation_and_rate_at(self, t):
        """Return rotation and rate matrices for this frame at time ``t``.

        The rate matrix returned is in units of angular motion per day.

        """
        components, rates = self._compute(t, True)
        ra, dec, w = components
        radot, decdot, wdot = rates

        R = mxm(rot_z(-w), mxm(rot_x(-dec), rot_z(-ra)))

        zero = w * 0.0
        ca = cos(w)
        sa = sin(w)
        u = cos(dec)
        v = -sin(dec)

        domega0 = wdot + u * radot
        domega1 = ca * decdot - sa * v * radot
        domega2 = sa * decdot + ca * v * radot

        drdtrt = array((
            (zero, domega0, domega2),
            (-domega0, zero, domega1),
            (-domega2, -domega1, zero),
        ))

        dRdt = mxm(drdtrt, R)

        if self._matrix is not None:
            R = mxm(self._matrix, R)
            dRdt = mxm(self._matrix, dRdt)

        return R, dRdt * DAY_S

def _check_base_frame(segment):
    if segment.frame != 1:
        raise ValueError('only PCK segments relative to J2000 are supported')

class _MultiSegmentFrame(Frame):
    """A frame whose binary PCK segments can cover different dates."""

    def __init__(self, center, segments, matrix):
        Frame.__init__(self, center, segments[-1], matrix)
        self._segments = segments

    def _compute(self, t, derivative):
        # In float32 even an exact midnight can lose minutes when
        # converted to seconds, both here and inside segment.compute().
        whole, fraction = t.whole, t.tdb_fraction
        dtype = result_type(whole, fraction, float)
        whole, fraction = asarray(whole, dtype), asarray(fraction, dtype)
        seconds = (whole - T0) * DAY_S

        def covers(s):
            # Express each boundary in the same fractional days as the
            # input.  Multiplying back to seconds can round into a gap.
            return ((fraction >= (s.initial_second - seconds) / DAY_S)
                    & (fraction <= (s.final_second - seconds) / DAY_S))

        def compute(s, whole, fraction):
            _check_base_frame(s)
            # Only after selection, guard against jplephem multiplying
            # the fraction back into seconds and rounding outside the
            # segment.  Move only such endpoints one step inward.
            seconds = (whole - T0) * DAY_S
            extra = fraction * DAY_S
            early = extra < s.initial_second - seconds
            late = extra > s.final_second - seconds
            if (early | late).any():
                toward = where(early, inf, where(late, -inf, fraction))
                fraction = nextafter(fraction, toward)
            return s.compute(whole, fraction, derivative)

        message = 'no binary PCK segment for frame {} covers the requested time'
        # SPICE gives later segments (and later files) priority.
        if not t.shape:
            for s in reversed(self._segments):
                if covers(s):
                    return compute(s, whole, fraction)
            raise ValueError(message.format(self._segments[0].body))

        whole, fraction = broadcast_arrays(whole, fraction)
        pending = ones(whole.shape, dtype=bool)
        angles = empty((3,) + whole.shape)
        if derivative:
            rates = empty(angles.shape)
        for s in reversed(self._segments):
            mask = pending & covers(s)
            if not mask.any():
                continue
            result = compute(s, whole[mask], fraction[mask])
            if derivative:
                angles[:, mask], rates[:, mask] = result
            else:
                angles[:, mask] = result
            pending[mask] = False
            if not pending.any():
                break
        if pending.any():
            raise ValueError(message.format(self._segments[0].body))
        return (angles, rates) if derivative else angles

class PlanetTopos(VectorFunction):
    """Location that rotates with the surface of another Solar System body.

    The location can either be on the surface of the body, or in some
    other fixed position that rotates with the body's surface.

    """
    def __init__(self, frame, position_au):
        self.center = frame.center
        self._frame = frame
        self._position_au = position_au

    @classmethod
    def from_latlon_distance(cls, frame, latitude, longitude, distance):
        r = array((distance.au, 0.0, 0.0))
        r = mxv(rot_z(longitude.radians), mxv(rot_y(-latitude.radians), r))

        self = cls(frame, r)
        self.latitude = latitude
        self.longitude = longitude
        return self

    @property
    def target(self):
        # When used as a vector function, this planetary geographic
        # location computes positions from the planet's center to
        # itself.  (This is a property, rather than an attribute, to
        # avoid a circular reference that delays garbage collection.)
        return self

    def _at(self, t):
        # Since `_position_au` has zero velocity in this reference
        # frame, velocity includes a `dRdt` term but not an `R` term.
        R, dRdt = self._frame.rotation_and_rate_at(t)
        r = mxv(_T(R), self._position_au)
        v = mxv(_T(dRdt), self._position_au)
        return r, v, None, None

    def rotation_at(self, t):
        """Compute the altazimuth rotation matrix for this location’s sky."""
        R = mxmxm(
            # TODO: Figure out how to produce this rotation directly
            # from _position_au, to support situations where we were not
            # given a latitude and longitude.  If that is not feasible,
            # then at least cache the product of these first two matrices.
            rot_y(_quartertau - self.latitude.radians),
            rot_z(_halftau - self.longitude.radians),
            self._frame.rotation_at(t),
        )
        # TODO:
        # Can clockwise be turned into counterclockwise through any
        # possible rotation?  For now, flip the sign of y so that
        # azimuth reads north-east rather than the other direction.
        R[1] *= -1
        return R
