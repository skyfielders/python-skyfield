import numpy as np
from skyfield.api import PlanetaryConstants, T0, load
from skyfield.constants import AU_KM, AU_M, DAY_S
from skyfield.positionlib import ICRF
from .fixes import IS_32_BIT

def test_frame_rotation_matrices():
    # To produce the following matrices:
    #
    # import numpy as np
    # import spiceypy as spice
    # from skyfield.constants import DAY_S
    # spice.furnsh('moon_080317.tf')
    # spice.furnsh('moon_pa_de421_1900-2050.bpc')
    # g = np.vectorize(repr)
    # print(g(spice.pxform('J2000', 'MOON_PA', (tdb - T0) * DAY_S)))
    # print(g(spice.sxform('J2000', 'MOON_PA', (tdb - T0) * DAY_S)[3:6,:3]))

    ts = load.timescale()

    pc = PlanetaryConstants()
    pc.read_text(load('moon_080317.tf'))
    pc.read_binary(load('moon_pa_de421_1900-2050.bpc'))
    frame = pc.build_frame_named('MOON_PA_DE421')
    assert frame._matrix is None  # pure segment, with no rotation applied

    # First, a moment when the angle W is nearly zero radians, so all of
    # its precision is available to the trigonometry.

    tdb = T0 - 11150

    desired_rotation = [
        [0.9994150897380264, 0.032310270603926675, 0.011203785852719871],
        [-0.034157426811763446, 0.9272642685944782, 0.37284614304233643],
        [0.0016578894811167893, -0.3730107540024127, 0.9278255379116378],
    ]
    desired_rate = [
        [-9.091699265305538e-08, 2.4682369763316187e-06,
         9.920226874449144e-07],
        [-2.660127501349402e-06, -8.620891007588608e-08,
         -2.930074158824601e-08],
        [4.245963144600506e-10, -5.067878765502927e-10,
         -2.045010122720299e-10],
    ]
    desired_rate = np.array(desired_rate) * DAY_S

    R = frame.rotation_at(ts.tdb_jd(tdb))
    assert abs(R - desired_rotation).max() < 3e-16

    R2, Rv = frame.rotation_and_rate_at(ts.tdb_jd(tdb))
    assert (R == R2).all()
    if IS_32_BIT:
        assert abs(Rv - desired_rate).max() < 3e-26
    else:
        assert abs(Rv - desired_rate).max() < 3e-17

    # Second, a moment when the angle W is more than 2500 radians.

    tdb = T0
    desired_rotation = [
        [0.7840447406961362, 0.5582359944893811, 0.2713787372716964],
        [-0.6203032939745002, 0.7203957219351799, 0.31024800934393754],
        [-0.02230847532023746, -0.41158544468183367, 0.9110981032001678],
    ]
    desired_rate = [
        [-1.6512401259577911e-06, 1.9173507906460613e-06,
         8.265640603882371e-07],
        [-2.0870970217531474e-06, -1.4860137438942676e-06,
         -7.223743806558455e-07],
        [-5.817943897465853e-10, -4.4636767256698343e-10,
         -2.1589045361778893e-10],
    ]
    desired_rate = np.array(desired_rate) * DAY_S

    R = frame.rotation_at(ts.tdb_jd(tdb))
    delta = abs(R - desired_rotation).max()
    assert delta < 2e-13  # a few digits are lost in large W radians?

    R2, Rv = frame.rotation_and_rate_at(ts.tdb_jd(tdb))
    delta = abs(Rv - desired_rate).max()
    assert (R == R2).all()
    print(delta)
    assert delta < 3e-14  # About 13 digits precision.

    # Finally, a frame which is defined by a constant rotation of
    # another frame.

    tdb = T0 - 11150
    desired_rotation = [
        [0.9994268420493244, 0.03186286343877705, 0.011434392191818011],
        [-0.03382833397374688, 0.9272754001640859, 0.37284846261060917],
        [0.0012771890522186643, -0.37302156798771835, 0.927821792481783],
    ]
    desired_rate = [
        [-9.004087820606406e-08, 2.4682648578114788e-06,
         9.920321321295625e-07],
        [-2.660157295439155e-06, -8.539614878340816e-08,
         -2.8974080519384074e-08],
        [4.550211407392054e-10, -1.4469992803332584e-09,
         -5.823780954758093e-10],
    ]
    desired_rate = np.array(desired_rate) * DAY_S

    frame = pc.build_frame_named('MOON_ME_DE421')
    R = frame.rotation_at(ts.tdb_jd(tdb))
    delta = abs(R - desired_rotation)
    if IS_32_BIT:
        assert abs(R - desired_rotation).max() < 2e-16
    else:
        assert abs(R - desired_rotation).max() < 4e-16

    R2, Rv = frame.rotation_and_rate_at(ts.tdb_jd(tdb))
    assert (R == R2).all()
    if IS_32_BIT:
        assert abs(Rv - desired_rate).max() < 2e-18
    else:
        assert abs(Rv - desired_rate).max() < 6e-17

def test_rotating_vector_into_frame():
    et_seconds = 259056665.1855896
    ts = load.timescale()
    t = ts.tdb_jd(T0 + et_seconds / 3600. / 24.0)

    pc = PlanetaryConstants()
    pc.read_text(load('moon_080317.tf'))
    pc.read_binary(load('moon_pa_de421_1900-2050.bpc'))

    # Example from "moon_080317.tf" (the raw vector is taken from a
    # tweaked version of the script in the file that uses "J2000"):

    vector = ICRF(np.array([2.4798273371071659e+05,
                            -2.6189996683651494e+05,
                            -1.2455830876097400e+05]) / AU_KM)
    vector.t = t
    meter = 1e-3

    frame = pc.build_frame_named('MOON_PA_DE421')
    result = vector.frame_xyz(frame)
    assert max(abs(result.km - [379908.634, 33385.003, -12516.8859])) < meter

    relative_frame = pc.build_frame_named('MOON_ME_DE421')
    result = vector.frame_xyz(relative_frame)
    assert max(abs(result.km - [379892.825, 33510.118, -12661.5278])) < meter

def test_horizons_position_of_latitude_longitude_on_moon():
    # This test against HORIZON is low-precision, with agreement only
    # within about 100m.  This is a symptom of the fact that here we are
    # using the recent high-accuracy MOON_ME frame, while HORIZONS says
    # it is using the old "IAU_MOON".  Alas, the NAIF presentation
    # `23_lunar-earth_pck-fk.pdf` says that the worse-case agreement
    # between the frames is 155m and is on average only 76m, so our low
    # agreement here is reasonable.
    #
    # See the file `horizons/moon-from-moon-topos` for the HORIZONS
    # result this test compares against.

    ts = load.timescale()
    t = ts.tdb_jd(2458827.5)

    pc = PlanetaryConstants()
    pc.read_text(load('moon_080317.tf'))
    pc.read_text(load('pck00008.tpc'))
    pc.read_binary(load('moon_pa_de421_1900-2050.bpc'))

    frame = pc.build_frame_named('MOON_ME_DE421')
    assert frame.center == 301

    pt = pc.build_latlon_degrees(frame, 26.3, -46.8)
    assert pt.center == 301

    geometric = pt.at(t)
    assert geometric.center == 301

    # Note that the sign of these two vectors is flipped, since HORIZONS
    # measured the other direction, from the surface to the center.

    want = -1.043588965592271E-05, -3.340834944508400E-06, 3.848560523814720E-06
    meter = 1.0 / AU_M
    assert abs(geometric.xyz.au - want).max() < 101 * meter

    want = 3.480953228580460E-07, -2.173626424774260E-06, -9.429610667799021E-07
    assert abs(geometric.velocity.au_per_d - want).max() < 1.6e-10
    # Is this 4-5 digits of precision all we can expect?  No idea.

def test_observing_earth_from_location_on_moon():
    ts = load.timescale()
    t = ts.utc(2019, 12, 13)

    pc = PlanetaryConstants()
    pc.read_text(load('moon_080317.tf'))
    pc.read_text(load('pck00008.tpc'))
    pc.read_binary(load('moon_pa_de421_1900-2050.bpc'))

    frame = pc.build_frame_named('MOON_ME_DE421')
    assert frame.center == 301

    pt = pc.build_latlon_degrees(frame, 26.3, 313.2)
    assert pt.center == 301

    eph = load('de421.bsp')
    astrometric = (eph['moon'] + pt).at(t).observe(eph['earth'])

    # See the file `horizons/earth-from-moon-topos` for the HORIZONS
    # source of the following `want` values.

    ra, dec, distance = astrometric.radec()
    want = 270.2590484, -22.8079717
    arcsecond = 1.0 / 3600.0
    assert abs(ra.degrees - want[0]) < 0.03 * arcsecond
    assert abs(dec.degrees - want[1]) < 0.03 * arcsecond

    # See the file `horizons/earth-from-moon-topos` for the HORIZONS
    # source of these angles.  TODO: Investigate how we descended from
    # the brilliant sub-arcsecond precision of the previous result to a
    # mere 12 arcseconds of agreement.
    apparent = astrometric.apparent()
    alt, az, distance = apparent.altaz()
    want = 42.0019, 114.9380
    pair = alt.degrees, az.degrees
    assert abs(np.array(want) - pair).max() < 12 * arcsecond

def test_observing_earth_from_location_on_moon_with_time_vector():
    # See the above test for a more thorough blow-by-blow test of this
    # complete operation.  Here, we simply run through it quickly and
    # test only the end result, to see if the operation more thoroughly
    # tested above will also work when given a time vector.

    ts = load.timescale()
    t = ts.utc(2019, 12, [13, 14])

    pc = PlanetaryConstants()
    pc.read_text(load('moon_080317.tf'))
    pc.read_text(load('pck00008.tpc'))
    pc.read_binary(load('moon_pa_de421_1900-2050.bpc'))

    frame = pc.build_frame_named('MOON_ME_DE421')
    pt = pc.build_latlon_degrees(frame, 26.3, 313.2)
    eph = load('de421.bsp')
    astrometric = (eph['moon'] + pt).at(t).observe(eph['earth'])
    apparent = astrometric.apparent()
    alt, az, distance = apparent.altaz()

    want = (42.0019, 40.7411), (114.9380, 116.3859)
    pair = alt.degrees, az.degrees
    arcsecond = 1.0 / 3600.0
    assert abs(np.array(want) - pair).max() < 12 * arcsecond

def test_using_elevation_to_locate_center_of_moon():
    # Test the `elevation_m` parameter by using it to offset a Moon
    # surface location back to the Moon's center.

    ts = load.timescale()
    t = ts.utc(2020, 4, 23)

    eph = load('de421.bsp')
    a1 = eph['moon'].at(t)

    pc = PlanetaryConstants()
    pc.read_text(load('moon_080317.tf'))
    pc.read_text(load('pck00008.tpc'))
    pc.read_binary(load('moon_pa_de421_1900-2050.bpc'))
    frame = pc.build_frame_named('MOON_ME_DE421')

    place = pc.build_latlon_degrees(frame, 26.3, 313.2, -1737400)
    a2 = (eph['moon'] + place).at(t)

    mm = 1e-3
    assert max(abs(a1.xyz.m - a2.xyz.m)) < mm

def test_frame_alias():
    pc = PlanetaryConstants()
    pc.read_text(load('moon_080317.tf'))
    pc.read_binary(load('moon_pa_de421_1900-2050.bpc'))

    f1 = pc.build_frame_named('MOON_PA_DE421')
    f2 = pc.build_frame_named('MOON_PA')

    ts = load.timescale()
    t = ts.tdb_jd(T0)
    assert (f1.rotation_at(t) == f2.rotation_at(t)).all()

def test_unloaded_bpc():
    pc = PlanetaryConstants()
    pc.read_text(load('moon_080317.tf'))
    try:
        pc.build_frame_named('MOON_PA_DE421')
    except LookupError as e:
        assert str(e) == (
            'you have not yet loaded a binary PCK file'
            ' that has a segment for frame 31006'
        )

# Two segments for one frame, like moon_pa_de440_200625.bpc.  Give the
# segments distinct angles and rates so the tests can tell which won.

class _Segment(object):
    body = 31006
    frame = 1

    def __init__(self, start, end, value):
        self.initial_second = start
        self.final_second = end
        self.value = value

    def compute(self, whole, fraction, derivative):
        # Check the conversion to seconds used by jplephem.
        seconds = (whole - T0) * DAY_S
        assert np.all(fraction * DAY_S >= self.initial_second - seconds)
        assert np.all(fraction * DAY_S <= self.final_second - seconds)
        z = whole * 0.0
        angles = np.array([z, z, z + self.value])
        if derivative:
            return angles, angles / DAY_S
        return angles

def _two_segments(left_end=0.0, right_start=0.0):
    pc = PlanetaryConstants()
    pc.read_text(load('moon_080317.tf'))
    a = _Segment(left_end - DAY_S, left_end, 0.1)
    b = _Segment(right_start, right_start + DAY_S, 0.2)
    pc._segment_list.extend([a, b])
    pc._segment_map[a.body] = b
    return pc, a, b

def test_binary_pck_shared_boundary():
    ts = load.timescale()
    pc, a, b = _two_segments()
    frame = pc.build_frame_named('MOON_PA_DE421')
    for day, segment in [(-1, a), (-0.1, a), (0, b), (1, b)]:
        t = ts.tdb_jd(T0 + day)
        expected = pc.build_frame(a.body, _segment=segment)
        assert np.allclose(frame.rotation_at(t), expected.rotation_at(t))

def test_binary_pck_overlap_and_mixed_dates():
    ts = load.timescale()
    pc, a, b = _two_segments(100.0, -100.0)
    frame = pc.build_frame_named('MOON_ME_DE421')
    t = ts.tdb_jd(T0 + np.array([0.5, -0.5, 0.0, -0.5]))
    R, V = frame.rotation_and_rate_at(t)
    assert np.array_equal(R, frame.rotation_at(t))
    for i, segment in enumerate([b, a, b, a]):
        expected = pc.build_frame(31007, _segment=segment)
        r, v = expected.rotation_and_rate_at(t[i])
        assert np.allclose(R[:, :, i], r, rtol=0, atol=1e-15)
        assert np.allclose(V[:, :, i], v, rtol=0, atol=1e-15)

def test_binary_pck_gap():
    ts = load.timescale()
    pc, a, b = _two_segments(-1.0, 1.0)
    frame = pc.build_frame_named('MOON_PA_DE421')
    for day in (0.0, 2.0, [-0.5, 0.0, 0.5]):
        t = ts.tdb_jd(T0 + np.array(day))
        with np.testing.assert_raises(ValueError):
            frame.rotation_at(t)
        with np.testing.assert_raises(ValueError):
            frame.rotation_and_rate_at(t)

def test_binary_pck_split_dates():
    ts = load.timescale()
    boundary = 13447252800.0  # DE440 changeover, JD 2607184.5
    pc, a, b = _two_segments(boundary, boundary)
    frame = pc.build_frame_named('MOON_PA_DE421')
    t = ts.tdb_jd(2607184.0, 0.5 + np.array([-1e-7, 0, 1e-7]) / DAY_S)
    R = frame.rotation_at(t)
    assert np.allclose(R[0, 0], np.cos([0.1, 0.2, 0.2]), rtol=0, atol=1e-15)

def test_binary_pck_float32_midnights():
    # These DE440 dates are exactly representable, even as float32.
    ts = load.timescale()
    stop = 2688976.5
    boundary = (stop - T0 - 1.0) * DAY_S
    pc, a, b = _two_segments(boundary, boundary)
    frame = pc.build_frame_named('MOON_PA_DE421')
    jd = np.array([stop - 2.0, stop - 1.0, stop], dtype=np.float32)
    for dates in (jd, jd[-1]):
        t = ts.tdb_jd(dates)
        expected = ts.tdb_jd(dates.astype(float))
        for method in frame.rotation_at, frame.rotation_and_rate_at:
            assert np.array_equal(method(t), method(expected))

def test_binary_pck_fractional_endpoint():
    ts = load.timescale()
    end, start = 43200.25, 43200.3125
    pc, a, b = _two_segments(end, start)
    frame = pc.build_frame_named('MOON_PA_DE421')
    # Multiplying either fractional day by DAY_S rounds into the gap.
    for fraction, toward in [(end / DAY_S, 1.0), (start / DAY_S, 0.0)]:
        t = ts.tdb_jd(T0, fraction)
        gap = ts.tdb_jd(T0, np.nextafter(fraction, toward))
        for method in frame.rotation_at, frame.rotation_and_rate_at:
            method(t)
            with np.testing.assert_raises(ValueError):
                method(gap)

def test_binary_pck_explicit_segment():
    pc, a, b = _two_segments()
    t = load.timescale().tdb_jd(T0)
    pc._segment_map[a.body] = a  # Workaround from issue #960.
    frame = pc.build_frame_named('MOON_PA_DE421')
    assert np.array_equal(frame.rotation_at(t),
                          pc.build_frame(a.body, _segment=a).rotation_at(t))
