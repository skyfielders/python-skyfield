from assay import assert_raises
from jplephem.exceptions import OutOfRangeError
from skyfield.api import load
from skyfield import eclipselib

def test_lunar_eclipses_with_multiple_segments():
    ts = load.timescale()
    # DE421 starts in July 1899. Only DE405 can supply the June eclipse,
    # but DE421 should take precedence for the one in December.
    eph = load('de405.bsp')
    eph.segments.extend(load('de421.bsp').segments)
    t, y, details = eclipselib.lunar_eclipses(
        ts.utc(1899, 1, 1), ts.utc(1900, 1, 1), eph,
    )
    assert t.utc_iso() == ['1899-06-23T14:17:09Z', '1899-12-17T01:25:02Z']
    assert list(y) == [2, 1]
    assert len(details['umbral_magnitude']) == 2

    # A gap in coverage should still raise an error.
    with assert_raises(OutOfRangeError):
        eclipselib.lunar_eclipses(ts.utc(1599, 1, 1), ts.utc(1600, 1, 1), eph)

def test_lunar_eclipses():
    # The documentation test already confirms the dates of these two
    # eclipses; here, we confirm that the data structures all match.
    ts = load.timescale()
    eph = load('de421.bsp')

    t0 = ts.utc(2019, 1, 1)
    t1 = ts.utc(2020, 1, 1)
    t, y, details = eclipselib.lunar_eclipses(t0, t1, eph)

    assert len(t) == len(y) == 2
    for name, item in details.items():
        assert len(item) == len(t)
