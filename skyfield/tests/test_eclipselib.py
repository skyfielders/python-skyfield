from skyfield.api import load
from skyfield import eclipselib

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


def test_lunar_eclipse_of_2015_04_04_is_total():
    # The eclipse of 2015 April 4 was total, but dropping solar
    # aberration from the closest approach classified it as partial
    # and gave it an umbral magnitude below 1.
    ts = load.timescale()
    eph = load('de421.bsp')

    t0 = ts.utc(2015, 4, 1)
    t1 = ts.utc(2015, 5, 1)
    t, y, details = eclipselib.lunar_eclipses(t0, t1, eph)

    assert y.tolist() == [2]
    umbral_magnitude = details['umbral_magnitude'][0]
    assert abs(umbral_magnitude - 1.0007) < 0.0001
