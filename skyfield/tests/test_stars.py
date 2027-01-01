from numpy import array, isnan, nan
from numpy.testing import assert_array_equal
from assay import assert_raises
from skyfield import api
from skyfield.data.hipparcos import load_dataframe

def test_dataframe():
    with api.load.open('hip_main.dat.gz') as f:
        df = load_dataframe(f)
    star = api.Star.from_dataframe(df)
    assert repr(star) == 'Star(ra shape=9933, dec shape=9933, ra_mas_per_year shape=9933, dec_mas_per_year shape=9933, parallax_mas shape=9933, epoch shape=9933)'

def test_index_and_slice_stars():
    stars = api.Star.from_dataframe(dict(
        ra_hours=array([1., 2., 3.]),
        dec_degrees=array([10., 20., 30.]),
        epoch_year=array([1991.25, 2000., 2010.]),
        ra_mas_per_year=array([1., 3., 5.]),
        dec_mas_per_year=array([2., 4., 6.]),
        parallax_mas=array([7., 8., nan]),
    ))
    star = stars[-1]
    assert star.ra.hours == 3.
    assert star.dec.degrees == 30.
    assert star.epoch == stars.epoch[-1]
    assert star.ra_mas_per_year == 5.
    assert star.dec_mas_per_year == 6.
    assert isnan(star.parallax_mas)
    assert star.radial_km_per_s == 0.
    assert_array_equal(star._position_au, stars._position_au[:, -1])
    assert_array_equal(star._velocity_au_per_d, stars._velocity_au_per_d[:, -1])

    with assert_raises(TypeError):
        star[0]

    pair = stars[::2]
    assert_array_equal(pair.ra.hours, [1., 3.])
    assert_array_equal(pair.epoch, stars.epoch[::2])
    assert_array_equal(pair._position_au, stars._position_au[:, ::2])
