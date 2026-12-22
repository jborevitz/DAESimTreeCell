import numpy as np, pandas as pd, pytest
from daesim_treecell import TreeModel, TreeParams

def weather(n=400, rain=2.0):
    d = pd.date_range("2010-07-01", periods=n)
    s = np.cos(2*np.pi*(d.dayofyear-15)/365)
    return pd.DataFrame(dict(date=d, rain=rain, tmax=18+8*s, tmin=5+6*s, srad=16+8*s, vp=10+3*s))

@pytest.fixture(scope="module", params=[False, True], ids=["simple", "cambium"])
def mode(request): return TreeParams(cambium=request.param)
@pytest.fixture(scope="module")
def wet(mode): return TreeModel(-36.4, 148.7, p=mode, D0=0.05, H0=4.5, leaf0=3300, root0=2800).run(weather())
@pytest.fixture(scope="module")
def dry(mode): return TreeModel(-36.4, 148.7, p=mode, D0=0.05, H0=4.5, leaf0=3300, root0=2800).run(weather(rain=0.0))

def test_mass_balance(wet, dry):
    for r in (wet, dry):
        assert r.c_err.abs().max() < 1e-8 and r.w_err.abs().max() < 1e-8

def test_survives_past_one_year_and_makes_wood(wet):
    assert wet.Cleaf.iloc[-1] > 5 and wet.D.iloc[-1] > wet.D.iloc[0]

def test_drought_stops_wood(wet, dry):
    assert dry.wood.iloc[-60:].sum() < 0.05*wet.wood.iloc[-60:].sum()

def test_heartwood_forms():
    m = TreeModel(-36.4, 148.7, p=TreeParams(ring_life=1)); r = m.run(weather(20))
    assert r.Cheart.iloc[-1] > 0


def test_height_waits_after_trigger(wet):
    f = wet[wet.fat.astype(bool)]
    assert f.groupby(f.date.dt.year).H.agg(lambda x: x.max()-x.min()).max() < 1e-6 or len(f) == 0

def test_flowers_off_before_year_ten(wet):
    assert wet.flower.sum() == 0


def plant(z, **k): return TreeModel(-36.4, 148.7, p=TreeParams(z=z, **k)).plant

def test_root_density_uses_layer_thickness():
    """Layers 0.2, 0.3, 0.5 m thick; conductance is proportional to root density."""
    f, K, bottom, z = np.array([.5, .3, .2]), np.full(3, 10.0), [0.2, 0.5, 1.0], (.2, .3, .5)
    new = plant(z, root_sum=False).soil_root_hydraulic_conductivity(100., K, f, bottom)
    old = plant(z, root_sum=False, root_thickness=False).soil_root_hydraulic_conductivity(100., K, f, bottom)
    assert np.allclose(new/old, [1.0, 0.5/0.3, 1.0/0.5])

def uptake(z, theta=0.25, d_r=1.0, **k):
    """Whole-plant outputs of DAESIM's calculate; last item is soil-to-root conductance per leaf area."""
    return plant(z, **k).calculate(200., 100., np.full(len(z), theta), 25., 25., 50., 42e-5*.9, .209*.9, 9e4, 2.5,
                                   500., 100., 30., .3, .5, 5., d_r)

def test_single_30cm_layer_matches_daesim():
    a, b = uptake((.3,), d_r=.3), uptake((.3,), d_r=.3, root_sum=False, root_thickness=False)
    assert np.allclose([float(np.squeeze(x)) for x in a], [float(np.squeeze(x)) for x in b])

def test_slicing_the_soil_does_not_change_uptake():
    assert np.isclose(uptake((.3, .7))[-1], uptake((.15, .15, .2, .2, .3))[-1])
    # DAESIM's rule does depend on slicing
    k = dict(root_sum=False, root_thickness=False)
    assert not np.isclose(uptake((.3, .7), **k)[-1], uptake((.15, .15, .2, .2, .3), **k)[-1], rtol=.05)

def test_deep_wet_layer_helps():
    """Dry topsoil over wet subsoil: roots that reach the wet layer raise conductance."""
    args = (25., 25., 50., 42e-5*.9, .209*.9, 9e4, 2.5, 500., 100., 30., .3, .5, 5.)
    m = plant((.3, .7)); th = np.array([.12, .30])
    assert m.calculate(200., 100., th, *args, 1.0)[-1] > 5*m.calculate(200., 100., th, *args, .3)[-1]
