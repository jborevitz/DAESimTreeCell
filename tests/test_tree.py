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
