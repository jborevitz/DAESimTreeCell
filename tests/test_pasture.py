import numpy as np, pandas as pd, pytest
from daesim_treecell import pasture

Z = (0.2, 0.6)

def weather(n=60, rain=2.0):
    d = pd.date_range("2010-10-01", periods=n)
    return pd.DataFrame(dict(Date=d, rain=rain, tmax=22., tmin=8., srad=20., vp=10.))

def sward(rain=2.0, **rule):
    P = pasture.build(-36.51, 149.28, z_horizon=Z, Vcmax=11.5e-6, g1=5.25)
    return P, pasture.run(P, weather(rain=rain), rule=rule)

@pytest.fixture(scope="module")
def uncut(): return sward()
@pytest.fixture(scope="module")
def cut(): return sward(cut_dates=[(11, 1)], lai_res=1.0, min_take_gC=0.)

def test_runs_and_grows(uncut):
    r = uncut[1]
    assert np.isfinite(r[["Cleaf", "Cstem", "Croot", "GPP", "T_mm"]]).all().all() and r.GPP.sum() > 0

def test_water_balance_closes(uncut):
    r = uncut[1]; W = (r.th0*Z[0] + r.th1*Z[1])*1000
    assert np.allclose(W.diff()[1:], (r.rain - r.interc - r.Es_mm - r.T_mm - r.drain)[1:], atol=1e-8)

def test_cut_takes_leaf_and_only_on_its_date(uncut, cut):
    a, b = uncut[1], cut[1]; day = b.Date == "2010-11-01"
    assert b.harv_leaf[day].item() > 0 and b.harv_leaf[~day].sum() == 0 and a.harv_leaf.sum() == 0
    assert b.LAI[day].item() < a.LAI[day].item()

def test_dry_sward_transpires_less(uncut):
    assert sward(rain=0.0)[1].T_mm.sum() < uncut[1].T_mm.sum()
