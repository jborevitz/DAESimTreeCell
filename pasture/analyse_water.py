
import os, numpy as np, pandas as pd
W=os.environ.get("DAESIM_PASTURE_WORK", os.path.dirname(os.path.abspath(__file__)))
WP=0.22046505   # theta at -3 MPa (DAESim2 default Campbell soil), lower limit of plant extraction
DZ={"intensive_Nimmitabel":(0.2,0.6),"extensive_Cooma":(0.15,0.35)}
CTRL={"intensive_Nimmitabel":f"{W}/.cache/sweep12/intensive_Nimmitabel__control.csv","extensive_Cooma":f"{W}/.cache/sweep2/extensive_Cooma__control.csv"}
def load(fn,site):
    o=pd.read_csv(fn,parse_dates=["Date"]); o=o[o.Date.dt.year>=2011].copy()
    dz=DZ[site]; o["PAW"]=(np.maximum(o.th0-WP,0)*dz[0]+np.maximum(o.th1-WP,0)*dz[1])*1000
    o["m"]=o.Date.dt.month; o["sy"]=np.where(o.m>=7,o.Date.dt.year+1,o.Date.dt.year)
    o["ANPP"]=np.maximum(o.NPP,0)*(o.u_L+o.u_S)
    return o
def metrics(o):
    s=o[(o.sy>=2012)&(o.sy<=2024)]
    sm=s[s.m.isin([12,1,2])]; g=s.groupby("sy"); gs=s[s.m.isin([12,1,2,3])].groupby("sy"); g3=sm.groupby("sy")
    return pd.DataFrame(dict(
        rain_JulJun=g.rain.sum(), rain_DecMar=gs.rain.sum(),
        PAW_Jan1=s[(s.m==1)&(s.Date.dt.day==1)].set_index("sy").PAW,
        PAW_Feb1=s[(s.m==2)&(s.Date.dt.day==1)].set_index("sy").PAW,
        drain_DecMar=gs.drain.sum(), drain_year=g.drain.sum(),
        T_DecFeb=g3.T_mm.sum(), Es_DecFeb=g3.Es_mm.sum(), NPP_DecFeb=g3.NPP.sum()/45,
        shutdown_days=g3.fPsil.apply(lambda x:(x<0.3).sum()),
        leafC_Feb28=s[(s.m==2)&(s.Date.dt.day==28)].set_index("sy").Cleaf,
        ANPP=g.ANPP.sum()/45, offtake=(g.harv_leaf.sum()+g.harv_stem.sum()+g.harv_dead.sum())/45))
