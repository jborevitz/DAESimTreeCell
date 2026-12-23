
import os, numpy as np, pandas as pd
W=os.environ.get("DAESIM_PASTURE_WORK", os.path.dirname(os.path.abspath(__file__)))
import analyse_water as AW
def soilC_in(o): 
    g=o.groupby("sy"); return (g.litter_ag.sum()+g.litter_root.sum())
def row(site,fn,label,c,cin):
    o=AW.load(fn,site); m=AW.metrics(o); d=m-c; s=o[(o.sy>=2012)&(o.sy<=2024)]; g=s.groupby("sy")
    gl=g.harv_leaf.sum().mean()/45; st=g.harv_stem.sum().mean()/45; dd=g.harv_dead.sum().mean()/45
    fe=(g.harv_stem.sum()+g.harv_dead.sum())
    ci=soilC_in(s)
    r=dict(site=site,rule=label,offtake=gl+st+dd,green_leaf=gl,stem=st,dead=dd,
           cuts_per_yr=(s.trig.fillna("")!="").sum()/13,
           soilCin_pct=100*ci.mean()/cin.mean(),
           biochar_net_tCO2=(fe*0.35*0.9/100*44/12 - (cin-ci)*0.01/100*44/12).mean(),
           dPAW_Jan1=d.PAW_Jan1.mean(),dPAW_Feb1=d.PAW_Feb1.mean(),ddrain_DecMar=d.drain_DecMar.mean(),
           ddrain_DecMar_wet=d[c.rain_JulJun>800].drain_DecMar.mean(),ddrain_year=d.drain_year.mean(),
           dT_DecFeb=d.T_DecFeb.mean(),dEs_DecFeb=d.Es_DecFeb.mean(),dshutdown=d.shutdown_days.mean(),dANPP=d.ANPP.mean())
    return r
def table(site,runs):
    co=AW.load(AW.CTRL[site],site); c=AW.metrics(co); cin=soilC_in(co[(co.sy>=2012)&(co.sy<=2024)])
    return pd.DataFrame([row(site,fn,lab,c,cin) for lab,fn in runs if os.path.exists(fn)])
