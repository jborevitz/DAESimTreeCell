
import os, sys, pandas as pd, time
W=os.environ.get("DAESIM_PASTURE_WORK", os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_sweep as rs
from daesim_treecell import pasture as dp
def job(spec):
    """spec: dict(site, out, build_kw, rule, last_year)"""
    fn=spec["out"]
    if os.path.exists(fn): return fn
    try:
        df=rs.forcing(spec["site"]); df=df[df.Date.dt.year<=spec.get("last_year",2024)]
        kw=dict(rs.SITES[spec["site"]]); kw.update(spec.get("build_kw",{}))
        P=dp.build(**kw); t=time.time()
        o=dp.run(P,df,rule=spec.get("rule")); o.to_csv(fn,index=False)
        print("done",os.path.basename(fn),round(time.time()-t),"s",flush=True); return fn
    except Exception as e:
        print("ERR",fn,repr(e),flush=True); return None
