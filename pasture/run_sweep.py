
import os, sys, glob, numpy as np, pandas as pd, multiprocessing as mp, time, json
W=os.environ.get("DAESIM_PASTURE_WORK", os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from daesim_treecell import pasture as dp
C=os.path.join(os.path.dirname(os.path.abspath(__file__)),"data","silo"); OUT=f"{W}/.cache/sweep"; os.makedirs(OUT,exist_ok=True)
SITES={
 "intensive_Nimmitabel": dict(lat=-36.51, lon=149.28, z_horizon=(0.2,0.6), Vcmax=60e-6, maxLAI=4.0),
 "extensive_Cooma":      dict(lat=-36.29, lon=148.97, z_horizon=(0.15,0.35), Vcmax=40e-6, maxLAI=2.5),
}
TIMINGS={"spring_Oct15":(10,15),"earlysummer_Dec1":(12,1),"autumn_Mar1":(3,1)}
FRACS=[0.3,0.5,0.7]
def forcing(site):
    col=site.split("_")[1]
    parts={}
    for v in ["daily_rain","max_temp","min_temp","radiation","vp"]:
        fs=sorted(glob.glob(f"{C}/{v}_*.csv"))
        parts[v]=pd.concat([pd.read_csv(f,parse_dates=["date"]) for f in fs]).set_index("date")[col]
    df=pd.DataFrame(parts).reset_index().rename(columns={"date":"Date","daily_rain":"rain","max_temp":"tmax","min_temp":"tmin","radiation":"srad"})
    return df.dropna().reset_index(drop=True)
def scen_list():
    L=[]
    for s in SITES:
        L.append((s,"control",0.0))
        for t in TIMINGS:
            for f in FRACS: L.append((s,t,f))
    return L
def one(args):
    site,timing,frac=args
    fn=f"{OUT}/{site}__{timing}__{frac}.csv"
    if os.path.exists(fn): return fn
    try:
        df=forcing(site)
        P=dp.build(**SITES[site])
        cuts={}
        if timing!="control":
            m,d=TIMINGS[timing]
            for y in range(2011,2025):
                cuts[pd.Timestamp(y,m,d)]=frac
        t=time.time()
        o=dp.run(P,df,cuts=cuts)
        o.to_csv(fn,index=False)
        print(site,timing,frac,"done",round(time.time()-t),"s",flush=True)
        return fn
    except Exception as e:
        print("ERR",args,repr(e),flush=True); return None
if __name__=="__main__":
    L=scen_list()
    # longest-first not needed; all equal length
    with mp.Pool(4) as p:
        r=p.map(one,L,chunksize=1)
    print(sum(x is not None for x in r),"of",len(L))
