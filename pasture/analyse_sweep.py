
import os, glob, json, numpy as np, pandas as pd
W=os.environ.get("DAESIM_PASTURE_WORK", os.path.dirname(os.path.abspath(__file__))); D=f"{W}/.cache/sweep2"
FC=0.45
# tissue nutrient concentrations (% of DM) -- assumptions, typical temperate pasture values
NUT={"leaf":dict(N=2.5,P=0.30,K=2.2),"stem":dict(N=1.2,P=0.20,K=1.5),"dead":dict(N=0.8,P=0.08,K=0.5)}
CHAR_C_RET=0.40; PERSIST=0.80   # zone-model central values
ZONE_ANPP={"intensive_Nimmitabel":(15,150),"extensive_Cooma":(8,150)}  # zone model WUE kg DM/ha/mm, threshold mm
def load(site,sc):
    o=pd.read_csv(f"{D}/{site}__{sc}.csv",parse_dates=["Date"])
    o=o[o.Date.dt.year>=2011].copy(); o["y"]=o.Date.dt.year; o["m"]=o.Date.dt.month
    o["ANPP"]=np.maximum(o.NPP,0)*(o.u_L+o.u_S)
    return o
def season(m): return {12:"summer",1:"summer",2:"summer",3:"autumn",4:"autumn",5:"autumn",6:"winter",7:"winter",8:"winter"}.get(m,"spring")
def summarise(site):
    spec=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"specs",f"sweep2__{site}_spec.json")))
    scs=[s for s in spec["scen"] if os.path.exists(f"{D}/{site}__{s}.csv")]
    c=load(site,"control"); cy=c.groupby("y")
    ctrl=dict(NPP=cy.NPP.sum().mean(),ANPP=cy.ANPP.sum().mean(),root=c[c.y>=2020].Croot.mean(),
              soilC=(cy.litter_ag.sum()+cy.litter_root.sum()).mean(),T=cy.T_mm.sum().mean(),Es=cy.Es_mm.sum().mean(),
              drain=cy.drain.sum().mean(),LAIsum=c[c.m.isin([12,1,2])].LAI.mean(),rain=cy.rain.sum().mean())
    wue,thr=ZONE_ANPP[site]; zone_anpp=(wue*(cy.rain.sum()-thr)).mean()/1000   # t DM/ha/yr
    rows=[]; events=[]
    for sc in scs:
        o=load(site,sc); g=o.groupby("y")
        hl=g.harv_leaf.sum().mean(); hs=g.harv_stem.sum().mean(); hd=g.harv_dead.sum().mean()
        tdm=lambda gc: gc/FC/100.   # g C m-2 -> t DM ha-1
        off=tdm(hl+hs+hd)
        ev=o[o.trig.fillna("")!=""]
        for r in ev.itertuples(): events.append(dict(site=site,scen=sc,date=r.Date,season=season(r.m),trig=r.trig,take_tDM=tdm(r.harv_leaf+r.harv_stem+r.harv_dead)))
        nut={k:sum(tdm(x)*1000*NUT[p][k]/100 for x,p in ((hl,"leaf"),(hs,"stem"),(hd,"dead"))) for k in "NPK"}  # kg/ha/yr
        lowN=tdm(hs+hd)   # stem + standing dead = biochar feedstock (low N); green leaf -> feed
        bc_co2=lowN*FC*CHAR_C_RET*PERSIST*44/12
        yr_off=g.apply(lambda x:(x.harv_leaf.sum()+x.harv_stem.sum()+x.harv_dead.sum())/FC/100)
        rows.append(dict(site=site,scenario=sc,cuts_per_yr=len(ev)/14,
            offtake_tDM=off,offtake_min=yr_off.min(),offtake_max=yr_off.max(),
            share_of_uncut_ANPP=off/tdm(ctrl["ANPP"]),
            green_leaf_tDM=tdm(hl),stem_tDM=tdm(hs),dead_tDM=tdm(hd),
            NPP_vs_ctrl=g.NPP.sum().mean()/ctrl["NPP"],ANPP_vs_ctrl=g.ANPP.sum().mean()/ctrl["ANPP"],
            root_vs_ctrl=o[o.y>=2020].Croot.mean()/ctrl["root"],
            soilCinput_vs_ctrl=(g.litter_ag.sum()+g.litter_root.sum()).mean()/ctrl["soilC"],
            T_mm=g.T_mm.sum().mean(),dT_mm=g.T_mm.sum().mean()-ctrl["T"],dEs_mm=g.Es_mm.sum().mean()-ctrl["Es"],
            ddrain_mm=g.drain.sum().mean()-ctrl["drain"],summerLAI=o[o.m.isin([12,1,2])].LAI.mean(),
            N_kg=nut["N"],P_kg=nut["P"],K_kg=nut["K"],biochar_feed_tDM=lowN,biochar_tCO2=bc_co2,
            zone_scaled_offtake_tDM=off/tdm(ctrl["ANPP"])*zone_anpp,
            zone_scaled_biochar_tCO2=bc_co2/tdm(ctrl["ANPP"])*zone_anpp))
    return pd.DataFrame(rows), pd.DataFrame(events), ctrl, zone_anpp
