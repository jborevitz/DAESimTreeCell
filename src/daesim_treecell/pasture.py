"""A perennial C3 pasture on DAESIM2-Plant, with harvest rules and its own two-layer soil water bucket.

build() assembles the DAESIM modules for a site; run() steps the sward day by day.
Separate from the tree model in tree.py: the two share no water, light or carbon.
Scenarios, weather and results are in the repository's pasture/ folder.
"""
import numpy as np, pandas as pd
from daesim.climate import ClimateModule
from daesim.management import ManagementModule
from daesim.plantgrowthphases import PlantGrowthPhases
from daesim.boundarylayer import BoundaryLayerModule
from daesim.leafgasexchange2 import LeafGasExchangeModule2
from daesim.canopygasexchange import CanopyGasExchange
from daesim.plantcarbonwater import PlantModel as PlantCH2O
from daesim.plantallocoptimal import PlantOptimalAllocation
from daesim.canopylayers import CanopyLayers
from daesim.canopyradiation import CanopyRadiation
from daesim.soillayers import SoilLayers
from daesim.plant_1000 import PlantModuleCalculator

PHASES=["germination","vegetative","spike","anthesis","grainfill","maturity"]
BIG=1e9
def build(lat, lon, z_horizon=(0.2,0.6), Vcmax=60e-6, maxLAI=4.0, SLA=0.02, d_r_max=1.0, hc_max=0.3,
          tr_leaf=0.015, tr_stem=0.01, tr_root=0.005, u_stem=0.15, g1=3.0):
    Site=ClimateModule(CLatDeg=lat, CLonDeg=lon, timezone=10)
    Mgmt=ManagementModule(cropType="Wheat", sowingDays=None, sowingYears=None, harvestDays=None, harvestYears=None)
    alloc=[[0.45,u_stem,0.55-u_stem+0.0,0,0]]*6
    alloc=[[0.45,u_stem,1-0.45-u_stem,0.0,0.0] for _ in PHASES]
    tr=[[tr_leaf,tr_stem,tr_root,0.0,0.0] for _ in PHASES]
    Dev=PlantGrowthPhases(phases=PHASES, gdd_requirements=[1,BIG,1,1,1,1], vd_requirements=[0]*6,
                          allocation_coeffs=alloc, turnover_rates=tr)
    BL=BoundaryLayerModule(Site=Site)
    Leaf=LeafGasExchangeModule2(Site=Site, Vcmax_opt=Vcmax, g1=g1)
    Can=CanopyLayers(nlevmlcan=3)
    CanRad=CanopyRadiation(Canopy=Can)
    CGE=CanopyGasExchange(Leaf=Leaf, Canopy=Can, CanopyRad=CanRad)
    Soil=SoilLayers(nlevmlsoil=len(z_horizon), discretise_method="horizon", z_horizon=list(z_horizon))
    CH2O=PlantCH2O(Site=Site, SoilLayers=Soil, CanopyGasExchange=CGE, BoundaryLayer=BL,
                   SLA=SLA, maxLAI=maxLAI, ksr_coeff=1000, Psi_f=-3.5, sf=3.5)
    Alloc=PlantOptimalAllocation(PlantCH2O=CH2O)
    P=PlantModuleCalculator(Site=Site, Management=Mgmt, PlantDev=Dev, PlantCH2O=CH2O, PlantAlloc=Alloc,
                            d_r_max=d_r_max, d_r_maxphase="vegetative", hc_max=hc_max, hc_max_GDDindex=1e-12,
                            downreg_phase=None, specified_phase="spike", remob_phase=["grainfill"],
                            grainfill_phase=["grainfill"], germination_phase="germination")
    # plant_1000 resets k_rl/Vcmax/g1 to stored p1..p3 after every call; store them since downreg is off
    P.p1=CH2O.k_rl; P.p2=Leaf.Vcmax_opt; P.p3=Leaf.g1
    return P

def theta_at_psi(Soil, psi):
    # Campbell: psi = Psi_e*(theta/thetaMax)^-b
    return Soil.soilThetaMax_z*(psi/Soil.Psi_e_z)**(-1.0/Soil.b_soil_z)

def run(P, df, cuts=None, init=(60.,20.,80.), theta_fc=None, theta_init=None, record=True, daylight=True, k_drought=0.03, k_frost=0.02, k_dead=0.01, Q10_Rm=2.0, rule=None, Cl_min=5.0, Cs_min=5.0):
    rule=dict(dict(bolt_frac=None, G_nat=800., stress_thr=None, lai_res=2.0, dead_take=0.8, min_take_gC=45., reprod_stem=0.4, reprod_trmult=2.0, min_gap=30, cut_dates=None, lai_trigger=None), **(rule or {}))
    """df: Date, rain, tmax, tmin, srad(MJ/m2/d), vp(hPa). cuts: dict {date: frac} removing frac of standing leaf+stem.
    Daily explicit Euler using DAESim2 PlantModuleCalculator.calculate; 2-layer soil water bucket."""
    Soil=P.PlantCH2O.SoilLayers; dz=np.asarray(Soil.z_horizon) if Soil.z_horizon is not None else None
    dz=np.array([float(x) for x in Soil.z_horizon])
    th_wp=theta_at_psi(Soil,-3.0)     # lower limit for plant water extraction
    th_fc=theta_at_psi(Soil,-0.10) if theta_fc is None else np.asarray(theta_fc)
    th_ad=0.5*th_wp                   # air-dry limit for soil evaporation (top layer)
    th=th_fc.copy() if theta_init is None else np.asarray(theta_init,float)
    Cd=0.0  # standing dead (senesced leaf+stem not yet fallen to litter), g C m-2
    Cl,Cs,Cr=init; Cseed=0.; GDD=2.0; VD=0.; HTT=0.; Cst=0.; Csb=0.
    cuts=cuts or {}
    Gb=0.0; S=0.0; last_cut=-999; u_stem0=P.PlantDev.allocation_coeffs[1][1]; tr0=list(P.PlantDev.turnover_rates[1]); ncut=0
    out=[]
    Site=P.Site
    for k,row in enumerate(df.itertuples(index=False)):
        d=row.Date; doy=d.dayofyear+0.5; yr=d.year
        # harvest event (same arithmetic as DAESim2 calculate_BioHarvest with 1-day turnover)
        hl=hs=hd=0.0
        f=cuts.get(d,0.0)
        if f>0:
            hl=f*Cl; hs=f*Cs; hd=f*Cd; Cl-=hl; Cs-=hs; Cd-=hd
        # autumn break: development clock resets on 1 Mar if not already reset by a cut
        if d.month==3 and d.day==1: Gb=0.0
        trig=None
        if rule["cut_dates"] and (d.month,d.day) in rule["cut_dates"]: trig="date"
        elif k-last_cut>=rule["min_gap"]:
            if rule["bolt_frac"] is not None and Gb>=rule["bolt_frac"]*rule["G_nat"]: trig="bolt"
            if rule["lai_trigger"] is not None and P.PlantCH2O.SLA*Cl/P.PlantCH2O.f_C>=rule["lai_trigger"]: trig="height"
            if rule["stress_thr"] is not None and S>=rule["stress_thr"]: trig="drought" if trig is None else trig+"+drought"
        if trig:
            LAIu=P.PlantCH2O.SLA*Cl/P.PlantCH2O.f_C
            fr=max(0.0,1-rule["lai_res"]/LAIu) if LAIu>0 else 0.0
            take=fr*Cl+fr*Cs+rule["dead_take"]*Cd
            if take>=rule["min_take_gC"]:
                hl=fr*Cl; hs=fr*Cs; hd=rule["dead_take"]*Cd; Cl-=hl; Cs-=hs; Cd-=hd
                Gb=0.0; S=0.0; last_cut=k; ncut+=1
            else:
                trig=None
        # reproductive behaviour after natural bolting (uncut): more stem, faster leaf turnover
        repro = (Gb>=rule["G_nat"])
        P.PlantDev.allocation_coeffs=[[0.45,(rule["reprod_stem"] if repro else u_stem0),1-0.45-(rule["reprod_stem"] if repro else u_stem0),0.0,0.0] for _ in P.PlantDev.phases]
        P.PlantDev.turnover_rates=[[tr0[0]*(rule["reprod_trmult"] if repro else 1.0),tr0[1],tr0[2],0.0,0.0] for _ in P.PlantDev.phases]
        if daylight:
            sr,sn,ss=Site.solar_day_calcs(yr,doy); dl=float(ss-sr)   # hours of daylight
        else:
            dl=24.0
        Rs=row.srad*1e6/(dl*3600.)   # mean irradiance over daylight hours (W m-2)
        Tmean=0.5*(row.tmin+row.tmax)
        Tday=row.tmax-0.25*(row.tmax-row.tmin) if daylight else Tmean   # daytime mean air temperature
        es=610.8*np.exp(17.27*Tday/(Tday+237.3))   # Pa, at daytime temperature
        RH=min(100.0, (row.vp*100.)/es*100.)
        p=101325.*np.exp(-0.000119*900)  # ~900 m elevation
        co2=420*(p/1e5)*1e-6; o2=209000*(p/1e5)*1e-6
        tlo,thi=(Tday,Tday) if daylight else (row.tmin,row.tmax)
        res=P.calculate(Cl,Cs,Cr,Cseed,GDD,VD,HTT,Cst,Csb, 0.8*Rs,0.2*Rs,tlo,thi,p,RH,co2,o2,2.5,
                        th.copy(),doy,yr,return_diagnostics=True)
        dCl,dCs,dCr,dCseed,dG,dV,dH,dSt,dSb,diag=res
        LAI=diag["LAI"]
        if d.month>=7 or d.month<=2: Gb+=max(diag["DTT"],0.0)    # development clock open Jul-Feb (vernalisation/daylength gate)
        VPD=max(es-row.vp*100.,0)/1000.   # kPa, daytime
        if diag["fPsil"]>0.9: S=0.0
        else: S+=VPD*(1-diag["fPsil"])
        fday=dl/24.0
        GPP=diag["GPP"]*fday; Rm=diag["Rm"]*Q10_Rm**((Tmean-Tday)/10.)         # photosynthesis/transpiration only in daylight; Rm runs 24 h
        NPP,Rg=P.calculate_NPP_RmRgpropto(GPP,Rm)
        tr=P.PlantDev.turnover_rates[1]
        # stress senescence (extension): drought via DAESim2 leaf water potential factor fPsil, frost via Tmin
        sen_x=k_drought*(1-diag["fPsil"])+k_frost*np.clip(-row.tmin/5.,0,1)
        senL=(tr[0]+sen_x)*Cl; senS=(tr[1]+sen_x)*Cs
        dCl=max(diag["u_Leaf"]*NPP,0)-senL; dCs=max(diag["u_Stem"]*NPP,0)-senS; dCr=max(diag["u_Root"]*NPP,0)-tr[2]*Cr
        fall=k_dead*(1+min(row.rain,10)/5.)*Cd   # standing dead falls/decays to surface litter, faster when wet
        Cd=Cd+senL+senS-fall
        E_mm=max(diag["E"],0)*18.015e-3*3600.*dl
        # --- soil water bucket ---
        interc=min(row.rain, 0.2*LAI)
        inf=row.rain-interc
        # Priestley-Taylor PET for soil evaporation
        Ta=(row.tmin+row.tmax)/2; delta=4098*0.6108*np.exp(17.27*Ta/(Ta+237.3))/(Ta+237.3)**2; gam=0.066
        Rn=0.77*row.srad*0.6  # crude net radiation MJ/m2/d
        PET=max(1.26*delta/(delta+gam)*Rn/2.45,0)
        w=(th[0]-th_ad[0])/(th_fc[0]-th_ad[0]); w=np.clip(w,0,1)
        Es=PET*np.exp(-0.5*LAI)*w**2
        # transpiration split by available water x root share
        avail=np.maximum(th-th_wp,0)*dz*1000
        share=np.array([0.6,0.4])[:len(dz)]*avail; share=share/share.sum() if share.sum()>0 else share
        Et=np.minimum(E_mm*share, avail)
        W=th*dz*1000
        W[0]+=inf-Es; W-=Et
        drain=0.0
        for i in range(len(dz)):
            cap=th_fc[i]*dz[i]*1000
            if W[i]>cap:
                ex=W[i]-cap; W[i]=cap
                if i+1<len(dz): W[i+1]+=ex
                else: drain+=ex
        W[0]=max(W[0],th_ad[0]*dz[0]*1000)
        th=W/(dz*1000)
        # --- plant state update (Euler, 1 day) ---
        Cl=Cl+dCl; Cs=Cs+dCs; Cr=max(Cr+dCr,0.01)
        # perennial basal tillers (extension): keep a minimum leaf and stem pool, drawn from root reserves (mass conserved)
        for _ in (0,):
            need=max(Cl_min-Cl,0)+max(Cs_min-Cs,0)
            if need>0 and Cr>need+1:
                Cr-=need; Cl=max(Cl,Cl_min); Cs=max(Cs,Cs_min)
            Cl=max(Cl,0.01); Cs=max(Cs,0.01)
        GDD=min(GDD+dG, 5e8); VD+=dV
        lit=fall
        rlit=P.PlantDev.turnover_rates[1][2]*Cr
        if record:
            out.append(dict(Date=d,Cleaf=Cl,Cstem=Cs,Croot=Cr,LAI=LAI,GPP=GPP,NPP=NPP,Rm=Rm,
                            T_mm=float(Et.sum()),Es_mm=Es,interc=interc,drain=drain,rain=row.rain,
                            th0=th[0],th1=th[-1],fPsil=diag["fPsil"],harv_leaf=hl,harv_stem=hs,harv_dead=hd,Cdead=Cd,trig=(trig if (trig and hl+hs+hd>0) else ''),Gb=Gb,S=S,VPD=VPD,DTT=diag['DTT'],repro=int(repro),u_S=diag['u_Stem'],
                            litter_ag=lit,litter_root=rlit,u_L=diag["u_Leaf"],u_R=diag["u_Root"]))
    return pd.DataFrame(out)
