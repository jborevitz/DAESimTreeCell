"""DAESimTreeCell: a perennial, woody plant functional type on DAESIM2-Plant.

Physiology (daily): DAESIM2-Plant's canopy gas exchange, soil-root-leaf
hydraulics and marginal leaf/root allocation, with two changes to
water uptake from several soil layers (see TreePlantModel).
Development (slow): a cambium that divides, and a switch that makes each new
cell xylem or phloem. Carbon pools are g C m-2 ground. No phase ever ends.
"""
from dataclasses import dataclass
import contextlib, io
import numpy as np
import pandas as pd
from daesim.climate import ClimateModule
from daesim.boundarylayer import BoundaryLayerModule
from daesim.leafgasexchange2 import LeafGasExchangeModule2
from daesim.canopylayers import CanopyLayers
from daesim.canopyradiation import CanopyRadiation
from daesim.canopygasexchange import CanopyGasExchange
from daesim.soillayers import SoilLayers
from daesim.plantcarbonwater import PlantModel
from daesim.plantallocoptimal import PlantOptimalAllocation


class TreePlantModel(PlantModel):
    """DAESIM2-Plant with two changes to how roots in several soil layers take up water.

    1. Root density uses layer thickness. DAESIM (plantcarbonwater.py, L_v = W_R*f_r/d_soil)
       is passed the depth from the surface to the bottom of the layer, but f_r is the root
       share inside that layer, so its volume is the layer's thickness.
    2. Layers act side by side, so their conductances add up. DAESIM takes a weighted mean,
       so reaching a new layer can lower the total. Each layer counts in proportion to its
       thickness: a plain sum would grow just by slicing the soil more finely.

    D_REF scales the sum so that a single 0.30 m layer gives exactly DAESIM's value, which
    keeps the meaning of ksr_coeff.
    """
    D_REF = 0.30            # m
    layer_thickness = True  # False = DAESIM's depth from surface
    add_layers = True       # False = DAESIM's weighted mean
    _k_total = None

    def soil_root_hydraulic_conductivity(self, W_R, K_s, f_r, d_soil):
        dz = np.diff(np.insert(np.asarray(d_soil, float), 0, 0.0))
        k = super().soil_root_hydraulic_conductivity(W_R, K_s, f_r, dz if self.layer_thickness else d_soil)
        if self.add_layers:
            k = k*dz/self.D_REF                 # now a conductance per layer; DAESIM's weights
            self._k_total = float(np.sum(k))    # for soil water potential follow from it
        return k

    def soil_root_hydraulic_conductance_l(self, K_sr, LAI):
        # DAESIM passes the weighted mean over layers here; use the sum instead
        return super().soil_root_hydraulic_conductance_l(self._k_total if self.add_layers else K_sr, LAI)


@dataclass
class TreeParams:
    """All values are first guesses for a eucalypt woodland tree, not fitted."""
    # stand and stem form
    stems: float = 0.04          # trees m-2 (400 per ha)
    H_max: float = 30.0          # m, where height growth stops
    # yearly cycle, counted from 1 July: grow up, then a warmth trigger, then fatten the stem
    trigger_gdd: float = 1000.0  # degree days above T_gdd since 1 July
    T_gdd: float = 5.0           # deg C
    HD_max: float = 100.0        # tallest height for a given stem diameter (m per m)
    h_up: float = 1.0            # share of new stem volume that is height before the trigger, below HD_max;
                                 # after the trigger all of it is girth
    keep: float = 0.5            # share of new stem that stays as wood; the rest is bark and
                                 # phloem, which turns over (simple mode)
    flower_year: float = 10.0    # age at which the trigger also makes flowers
    u_flower: float = 0.15       # share of growth to flowers and seed after the trigger, once old enough
    form: float = 0.45           # stem volume / (basal area x height)
    rho_wood: float = 6.0e5      # g d.wt m-3
    # leaf and root traits
    SLA: float = 0.008           # m2 g-1
    maxLAI: float = 3.0
    Vcmax: float = 60e-6         # mol m-2 s-1
    g1: float = 3.5              # kPa^0.5
    Psi_f: float = -2.3          # MPa
    sf: float = 3.5              # MPa-1
    tr_leaf: float = 1 / 550.    # d-1
    tr_root: float = 1 / 365.    # d-1, fine roots
    tr_phloem: float = 1 / 365.  # d-1
    k_drought: float = 0.01      # extra leaf loss at full hydraulic closure, d-1
    # hydraulics
    Ks_xylem: float = 166.0      # sapwood conductivity, mol m-1 s-1 MPa-1 (3 kg)
    k_leafroot: float = 0.02     # non-stem plant conductance, mol m-2 leaf s-1 MPa-1
    ring_life: int = 8           # years a ring conducts before becoming heartwood
    lumen_dry: float = 0.4       # conductivity of wood made at zero turgor, relative
    # sugar
    alpha_Rg: float = 0.2        # growth respiration, share of sugar spent
    m_sap: float = 1.0e-4        # sapwood respiration at 25 C, d-1
    k_prim: float = 0.045        # share of sugar offered to leaf+root growth, d-1
    K_sugar: float = 0.25        # sugar concentration at half cambial rate (g C / g C)
    s_max: float = 0.60          # sugar concentration at which photosynthesis halves
    k_phloem: float = 1.0        # root growth supply per phloem C per metre path, m d-1
    alloc_days: float = 60.0     # memory of leaf and root marginal gains, d (0 = DAESIM's daily rule)
    alloc_every: int = 5         # days between updates of those gains (speed)
    u_up: float = 0.50           # stem share of growth before the trigger (simple mode)
    u_fat: float = 0.60          # stem share of growth after the trigger (simple mode)
    # cambium (off = simple tree)
    cambium: bool = False
    div_max: float = 4.0         # cells d-1 per radial file
    cell_diam: float = 20e-6     # m
    psi0_leaf: float = -1.0      # soil water potential stopping leaf/root growth, MPa
    psi0_camb: float = -1.5      # soil water potential stopping cambium, MPa
    T0: float = 5.0              # deg C
    T1: float = 18.0             # deg C
    # xylem/phloem switch, driven by a slow water-status cue
    cue_days: float = 30.0
    p_xyl_dry: float = 0.60
    p_xyl_wet: float = 0.92
    p_mid: float = 0.5
    p_steep: float = 10.0
    # soil
    z: tuple = (0.3, 0.7)        # m: a shallow layer (grass depth) and a deep one for trees
    stones: float = 0.35         # volume holding no water
    psi_fc: float = -0.10        # MPa
    psi_wp: float = -3.0         # MPa
    ksr_coeff: float = 1000.0
    root_z0: float = 0.30        # m, rooting depth at planting (the shallow layer)
    root_zH: float = 1.0         # m deeper per m of height gained since planting, to the bottom of the soil
    root_thickness: bool = True  # root density by layer thickness (False = DAESIM's depth from surface)
    root_sum: bool = True        # add layer conductances (False = DAESIM's weighted mean)
    root_d50: float = 0.40       # m, depth above which half the roots lie (DAESIM's crop default is 0.15)


class TreeModel:
    fC = 0.45

    def __init__(self, lat, lon, elev=900.0, p=None, D0=0.004, H0=0.3, leaf0=2.5, root0=1.5):
        """Defaults are tubestock: D0, H0 in m; leaf0, root0 in g dry weight per tree."""
        self.p = p = p or TreeParams()
        self.elev = elev
        self.site = ClimateModule(CLatDeg=lat, CLonDeg=lon, timezone=10)
        can = CanopyLayers(nlevmlcan=3); can.set_index()
        leaf = LeafGasExchangeModule2(Site=self.site, Vcmax_opt=p.Vcmax, Jmax_opt=1.67*p.Vcmax, g1=p.g1)
        cge = CanopyGasExchange(Leaf=leaf, Canopy=can, CanopyRad=CanopyRadiation(Canopy=can))
        self.soil = SoilLayers(nlevmlsoil=len(p.z), discretise_method="horizon",
                               z_horizon=list(p.z), z_max=float(sum(p.z)))
        self.plant = TreePlantModel(Site=self.site, SoilLayers=self.soil, CanopyGasExchange=cge,
                                BoundaryLayer=BoundaryLayerModule(Site=self.site), SLA=p.SLA,
                                maxLAI=p.maxLAI, ksr_coeff=p.ksr_coeff, root_distr_d50=p.root_d50, SRD=1e6,
                                Psi_f=p.Psi_f, sf=p.sf)
        self.plant.layer_thickness = bool(p.root_thickness)
        self.plant.add_layers = bool(p.root_sum)
        self.alloc = PlantOptimalAllocation(PlantCH2O=self.plant, tr_L=p.tr_leaf, tr_R=p.tr_root)
        self.dz = np.array(p.z) * (1 - p.stones) * 1000            # mm water per unit theta
        self.th_fc, self.th_wp = self.theta(p.psi_fc), self.theta(p.psi_wp)
        self.th = self.th_fc.copy()
        self.H, self.H_start = H0, min(H0, 0.3)                    # planted taller = already rooted deeper
        wood = p.stems * p.rho_wood * p.form * np.pi/4 * D0**2 * H0 * self.fC
        self.rings = [[None, wood, 1.0]]                           # [year, C, relative conductivity]
        self.heart = 0.0
        self.Cl, self.Cr, self.Cp = leaf0*p.stems*self.fC, root0*p.stems*self.fC, 0.1*wood
        self.sugar = 0.15 * (self.Cl + self.Cr + self.Cp)
        self.cue = 1.0
        self.n = 0
        self.gdd = 0.0
        self.start = None
        self.gain = np.array([1.0, 1.0])*1e-3                      # remembered marginal gain/cost

    # --- geometry -----------------------------------------------------------
    def theta(self, psi):
        s = self.soil
        return s.soilThetaMax_z * np.minimum(1, (psi/s.Psi_e_z)**(-1/s.b_soil_z))

    def diameter(self, wood):
        p = self.p
        return np.sqrt(wood/self.fC/p.stems/(p.rho_wood*p.form*np.pi/4*self.H))

    @property
    def sap(self): return sum(r[1] for r in self.rings)

    def stem_conductance(self, H, LAI):
        """Whole-stem conductance per leaf area; each ring conducts as it was built."""
        p = self.p
        area = sum(c*k for _, c, k in self.rings)/self.fC/(p.rho_wood*p.form*H)
        return p.Ks_xylem*area/(H*max(LAI, 1e-5))

    def _quiet(self, f, *a):
        with contextlib.redirect_stdout(io.StringIO()):
            return f(*a)

    # --- one day ------------------------------------------------------------
    def step(self, date, rain, tmax, tmin, srad, vp):
        p, fC = self.p, self.fC
        if self.start is None: self.start = date
        age = (date-self.start).days/365.25
        if date.month == 7 and date.day == 1:                      # new growth ring each winter
            self.gdd = 0.0
            self.rings.append([date.year, 0.0, 1.0])
            if len(self.rings) > p.ring_life:
                self.heart += self.rings.pop(0)[1]
        C0 = self.Cl+self.Cr+self.Cp+self.sap+self.heart+self.sugar
        W0 = (self.th*self.dz).sum()
        doy, yr = date.dayofyear+0.5, date.year
        sr, _, ss = self.site.solar_day_calcs(yr, doy); dl = float(ss-sr)
        sza = float(self.site.solar_calcs(yr, doy)[2])
        Rs = srad*1e6/(dl*3600)
        Tm, Td = 0.5*(tmin+tmax), tmax-0.25*(tmax-tmin)
        es = 610.8*np.exp(17.27*Td/(Td+237.3)); RH = min(100., vp*1e4/es)
        P = 101325*np.exp(-0.000119*self.elev)
        D = self.diameter(self.sap+self.heart); H = self.H
        self.gdd += max(Tm-p.T_gdd, 0)
        fat = self.gdd >= p.trigger_gdd or (date.month < 7 and self.start.year == date.year)
        LAI = min(self.Cl/fC*p.SLA, p.maxLAI)
        zr = min(p.root_z0+p.root_zH*(H-self.H_start), float(sum(p.z)))           # DAESIM ties depth to root mass per m2: a crop rule
        ks = self.stem_conductance(H, LAI)
        self.plant.k_rl = ks*p.k_leafroot/(ks+p.k_leafroot)
        args = (self.Cl/fC, self.Cr/fC, self.th.copy(), Td, Td, RH, 420e-6*P/1e5, 0.209*P/1e5, P, 2.5,
                0.8*Rs, 0.2*Rs, sza, 0.3, 0.5, H, zr)
        o = self._quiet(self.plant.calculate, *args)
        if self.n % max(int(p.alloc_every), 1) == 0:
            mL, mR = self._quiet(self.alloc.calculate, *args)[2:4]
            now = np.maximum([mL/p.tr_leaf, mR/p.tr_root], 0)
            # perennials act on remembered, not today's, gain
            self.gain += (now-self.gain)*min(p.alloc_every/max(p.alloc_days, 1e-9), 1)
        self.n += 1
        tot = self.gain.sum()
        uL, uR = self.gain/tot if tot > 1e-6 else (0.0, 0.0)
        uS = 0.0
        if not p.cambium:                                          # as in DAESIM, unwanted carbon goes to the stem
            uS = (p.u_fat if fat else p.u_up) if tot > 1e-6 else 1.0
            uL, uR = uL*(1-uS), uR*(1-uS)
        gpp, rl, rr, E, fpsi, psil, _, psis = o[:8]
        day, u = dl/24, 12.01*86400/1e6
        live = self.Cl+self.Cr+self.Cp+0.05*self.sap
        s = self.sugar/live                                        # sugar concentration, g C g-1 C
        GPP = gpp*u*day/(1+(s/p.s_max)**4)
        # DAESIM returns root respiration already in g C m-2 d-1; leaf in umol m-2 s-1
        q = 2.0**((Tm-Td)/10)
        Rm = rl*u*(day+(1-day)*q) + rr*q + p.m_sap*self.sap*2.0**((Tm-25)/10)
        self.sugar += GPP-Rm
        short = max(-self.sugar, 0.0); self.sugar = max(self.sugar, 0.0)
        # growth cues
        fT = np.clip((Tm-p.T0)/(p.T1-p.T0), 0, 1)
        fw_l = np.clip(1-psis/p.psi0_leaf, 0, 1); fw_c = np.clip(1-psis/p.psi0_camb, 0, 1)
        self.cue += (fw_c-self.cue)/p.cue_days
        offer = p.k_prim*self.sugar*fT*fw_l*(1-p.alpha_Rg)
        gF = p.u_flower*offer if fat and age >= p.flower_year else 0.0
        offer -= gF
        gL = offer*uL; gR = min(offer*uR, p.k_phloem*self.Cp/max(H, 0.5))
        # cambium: cells per file per day, then carbon over the cambial surface
        fs = s**2/(s**2+p.K_sugar**2)
        cells = p.div_max*fs*fw_c*fT
        surf = p.stems*np.pi*D*H*0.6
        gC = cells*p.cell_diam*surf*p.rho_wood*fC
        room = max(self.sugar*(1-p.alpha_Rg)-gL-gR-gF, 0)*0.5
        if gC > room: cells *= room/gC; gC = room
        if not p.cambium:
            gC, cells = offer*uS, 0.0
        pX = p.p_xyl_dry+(p.p_xyl_wet-p.p_xyl_dry)/(1+np.exp(-p.p_steep*(self.cue-p.p_mid)))
        if not p.cambium: pX = p.keep
        used = (gL+gR+gC+gF)/(1-p.alpha_Rg); self.sugar -= used
        Rg = used*p.alpha_Rg
        ring = self.rings[-1]; new = pX*gC
        kq = p.lumen_dry+(1-p.lumen_dry)*fw_c
        wood0 = self.sap+self.heart
        share = 0.0 if fat or H >= p.HD_max*D else p.h_up*max(1-H/p.H_max, 0)
        if new > 0: self.H = H*(1+new/wood0)**share
        if new > 0: ring[2] = (ring[1]*ring[2]+new*kq)/(ring[1]+new); ring[1] += new
        # turnover; sugar shortfall is met by killing leaf then root
        dL = min((p.tr_leaf+p.k_drought*(1-min(fpsi, 1)))*self.Cl, self.Cl)
        dR, dP = p.tr_root*self.Cr, p.tr_phloem*self.Cp
        self.Cl += gL-dL; self.Cr += gR-dR; self.Cp += (1-pX)*gC-dP
        sL = min(short, 0.9*self.Cl); self.Cl -= sL
        sR = min(short-sL, 0.9*self.Cr); self.Cr -= sR
        unmet = short-sL-sR
        # water bucket
        ic = min(rain, 0.2*LAI); W = self.th*self.dz
        lam = 4098*0.6108*np.exp(17.27*Tm/(Tm+237.3))/(Tm+237.3)**2
        pet = max(1.26*lam/(lam+0.066)*0.46*srad/2.45, 0)
        dry = 0.5*self.th_wp[0]*self.dz[0]; fc = self.th_fc*self.dz
        Es = min(pet*np.exp(-0.5*LAI)*np.clip((W[0]-dry)/(fc[0]-dry), 0, 1)**2, W[0]-dry)
        W[0] += rain-ic-Es
        avail = np.maximum(W-self.th_wp*self.dz, 0)
        top = np.cumsum(p.z)-np.array(p.z); avail = avail*np.clip((zr-top)/np.array(p.z), 0, 1)
        T = min(max(E, 0)*18.015e-3*3600*dl, avail.sum())
        if T > 0: W -= T*avail/avail.sum()
        drain = 0.0
        for i in range(len(W)):
            ex = max(W[i]-fc[i], 0); W[i] -= ex
            if i+1 < len(W): W[i+1] += ex
            else: drain = ex
        self.th = W/self.dz
        C1 = self.Cl+self.Cr+self.Cp+self.sap+self.heart+self.sugar
        lit = dL+dR+dP+gF                                        # flowers are shed as they are made
        return dict(date=date, age=age, fat=fat, D=D, H=H, flower=gF, LAI=LAI, z_root=zr, Cleaf=self.Cl, Croot=self.Cr, Cphloem=self.Cp,
                    Csap=self.sap, Cheart=self.heart, sugar=self.sugar, s=s, GPP=GPP, Rm=Rm, Rg=Rg,
                    litter=lit, T=T, Es=Es, interc=ic, drain=drain, rain=rain, psi_s=psis, psi_l=psil,
                    fpsi=fpsi, k_stem=ks, uL=uL, uR=uR, gL=gL, gR=gR, cells=cells, wood=new,
                    p_xylem=pX, f_sugar=fs, f_water=fw_c, f_temp=fT, unmet=unmet,
                    # deaths to pay a sugar shortfall leave as the respiration they paid for
                    c_err=C1-C0-(GPP-Rm-Rg-lit)-unmet,
                    w_err=W.sum()-W0-(rain-ic-Es-T-drain))

    def run(self, weather):
        """weather: DataFrame with date, rain (mm), tmax, tmin (C), srad (MJ m-2 d-1), vp (hPa)."""
        cols = ["date", "rain", "tmax", "tmin", "srad", "vp"]
        return pd.DataFrame([self.step(*r) for r in weather[cols].itertuples(index=False)])
