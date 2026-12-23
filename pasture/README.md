# DAESim2 pasture: how much hay can come off without mining the soil

A driver that runs the DAESim2-Plant crop model as a perennial Monaro pasture,
under harvest rules (cut at bolting, cut on drought stress, graze "3 cans to 1
can", fixed-date cuts, late dry-matter harvest), with a two-layer soil water
bucket underneath. It was built to estimate the sustainable biomass offtake by
zone and season for biochar, and to ask whether early defoliation saves soil
water for summer or lets summer rain drain deeper to trees.

Results and the full reasoning are in [REPORT.md](REPORT.md). Result tables and
the trade-off figure are in [`results/`](results/).

This is a coupling, not a calibrated pasture model. DAESim2 has no pasture
calibration, so the absolute yields are high (see Limits). Read the outputs as
comparisons between harvest rules at one site.

## What it uses from DAESim2

[DAESim2-Plant](https://github.com/NortonAlex/DAESIM) (Norton et al.) at commit
`4aa6858` (9 Dec 2025), unmodified. The driver calls DAESim's own
`PlantModuleCalculator` each day: the three-layer two-stream canopy,
`LeafGasExchangeModule2` (Farquhar photosynthesis with Medlyn stomatal
conductance), `PlantCH2O` plant hydraulics and `PlantOptimalAllocation`.

Settings that differ from DAESim's wheat defaults:

| setting | value | why |
|---|---|---|
| phenology | one long vegetative phase (gdd 1, 1e9, 1, 1, 1, 1) | perennial, no sowing or harvest reset |
| `g1` (Medlyn stomatal slope, kPa^0.5) | 5.25 | C3 grass, Lin et al. (2015) |
| `Vcmax_opt` | 15e-6 (intensive, about 16 t ANPP), 11.5e-6 (the "12 t" improved high-P setting), 12e-6 (extensive) mol m⁻² s⁻¹ | brought uncut yield down from about 36 t DM/ha |
| max LAI | 4 (intensive), 2.5 (extensive) | |
| root zone | 0–0.2 and 0.2–0.6 m (intensive), 0–0.15 and 0.15–0.35 m (extensive) | |
| SLA | 0.02 m² gC⁻¹ | |
| turnover | leaf 0.015, stem 0.01, root 0.005 d⁻¹ | |
| `p1`–`p3` | set explicitly | with no down-regulation phase DAESim resets `k_rl`, `Vcmax` and `g1` to `None` |

## What this driver adds (not part of DAESim2)

- **Soil water.** DAESim takes soil moisture as a forcing. Here a two-layer
  bucket is filled by rain, emptied by DAESim's own transpiration (split by root
  fraction) and Priestley–Taylor soil evaporation under the canopy, and drains
  from the top layer to the second and out of the bottom above field capacity.
- **Day length.** Photosynthesis and transpiration are scaled by
  daylength/24, VPD is daytime VPD, and maintenance respiration runs 24 h with
  Q10 = 2.
- **Senescence.** Drought senescence `k_drought × (1 − fPsil)`, frost
  senescence, and a standing-dead pool that decays at 0.01 d⁻¹.
- **Basal tiller floor.** Leaf and stem never fall below 5 gC m⁻², drawn
  from roots, so the plant cannot collapse to zero and stay there.
- **Bolting.** A thermal-time clock runs July to February and resets on 1
  March. At `G_nat` °C·d (750 intensive, 900 extensive) the sward turns
  reproductive: 40% of new growth goes to stem and leaf turnover doubles.
- **Drought stress index.** `S += VPD × (1 − fPsil)` daily, reset once fPsil
  is back above 0.9.
- **Harvest rules.** A cut takes leaf and stem down to a residual LAI (2 is
  about 20 cm, 1 is about 10 cm) plus 80% of standing dead. Triggers: bolting
  (`bolt_frac × G_nat`), drought stress (`stress_thr`), LAI reaching a
  height (`lai_trigger`, the "3 beer cans" rule), or fixed dates
  (`cut_dates`). A cut resets the bolting clock and the stress index.

## Run it

```bash
pip install -e .        # from the top of the repository
cd pasture
python run_specs.py specs/sweep12__intensive_Nimmitabel_spec.json
```

The package pins a faster DAESim branch (4d889a6). The report's results were made with
Alexander Norton's main (4aa6858). Two 3-year runs (Nimmitabel 2010-2012, Cooma 2017-2019)
agreed on both to rounding error, with the same cut days.

`DAESIM_PASTURE_WORK` sets where `.cache/<sweep>/` outputs go (default: this
folder). Each 15-year run takes 20 to 30 minutes on one core; `run_specs.py`
runs four at a time and skips runs whose CSV already exists.

| file | what it does |
|---|---|
| [`pasture.py`](../src/daesim_treecell/pasture.py) | `build()` assembles the DAESim modules for a site; `run()` steps the plant, the bucket and the harvest rule day by day and returns a daily table (carbon pools, GPP, NPP, LAI, transpiration, soil evaporation, drainage, layer water contents, fPsil, harvest by leaf, stem and dead, litter, trigger) |
| `run_sweep.py` | sites and `forcing()`, which reads the SILO point files |
| `worker.py`, `run_specs.py` | one run per scenario from a spec file, in parallel |
| `specs/` | every scenario run for the report, by sweep: `sweep2` main rules, `sweep12` the 12 t setting, `sweepW` early defoliation and water, `sweepL` late dry harvest and "3 cans to 1" |
| `analyse_sweep.py` | offtake and its leaf, stem and dead split; NPP and soil carbon input against the uncut control; N, P and K export; zone scaling by rainfall |
| `analyse_water.py`, `compare_rules.py` | plant available water on 1 January and 1 February, summer drainage, shutdown days, and net biochar carbon against the control |

## Climate data

`data/silo/` holds SILO gridded daily rain, maximum and minimum temperature,
radiation and vapour pressure, 2010–2024, at Nimmitabel (−36.51, 149.28),
Cooma (−36.29, 148.97) and Bombala (−36.91, 149.24), taken from the SILO open
data NetCDF files on AWS. SILO is © State of Queensland, CC BY 4.0.

## Limits

- No pasture calibration: uncut ANPP is about twice the zone estimate
  (intensive 16.3 against 8.6 t DM/ha/yr; extensive 9.3 against 3.8). The
  report rescales offtake fractions to zone yields by rainfall.
- No nitrogen or phosphorus cycle: nutrient export is computed afterwards from
  tissue concentrations, and growth does not respond to it.
- Soil carbon is counted as litter input, not simulated. The report's biochar
  netting assumes 1–5% of litter carbon persists at 10 years, against about
  0.35 × 0.9 of harvested carbon kept as char.
- One perennial C3 sward; no species mix, no grazing animals, no trees.

## Citation

DAESim2: Norton, A. et al. DAESim2-Plant, https://github.com/NortonAlex/DAESIM,
and the accompanying bioRxiv preprint (Norton, Borevitz et al.).
