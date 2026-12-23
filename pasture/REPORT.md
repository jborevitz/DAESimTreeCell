# How much pasture biomass can be harvested each year? A first DAESim2 estimate for the Monaro

**Bottom line.** In DAESim2, cutting pasture at bolting and when drought sets in takes 40–60% of a year's aboveground growth without reducing plant growth. The real limit is soil carbon. Every harvest rule that takes more than about 40% also cuts the carbon reaching the soil by 30–60%. A fairly safe offtake keeps soil carbon input at 70% or more of the uncut paddock. That means about **35–40% of aboveground growth in the intensive zone and about 30–40% in the extensive zone**. Scaled to the production in our zone model, that is about 3 t DM/ha/yr intensive and 1.1–1.6 t DM/ha/yr extensive. As biochar from the low-N fraction, it is about 1.7 and 0.6–0.7 t CO2/ha/yr before subtracting the soil carbon that is no longer formed.

![Harvest-rule trade-off](results/offtake_tradeoff.png)

Each marker is one harvest rule run over 2011–2024. Moving right takes more biomass. Moving down sends less carbon (litter fall plus root turnover) into the soil. The dashed line is 70% of the uncut input.

## What was run
- **Model.** DAESim2-Plant (NortonAlex/DAESIM, commit 4aa6858) through its own `PlantModuleCalculator`: two-stream 3-layer canopy, LeafGasExchange2, PlantCH2O hydraulics and optimal leaf/root allocation. It was stepped daily from 2010 to 2024 on SILO gridded weather at Nimmitabel (intensive, basalt) and Cooma (extensive). 2010 is spin-up.
- **Changes needed for a perennial pasture.** All of these are in [`pasture.py`](../src/daesim_treecell/pasture.py):
  - one long vegetative phase in place of wheat phenology;
  - a two-layer soil water bucket fed by the model's own transpiration, because DAESim2 takes soil moisture as an input;
  - photosynthesis and transpiration only during daylight;
  - drought and frost senescence driven by the model's leaf water potential factor;
  - a standing-dead pool, so that dry hay exists to be cut;
  - a minimum basal-tiller pool, so the plant can regrow after drought.
- **Calibration.** g1 = 5.25 (C3 grass, Lin et al. 2015). Vcmax is 15 µmol m⁻² s⁻¹ (intensive) and 12 (extensive), standing in for nutrient limitation. Uncut production is still higher than our zone model: 16.3 vs 8.6 t DM/ha/yr intensive and 9.3 vs 3.8 extensive. Treat the shares as the result. The absolute amounts below are rescaled to the zone model.
- **Harvest rules, as you proposed.**
  - Each cut takes leaf and stem down to a residual LAI: 2 for intensive, 1.5 for extensive, plus a test at 1. It also takes 80% of the standing dead. A cut only happens if at least 1 t DM/ha is removable.
  - *Bolting trigger:* thermal time from 1 July reaches the bolting point (750 °Cd intensive, 900 °Cd extensive, which is early November). The clock resets after each cut. Uncut plants go reproductive, with more stem and faster leaf turnover.
  - *Drought trigger:* cumulative daily VPD × (1 − leaf water potential factor) reaches 10 (early) or 25 (late) kPa·d.

## Results (means 2011–2024; files `offtake_summary.csv`, `harvest_events.csv`, `offtake_by_rainfall.csv`)
| Zone | Rule | Cuts/yr | Removed, % of uncut | Removed, zone-scaled t DM/ha | Soil C input, % of uncut | NPP, % of uncut |
|---|---|---|---|---|---|---|
| Intensive | cut at bolting | 2.8 | 52 | 4.5 | 59 | 106 |
| Intensive | early drought trigger | 2.1 | 38 | 3.3 | 70 | 103 |
| Intensive | late drought trigger | 0.7 | 16 | 1.4 | 90 | 104 |
| Intensive | bolting + early drought | 3.6 | 60 | 5.2 | 50 | 104 |
| Intensive | bolting + early drought, residual LAI 1 | 3.2 | 62 | 5.3 | 41 | 97 |
| Extensive | cut at bolting | 2.0 | 42 | 1.6 | 69 | 108 |
| Extensive | early drought trigger | 1.4 | 29 | 1.1 | 79 | 106 |
| Extensive | bolting + early drought | 2.2 | 45 | 1.7 | 64 | 105 |
| Extensive | bolting + early drought, residual LAI 1 | 2.1 | 47 | 1.8 | 56 | 102 |

What stands out:
- **Plant growth is not the limit.** NPP stays within 97–108% of uncut. Cutting at bolting keeps the sward vegetative, raising summer green LAI from 1.6 to 2.3 (intensive) and from 1.1 to 1.5 (extensive).
- **Most of the harvest is dry standing material.** In the intensive bolting rule, 5.4 of 8.4 t DM/ha (model scale) is standing dead, 1.7 is stem and 1.4 is green leaf. Drought-triggered cuts are almost all standing dead. That suits the split you proposed: green leaf to feed, stem and dead to the kiln.
- **Seasons.** Bolting cuts fall in spring and summer, about 1 spring cut and 2 summer cuts per year in the intensive zone. Drought cuts spread into autumn. Dry years still give 5–7 t DM/ha (model scale) in the intensive zone, but the extensive bolting rule gets nothing in some years.
- **Water is not saved here.** Cutting raises transpiration by 20–33 mm/yr and lowers soil evaporation by 15–28 mm/yr. Drainage falls by 2–13 mm. The regrowing vegetative canopy uses water more productively, but it doesn't bank water for later in summer. In this bucket model, the early-cut water saving you hypothesised doesn't appear.
- **Nutrients go out with the hay.** At model scale, the intensive bolting rule exports about 98 kg N, 12 kg P and 82 kg K per ha per year. That is roughly half at zone scale. Concentrations are my assumptions: leaf 2.5/0.30/2.2%, stem 1.2/0.20/1.5%, dead 0.8/0.08/0.5% N/P/K. P and K need replacing (fertiliser, rock dust, or ash returned from the kiln). N needs legumes.
- **The net biochar gain is modest.** Biochar from stem plus dead (40% C retention, 80% persistence) gives 3.7 t CO2/ha/yr for the intensive bolting rule at model scale, about 2 at zone scale. Subtracting the soil carbon no longer formed from forgone litter leaves +1.6 t CO2/ha/yr in 600–800 mm years if 20% of litter C would have become soil carbon. That drops to +0.5 if 30% would have. Dry years can go negative. Pasture biochar alone is nowhere near 10 t CO2/ha/yr. It needs trees and woody residue, ERW, and soil carbon gains alongside.

## Limits
- There is no nitrogen or phosphorus cycle in DAESim2, so lower Vcmax stands in for nutrient limitation, and the extra growth that biochar or rock might enable isn't modelled.
- Even after calibration the model overpredicts production (the bucket is generous: no runoff, small soil evaporation). I trust the shares more than the absolute amounts.
- Soil carbon *input* is tracked, but not soil carbon stock. Whether a 30% cut in input loses soil carbon depends on the soil's current state.
- Standing-dead decay, senescence rates, bolting thermal time and nutrient concentrations are my picks, not fitted. Two sites only, no grazing, no paired-plot data.

## Code
[`pasture.py`](../src/daesim_treecell/pasture.py) is the driver. `run_sweep.py` and `worker.py` set up sites and runs. `analyse_sweep.py` produces the summaries.


## Addendum: improved high-P pasture, about 12 t DM/ha/yr
At your request, Vcmax was lowered to 11.5 µmol m⁻² s⁻¹ at Nimmitabel. Uncut aboveground growth (leaves plus stems, no roots) came out at **13.3 t DM/ha/yr** on average. Years ranged from 2.9 t (2014) to 28.5 t (2022). Offtake below is what each cut removes above the residual, plus 80% of standing dead, in t DM/ha/yr, with **no rescaling**. "10 cm" means residual LAI 1 and "20 cm" means residual LAI 2. Files: `offtake_summary_12t.csv`, `offtake_by_rainfall_12t.csv`.

| Rule | Residual | Cuts/yr | Offtake t DM/ha (range across years) | % of uncut | Green leaf / stem / dead | Soil C input, % of uncut | Biochar t CO2/ha (stem + dead) |
|---|---|---|---|---|---|---|---|
| cut at bolting | 10 cm | 2.4 | 7.7 (1.0–13.9) | 58 | 2.8 / 1.6 / 3.3 | 51 | 2.6 |
| cut at bolting | 20 cm | 2.5 | 6.7 (1.2–14.2) | 51 | 1.4 / 1.3 / 4.0 | 59 | 2.8 |
| early drought trigger | 10 cm | 0.9 | 3.2 (0–9.8) | 24 | 0.2 / 0.3 / 2.8 | 85 | 1.6 |
| early drought trigger | 20 cm | 1.0 | 3.2 (0–8.8) | 24 | 0.0 / 0.0 / 3.1 | 91 | 1.7 |
| bolting + early drought | 10 cm | 2.9 | 8.2 (1.0–13.8) | 62 | 2.9 / 1.7 / 3.6 | 46 | 2.8 |
| bolting + early drought | 20 cm | 2.9 | 7.4 (1.2–14.2) | 56 | 1.4 / 1.4 / 4.7 | 52 | 3.2 |

- **A 10 cm cut takes about 1 t/ha/yr more than a 20 cm cut.** The extra is nearly all green leaf (feed). Biochar feedstock is slightly *lower*, and soil carbon input falls further. For biochar, the 20 cm residual is the better choice.
- **Offtake rises with rainfall.** For bolting + early drought at 20 cm, it is 4.8, 7.6 and 9.0 t DM/ha/yr in years under 600, 600–800 and over 800 mm. Biochar is 2.1, 3.3 and 3.7 t CO2/ha/yr. Assuming 20% of the forgone litter carbon would have become soil carbon, the net is 0.1, 1.3 and 0.8 t CO2/ha/yr.
- NPP stays at 103–111% of uncut. As before, soil carbon input is the binding limit. Only the drought-only rule keeps it at 70% or more, and that takes about 3 t DM/ha/yr.
- Nutrient export at 20 cm: about 83–89 kg N, 10–11 kg P and 71–75 kg K per ha per year for the bolting rules. That rises to 115–122 kg N at 10 cm.

## Revised net biochar carbon, 10-year outlook (replaces the 20% assumption above)
The earlier netting assumed 20% of forgone litter carbon would end up as soil carbon. That figure is too high for a 10-year horizon. Here it is replaced with your figures:
- forgone litter: about 5% retained after 2 years and about 1% at 10–100 years;
- biochar: 35% of feedstock C retained in the char, 90% of that persisting at 100 years.

Biochar feedstock is stem plus standing dead. Units are t CO2/ha/yr, means for 2011–2024. File: `net_biochar_10yr.csv`.

| Zone | Rule | Biochar | Net, 1% litter retention | Net, 5% litter retention | Net in >800 mm years (1%) |
|---|---|---|---|---|---|
| Intensive, 13 t/ha pasture | bolting, 20 cm | 2.8 | 2.7 | 2.3 | 3.2 |
| Intensive, 13 t/ha pasture | bolting + early drought, 20 cm | 3.1 | 3.0 | 2.6 | 3.5 |
| Intensive, 13 t/ha pasture | early drought only, 20 cm | 1.6 | 1.6 | 1.5 | 0.8 |
| Extensive (model scale, about 2.4× zone model) | bolting + early drought | 1.9 | 1.8 | 1.6 | 2.8 |

The forgone litter now costs only 0.1–0.6 t CO2/ha/yr, so nearly all of the biochar carbon counts as net. These numbers do not yet include any benefit from biochar on water holding, pH or growth. Kiln emissions and transport are not deducted.

## Does early leaf harvest save soil water for summer or for trees?
Tested at both sites against no cut, 2012–2024 seasons, with the same model settings as above (intensive at the 13 t/ha setting). "PAW" is plant-available water in the 0–0.8 m (intensive) or 0–0.5 m (extensive) profile. "Drainage" is water leaving the bottom of that profile, i.e. recharge available to deeper tree roots. File: `defoliation_water.csv`.

| Site | Treatment | Offtake t DM/ha | PAW 1 Jan (mm) | Drainage Dec–Mar (mm) | Drainage, whole year | Grass transpiration Dec–Feb | Soil evaporation Dec–Feb | Summer shutdown days |
|---|---|---|---|---|---|---|---|---|
| Intensive | no cut (absolute values) | 0 | 50 | 27 | 93 | 133 | 66 | 14.5 |
| Intensive | one cut to LAI 1, 1 Oct | 2.7 | −2 | −4 | −6 | +39 | −14 | −1.6 |
| Intensive | one cut to LAI 0.5, 1 Oct | 3.3 | +16 | −7 | −11 | +53 | −13 | −4.8 |
| Intensive | one cut to LAI 0.5, 1 Nov | 4.2 | +20 | −2 | −11 | +28 | −3 | −4.9 |
| Intensive | kept at LAI 1 or below, Oct–Jan | 8.0 | **+37** | **+11** | −2 | −20 | +22 | −7.5 |
| Extensive | no cut (absolute values) | 0 | 34 | 43 | 95 | 88 | 82 | 15.3 |
| Extensive | kept at LAI 1 or below, Oct–Jan | 5.8 | +6 | −2 | −10 | +13 | −3 | −2.5 |

- **A single spring cut does not bank water.** The sward regrows within weeks and transpires more over summer (+28 to +53 mm), because the uncut sward is senescing after bolting. Annual drainage falls.
- **Keeping the canopy low right through to January does save water in the intensive zone.** It leaves 37 mm more plant-available water on 1 January and 32 mm more on 1 February. Summer drainage rises by 11 mm on average and by 47 mm in years over 800 mm, which is real recharge for trees. The grass spends 7.5 fewer days in summer shutdown. About half the transpiration saved goes to extra bare-soil evaporation (+22 mm). Whole-year drainage barely changes, because the water saved in summer is used in autumn.
- **Dry years have little to save.** In years under 600 mm, the intensive gain at 1 January is only +3 mm and summer drainage falls.
- **Little effect in the extensive zone.** Its summer canopy is already near LAI 1 and the soil is shallow.
- **Mulch.** If the cut material, or the biochar, stays on the surface as mulch, part of the extra soil evaporation could be avoided. That is not modelled.

## Late dry harvest and the "3 cans to 1 can" rule

Two more rules, at both sites (intensive in the 12 t setting, Vcmax 11.5e-6; file `late_and_cans_rules.csv`, years 2012–2024, model scale, differences against the uncut run):

- **Late dry harvest.** The sward is left to bolt and cure, and only the standing dead is taken, on 1 February or 1 March. Green leaf and stem are not touched.
- **3 cans to 1.** The sward is cut whenever LAI reaches 3, about three beer cans high, and cut down to LAI 1, about one can. The trigger is LAI 2, cut to 0.7, at the extensive site. Cuts are at least 14 days apart. A variant adds a 1 March clean-up cut.

| site | rule | offtake t DM/ha | green leaf | cuts/yr | soil C input % of uncut | net biochar t CO2/ha/yr | PAW 1 Feb, mm | drainage/yr, mm (dry / other years) | shutdown days |
|---|---|---|---|---|---|---|---|---|---|
| intensive | late, dead only, 1 Mar | 2.7 | 0 | 1 | 80 | 1.4 | 0 | 0 / 0 | 0 |
| intensive | late, dead only, 1 Feb | 3.0 | 0 | 1 | 89 | 1.5 | −1.5 | −30 / −22 | +0.6 |
| intensive | drought trigger (earlier) | 3.0 | 0 | 0.9 | 91 | 1.5 | −4 | −31 / −27 | +0.7 |
| intensive | 3 cans to 1 | 6.5 | 3.3 | 3.2 | 38 | 1.5 | +19 (dry +2) | −15 / +53 | −6.2 |
| intensive | 3 cans to 1, + 1 Mar | 7.2 | 3.4 | 4.1 | 30 | 1.8 | +20 (dry +1) | −10 / +54 | −6.9 |
| intensive | bolting + drought (earlier) | 7.3 | 1.4 | 2.9 | 55 | 3.0 | −12 | −30 / −8 | +4.5 |
| extensive | late, dead only, 1 Mar | 1.9 | 0 | 1 | 81 | 0.9 | 0 | 0 / 0 | 0 |
| extensive | 3 cans to 1 | 4.3 | 2.0 | 3.0 | 36 | 1.1 | +10 (dry +5) | +6 / +25 | −5.9 |

Dry years are the driest third of seasons, July to June: up to 654 mm at Nimmitabel and 516 mm at Cooma.

**Late harvest is essentially the default.** A 1 March harvest of cured material changes nothing in the model's water or growth. All it does is take the standing dead that would otherwise fall as litter. It removes 2.7 t (intensive) or 1.9 t (extensive) of dry biomass at model scale and keeps 80% of the uncut soil carbon input. That makes it close to the earlier drought-trigger runs. It saves no water, because the sward has already used the water by the time it cures.

**"3 cans to 1" does save water, but mostly in wet years.**

- Compared with uncut, it leaves 30 mm more plant-available water on 1 January and 19 mm more on 1 February (intensive), and 12 and 10 mm more at the extensive site.
- It gives about 6 fewer days of photosynthetic shutdown.
- It drains 53 mm more a year below the root zone in average and wet years (25 mm extensive). That is the water that could reach trees.
- In the dry third of years the gain is only 1–5 mm on 1 February.
- It takes twice the biomass of a late harvest, but half of that is green leaf. Soil carbon input falls to 36–38% of uncut, and growth falls 1.6–1.8 t.

On net biochar carbon, the rules land in this order: bolting plus drought trigger (3.0 t CO2/ha/yr), 3 cans plus 1 March (1.8), and then 3 cans, late harvest and drought trigger (all about 1.5).

**The trade-off in a sentence.** Short, frequent grazing banks spring water for summer and for deep drainage in normal and wet years. In a drought year the grass is water-limited whatever you do, and letting it cure and harvesting the dry matter late costs nothing. That points to a combined rule: graze 3 cans to 1 through a wet spring, and once it turns dry, stop cutting, let it hay off, and take the cured biomass for char in late summer.

The model has no N or P limitation, no trampling, and no species shift under frequent defoliation, so the growth penalty of frequent cutting is likely understated.
