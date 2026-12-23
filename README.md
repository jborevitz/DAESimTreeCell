# DAESimTreeCell

A perennial, woody plant functional type for
[DAESIM2-Plant](https://github.com/NortonAlex/DAESIM) (Alexander Norton), and a
place to add cell development to it later.

**Status: first working version. The growth rate (`k_prim`) was tuned by hand so that
a planted tree reaches about 10 m tall with a stem of about 10 cm in ten years. Other
tree parameters are first guesses for a eucalypt. Nothing has been fitted to
measurements.**

## What it does

DAESIM2-Plant is called for the daily physiology, with two changes (see below): canopy gas exchange,
the soil-root-leaf water path and the marginal gains of leaf and root. This
package adds what makes a plant a tree:

- A plant that never finishes. There are no crop phases and no harvest.
- A yearly cycle counted from 1 July. The tree grows up (leaves, roots, height) until a
  set amount of warmth has built up (`trigger_gdd`, usually around January), then puts
  its stem growth into girth. This stands in for DAESIM's flowering trigger.
- Half of each year's new stem (`keep`) stays as wood. The other half is bark and
  phloem, which is renewed.
- Real flowers and seed stay off until `flower_year` (10).
- Roots that deepen with the height of the tree. DAESIM sets rooting depth from root
  mass per square metre, which keeps a lone sapling in the topsoil.
- A sugar pool that carries it between good and bad seasons.
- A woody stem built from yearly rings. Young rings carry water (sapwood); rings
  older than `ring_life` become heartwood.
- Stem water conductance worked out from sapwood area and tree height, and passed
  to DAESIM as `k_rl`.
- Phloem, which limits how much sugar reaches the roots.
- Leaf and root shares that follow DAESIM's marginal gains, remembered over about
  60 days rather than followed day by day.
- A two-layer soil water bucket: 0 to 0.3 m, where grass would root, and 0.3 to 1.0 m for
  trees once their roots are deep enough. Change it with `--set z=0.3,0.7`.

Carbon and water balances close every day (`c_err`, `w_err` in the output).

## Two modes

| Mode | Stem growth |
| --- | --- |
| Simple (default) | A set share of growth goes to the stem: `u_up` before the yearly trigger, `u_fat` after it |
| `cambium=True` | Cambial cells divide with sugar, water and warmth, and a switch makes each one xylem or phloem. Experimental |

## Use

```bash
pip install -e ".[test]"
pytest
python examples/run_site.py weather.csv out.csv --lat -36.4 --lon 148.7 --elev 900
```

`weather.csv` needs daily `date, rain (mm), tmax, tmin (C), srad (MJ m-2 d-1), vp (hPa)`.
The first date in the file is the planting date. Change any parameter with
`--set name=value`. Ten years takes about one to two minutes.

## Changes from DAESIM2-Plant: water uptake from several soil layers

Both are in `TreePlantModel` in `tree.py`. The installed DAESIM is not edited. They have
been agreed for this tree model and are still to be discussed with DAESIM's author.

**1. Root density uses layer thickness.** DAESIM works out fine root density as
`L_v = (W_R * f_r) / d_soil`. `f_r` is the share of roots inside one layer and `L_v` is
described as grams of root per cubic metre of soil, so `d_soil` should be the layer's
thickness. The value passed in is the depth from the surface to the bottom of the layer.
The two are equal only in the top layer.

**2. Layers add up.** DAESIM takes a weighted mean of the soil-to-root conductance over
layers. Layers supply the plant side by side, so their conductances add. Each layer counts
in proportion to its thickness, because a plain sum would grow just by slicing the soil
more finely:

    K_sr = sum over layers of  K_s * L_v / ksr_coeff * (thickness / 0.30 m)

A single 0.30 m layer gives exactly DAESIM's value, so grass and crop runs with one 30 cm
layer do not change. Runs with other layers do.

MAESPA (Duursma and Medlyn 2012, doi:10.5194/gmd-5-919-2012) does the same two things:
layer height enters each layer's resistance, and layers are combined in parallel.

Use `--set root_thickness=0 root_sum=0` for DAESIM's version.

## Known limits

- One average tree per stand: no seedlings, deaths, competition, fire or grazing.
- Height cannot pass `HD_max` times the stem diameter (100 m per m), so height and
  diameter are not independent.
- No grass competing for water around a young tree.
- No groundwater, and no water running on from upslope.

## DAESIM version

Pinned to Yasar Adeel's faster branch
([4d889a6](https://github.com/thestochasticman/DAESIM/commit/4d889a6299c18e0c6d8c9ad14956f4b57da1431a)),
which is one commit ahead of Alexander Norton's main (4aa6858). A 150-day tree run gave the
same results on both to rounding error.

## Layout

- `src/daesim_treecell/tree.py`: the model
- `examples/run_site.py`: run one site from a weather file
- `tests/`: mass balance, survival, drought and heartwood checks
- `src/daesim_treecell/pasture.py`: a perennial C3 pasture with harvest rules, a separate
  model from the tree
- `pasture/`: the pasture's scenarios, weather, report and results. See
  [pasture/README.md](pasture/README.md)

## Licence

Copyright (c) 2026 Justin Borevitz. [AGPL-3.0](LICENSE), the same licence as DAESIM, which this package extends. The SILO weather in `pasture/data/silo/` is © State of Queensland, CC BY 4.0.
