# DAESimTreeCell

A perennial, woody plant functional type for
[DAESIM2-Plant](https://github.com/NortonAlex/DAESIM) (Alexander Norton), and a
place to add cell development to it later.

**Status: first working version. The growth rate (`k_prim`) was tuned by hand so that
a planted tree reaches about 10 m tall with a stem of about 10 cm in ten years. Other
tree parameters are first guesses for a eucalypt. Nothing has been fitted to
measurements.**

## What it does

DAESIM2-Plant is called unchanged for the daily physiology: canopy gas exchange,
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
- A three-layer soil water bucket.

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

## Known limits

- One average tree per stand: no seedlings, deaths, competition, fire or grazing.
- Height cannot pass `HD_max` times the stem diameter (100 m per m), so height and
  diameter are not independent.
- No grass competing for water around a young tree.
- No groundwater, and no water running on from upslope.

## Layout

- `src/daesim_treecell/tree.py`: the model
- `examples/run_site.py`: run one site from a weather file
- `tests/`: mass balance, survival, drought and heartwood checks
- `prior/pasture/`: the earlier perennial pasture model, copied from
  `jborevitz/regenpodcast` (`research/daesim-offtake`) for reference

## Licence

Not chosen yet. DAESIM is AGPL-3.0, which matters for how this package can be licensed.
