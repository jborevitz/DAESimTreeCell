"""Run the tree on a daily weather CSV (date,rain,tmax,tmin,srad,vp).
python examples/run_site.py weather.csv out.csv --lat -36.4 --lon 148.7 [--set name=value ...]"""
import argparse, warnings
import pandas as pd
from daesim_treecell import TreeModel, TreeParams
warnings.filterwarnings("ignore")
a = argparse.ArgumentParser(); a.add_argument("weather"); a.add_argument("out")
a.add_argument("--lat", type=float, required=True); a.add_argument("--lon", type=float, required=True)
a.add_argument("--elev", type=float, default=900); a.add_argument("--set", nargs="*", default=[])
k = a.parse_args()
val = lambda v: tuple(float(y) for y in v.split(",")) if "," in v else float(v)   # z=0.3,0.7 sets layers
p = TreeParams(**{n: val(v) for n, v in (x.split("=") for x in k.set)})
w = pd.read_csv(k.weather, parse_dates=["date"])
TreeModel(k.lat, k.lon, k.elev, p).run(w).to_csv(k.out, index=False)
