"""Run every scenario in one or more spec files, four at a time.

    python run_specs.py specs/sweep12__intensive_Nimmitabel_spec.json [more specs...]

Each spec names a site (a key of run_sweep.SITES), DAESim build overrides
("build") and scenarios ("scen": name -> harvest rule for daesim_treecell.pasture.run).
Output: $DAESIM_PASTURE_WORK/.cache/<sweep>/<site>__<scenario>.csv, where
<sweep> is the spec file name before "__". A run whose CSV exists is skipped.
"""
import os, sys, json, multiprocessing as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import worker

def jobs(spec_path):
    sp = json.load(open(spec_path))
    sweep = os.path.basename(spec_path).split("__")[0]
    out = os.path.join(worker.W, ".cache", sweep); os.makedirs(out, exist_ok=True)
    return [dict(site=sp["site"], out=os.path.join(out, f"{sp['site']}__{name}.csv"),
                 build_kw=sp.get("build", {}), rule=rule, last_year=2024)
            for name, rule in sp["scen"].items()]

if __name__ == "__main__":
    J = [j for p in sys.argv[1:] for j in jobs(p)]
    with mp.Pool(min(4, len(J))) as pool:
        r = pool.map(worker.job, J, chunksize=1)
    print(sum(x is not None for x in r), "of", len(J), "runs written")
