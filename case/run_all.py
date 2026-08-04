"""Fit every Wood Brook sub-reach and injection."""
from __future__ import annotations
import json, time
from pathlib import Path
import numpy as np
from otis_fit import fit
from prep import RUNS, REACH, DATES, BEFORE

out = []
t0 = time.time()
for run in RUNS:
    for reach in REACH:
        s = time.time()
        try:
            r = fit(reach, run)
        except Exception as exc:
            print(f"{reach:>8s} {run}: FAILED {exc}", flush=True)
            continue
        if r is None:
            print(f"{reach:>8s} {run}: no data", flush=True)
            continue
        r["date"] = DATES[run]
        r["period"] = "before" if run in BEFORE else "after"
        out.append(r)
        print(f"{reach:>8s} {run} ({r['period']:>6s}): "
              f"A={r['A']:.4f} D={r['D']:.4f} As={r['As']:.4f} "
              f"alpha={r['alpha']:.3e} As/A={r['As_over_A']:.3f} "
              f"{'storage ok' if r['storage_identified'] else 'STORAGE NOT IDENTIFIED'} "
              f"NSE={r['nse']:.4f}  [{time.time()-s:.0f}s]", flush=True)
Path("results.json").write_text(json.dumps(out))
print(f"\n{len(out)} fits in {time.time()-t0:.0f} s -> results.json")
