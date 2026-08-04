"""Put the Wood Brook fits on the discharge measured for each injection.

The fits in results_flagged.json were made before Table S1 of the supporting
information was available, using the two seasonal mean discharges quoted in
the body of Howard et al. (2025). Table S1 gives the discharge gauged on the
day of every injection; it spans a factor of four and a half, so the mean is
a poor substitute.

Refitting is not necessary. Writing the transient-storage equations with a
constant channel area,

    dC/dt  = -(Q/A) dC/dx + D d2C/dx2 + alpha (Cs - C)
    dCs/dt = alpha (A/As) (C - Cs)

shows that the solution depends on discharge and the two areas only through
the velocity Q/A and the area ratio As/A. Both breakthrough curves are
normalised to unit mass before fitting, so nothing else in the problem
carries a discharge. Replacing Q by kQ therefore maps the optimum exactly
onto A -> kA and As -> kAs and leaves D, alpha, the velocity, the area
ratio, the storage time scale and the goodness of fit untouched.

invariance_check.json holds an independent refit of the control sub-reach
for injection A at the gauged discharge, which reproduces the rescaling to
four decimal places in every parameter.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prep import Q_RUN                                  # noqa: E402

CASE = Path(__file__).resolve().parent
SCALES = ("A", "As")
SCALED_CI = ("ci_A", "ci_As")


def rescale(rec: dict) -> dict:
    k = Q_RUN[rec["run"]] / rec["Q"]
    out = dict(rec)
    out["Q"] = Q_RUN[rec["run"]]
    out["Q_seasonal_mean"] = rec["Q"]
    for key in SCALES:
        out[key] = rec[key] * k
    for key in SCALED_CI:
        out[key] = [v * k for v in rec[key]]
    out["velocity"] = out["Q"] / out["A"]
    return out


def main() -> None:
    src = json.loads((CASE / "results_flagged.json").read_text())
    out = [rescale(r) for r in src]
    (CASE / "results_gauged.json").write_text(json.dumps(out))

    chk = json.loads((CASE / "invariance_check.json").read_text())
    ref = next(r for r in out if r["run"] == chk["run"] and r["reach"] == chk["reach"])
    print("rescaled fit against an independent refit at the gauged discharge")
    print(f"{'':12}{'rescaled':>14}{'refitted':>14}{'ratio':>10}")
    for key in ("A", "As", "D", "alpha", "velocity", "As_over_A", "nse"):
        print(f"{key:<12}{ref[key]:14.6g}{chk[key]:14.6g}{chk[key] / ref[key]:10.4f}")

    print("\nchannel area on the gauged discharge")
    print(f"{'run':>4}{'Q (L/s)':>9}{'A mean-Q':>10}{'A gauged':>10}")
    for r in out:
        if r["reach"] != "control":
            continue
        print(f"{r['run']:>4}{r['Q'] * 1e3:9.2f}"
              f"{r['A'] * r['Q_seasonal_mean'] / r['Q']:10.3f}{r['A']:10.3f}")
    print(f"\nwrote {CASE / 'results_gauged.json'}")


if __name__ == "__main__":
    main()
