"""What moved between the two discretisations, and by how much."""
import json
from pathlib import Path
import numpy as np

R = json.loads((Path("/tmp/work/case") / "results_upwind.json").read_text())
BOUND = 1.05e-4          # the lower bound on D used by the calibration

a_cn = np.array([r["cn"]["A"] for r in R])
a_up = np.array([r["A"] for r in R])
d_cn = np.array([r["cn"]["D"] for r in R])
d_up = np.array([r["D"] for r in R])
pred = np.array([r["d_numerical"] for r in R])
# A first-order grid can only carry a physical dispersion larger than the
# numerical dispersion it introduces itself. Where it cannot, the fitted
# coefficient collapses onto its lower bound and carries no information.
free = (d_cn > pred) & (d_up > BOUND)

print(f"n = {len(R)} fits, {free.sum()} whose physical dispersion exceeds "
      f"the numerical dispersion of the first-order grid\n")

rel_a = 100 * (a_up - a_cn) / a_cn
print("channel area")
print(f"  median |change|  {np.median(np.abs(rel_a)):.2f} %"
      f"   max {np.max(np.abs(rel_a)):.2f} %")
print(f"  median |change|, dispersion-free fits only "
      f"{np.median(np.abs(rel_a[free])):.2f} %")
v_cn = np.array([r["cn"]["velocity"] for r in R])
v_up = np.array([r["velocity"] for r in R])
print(f"  velocity: median |change| {np.median(np.abs(100*(v_up-v_cn)/v_cn)):.2f} %")

r_cn = np.array([r["cn"]["As_over_A"] for r in R])
r_up = np.array([r["As_over_A"] for r in R])
ok = (r_cn < 5) & (r_up < 5)
print(f"\nstorage ratio (excluding {int((~ok).sum())} unconstrained fits)")
print(f"  median |change|  {np.median(np.abs(100*(r_up[ok]-r_cn[ok])/r_cn[ok])):.1f} %")

drop = d_cn - d_up
print("\ndispersion coefficient")
print(f"  median drop      {np.median(drop[free]):.4f} m2/s"
      f"   ({np.median(100*drop[free]/d_cn[free]):.0f} % of the CN estimate)")
m = np.polyfit(pred[free], drop[free], 1)
r2 = np.corrcoef(pred[free], drop[free])[0, 1] ** 2
print(f"  drop against u dx (1-C) / 2 : slope {m[0]:.3f}"
      f"  intercept {m[1]:+.5f}  R2 {r2:.4f}")
resid = drop[free] - pred[free]
print(f"  drop minus prediction: mean {resid.mean():+.5f}"
      f"  max |.| {np.abs(resid).max():.5f} m2/s")
corr = d_up + pred
rel = 100 * np.abs(corr - d_cn) / d_cn
print(f"  after adding the prediction back: median |difference from CN| "
      f"{np.median(rel[free]):.1f} %")

print("\nfits whose dispersion the first-order grid cannot carry")
for r, f in zip(R, free):
    if not f:
        print(f"  {r['run']} {r['reach']:<8s} CN D {r['cn']['D']:.4f}"
              f"   numerical dispersion of the scheme {r['d_numerical']:.4f}"
              f"   upwind D {r['D']:.4f}")
