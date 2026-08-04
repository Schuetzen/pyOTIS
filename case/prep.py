"""Read the Wood Brook breakthrough curves and prepare them for OTIS.

Ten slug injections of sodium chloride were made 250 m above the study
reach between April and November 2021; electrical conductivity was logged
at the start of the control sub-reach, at the boundary between the two
sub-reaches, and at the end of the impact sub-reach. Eight channel-spanning
wood features were installed in the impact sub-reach in June 2021, so the
first four injections are "before" and the last six "after".

Each sub-reach is treated as a separate transport problem, driven by the
measured curve at its upstream end, exactly as in the original study.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

CASE = Path("/mnt/user-data/uploads/pyotis-ems/case/Measured")

# from Howard et al. (2025), Table 1 and Section 2.3
REACH = {
    "control": dict(upstream="Reach_start", downstream="Control_end",
                    length=110.0, width=2.13, depth=0.23, gradient=0.44),
    "impact":  dict(upstream="Control_end", downstream="Impact_end",
                    length=115.0, width=2.18, depth=0.23, gradient=0.15),
}
RUNS = list("ABCDEFGHIJ")
DATES = {"A": "2021-04-20", "B": "2021-05-05", "C": "2021-06-09", "D": "2021-06-15",
         "E": "2021-06-29", "F": "2021-07-20", "G": "2021-07-27", "H": "2021-08-11",
         "I": "2021-09-28", "J": "2021-11-16"}
BEFORE = set("ABCD")          # restoration took place in June 2021

# Discharge measured on the day of each injection and the mass of sodium
# chloride released, from Table S1 of the supporting information to Howard
# et al. (2025). Discharge varies by a factor of four and a half across the
# season, so a seasonal mean would put that variation into the fitted
# channel area instead.
Q_RUN = {"A": 0.00601, "B": 0.00657, "C": 0.00485, "D": 0.00218, "E": 0.00714,
         "F": 0.00378, "G": 0.00659, "H": 0.00253, "I": 0.00355, "J": 0.00985}
MASS_RUN = {"A": 3.0, "B": 3.0, "C": 3.0, "D": 3.0, "E": 12.0,
            "F": 26.0, "G": 13.0, "H": 12.0, "I": 15.0, "J": 10.0}   # kg NaCl


@dataclass
class Curve:
    t: np.ndarray             # seconds since injection
    c: np.ndarray             # background-subtracted signal
    station: str
    run: str

    @property
    def area(self) -> float:
        return float(np.trapezoid(self.c, self.t))

    @property
    def centroid(self) -> float:
        return float(np.trapezoid(self.c * self.t, self.t) / self.area)

    @property
    def peak_time(self) -> float:
        return float(self.t[int(self.c.argmax())])


def load(station: str, run: str) -> Curve | None:
    f = CASE / station / f"{run}.csv"
    if not f.exists():
        return None
    d = pd.read_csv(f, header=None, names=["t", "c"])
    t = d.t.to_numpy(float)
    c = d.c.to_numpy(float)
    # the logger record starts as the signal begins to rise; the lowest few
    # per cent of the record is background
    bg = float(np.percentile(c, 2))
    return Curve(t=t, c=np.clip(c - bg, 0.0, None), station=station, run=run)


def pair(reach: str, run: str):
    cfg = REACH[reach]
    up = load(cfg["upstream"], run)
    dn = load(cfg["downstream"], run)
    if up is None or dn is None:
        return None
    return up, dn, cfg


def discharge(run: str) -> float:
    return Q_RUN[run]


def injected_mass(run: str) -> float:
    """Sodium chloride released, in grams."""
    return MASS_RUN[run] * 1e3


def summary() -> pd.DataFrame:
    rows = []
    for run in RUNS:
        for reach in REACH:
            p = pair(reach, run)
            if p is None:
                continue
            up, dn, cfg = p
            rows.append(dict(
                run=run, date=DATES[run], period="before" if run in BEFORE else "after",
                reach=reach, length=cfg["length"],
                t_up=up.centroid, t_dn=dn.centroid,
                travel=dn.centroid - up.centroid,
                velocity=cfg["length"] / (dn.centroid - up.centroid),
                area_up=up.area, area_dn=dn.area, area_ratio=dn.area / up.area,
                peak_up=float(up.c.max()), peak_dn=float(dn.c.max()),
                n_up=len(up.t), n_dn=len(dn.t),
                Q=discharge(run),
            ))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    df = summary()
    pd.set_option("display.width", 200)
    print(df.to_string(index=False, float_format=lambda v: f"{v:,.4g}"))
    print("\nsurveyed cross-section (width x depth):")
    for k, v in REACH.items():
        print(f"  {k:<8s} {v['width'] * v['depth']:.3f} m2   length {v['length']:.0f} m")
    print("\nmean velocity from centroid travel time:")
    for reach, g in df.groupby("reach"):
        print(f"  {reach:<8s} {g.velocity.mean():.4f} m/s  "
              f"-> advective area Q/u = {(g.Q / g.velocity).mean():.3f} m2")
