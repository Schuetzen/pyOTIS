"""Download one NEON tracer-injection experiment and report whether it can
drive OTIS.

Run this on a machine with internet access. The cloud sandbox cannot reach
data.neonscience.org, so the download has to happen locally; everything
after the download can be done from the written CSVs.

    pip install neonutilities pandas
    python fetch_neon_reaeration.py

The script downloads the reaeration product for one site and a few months,
writes every returned table to CSV, and then checks the six things OTIS
needs from a tracer experiment. The last check is the one that decides
whether the experiment is usable: transient storage is identified from the
falling limb, so the conductivity record has to continue after the
injection stops.

Product DP1.20190.001, "Reaeration field and lab collection", licence CC0.
Discharge may live in the companion product DP1.20193.001, "Salt-based
stream discharge"; set ALSO_DISCHARGE below to fetch it too.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import pandas as pd

DPID = "DP1.20190.001"
DPID_Q = "DP1.20193.001"
ALSO_DISCHARGE = True

SITE = "HOPB"          # a small eastern wadeable stream; try LEWI, KING, CUPE too
START = "2019-06"
END = "2019-09"

OUT = Path("neon_reaeration") / SITE
OUT.mkdir(parents=True, exist_ok=True)

# what OTIS needs -> patterns that might carry it
WANTED = {
    "reach length / station distances": r"distance|stationtoinjection|reachlength|namedlocation",
    "discharge": r"discharge|streamflow|totaldischarge|finaldischarge",
    "channel width or area": r"wettedwidth|width|area",
    "injection design": r"injectiontype|injectate|slug|constantrate|masssalt|injectionrate",
    "injection start / stop time": r"starttime|endtime|stoptime|injectiontime|collectdate",
    "breakthrough curve": r"spcond|conductivity|hobo|bromide|chloride|concentration",
}


def download(dpid: str) -> dict:
    import neonutilities as nu
    print(f"\ndownloading {dpid} for {SITE} {START}..{END}")
    return nu.load_by_product(
        dpid=dpid, site=SITE, startdate=START, enddate=END,
        package="expanded",            # the conductivity logger data is only in expanded
        check_size=False, progress=True,
        token=os.environ.get("NEON_TOKEN"),
    )


def dump(data: dict, tag: str) -> dict[str, pd.DataFrame]:
    frames = {}
    for name, obj in data.items():
        if isinstance(obj, pd.DataFrame) and len(obj):
            frames[name] = obj
            obj.to_csv(OUT / f"{tag}_{name}.csv", index=False)
            print(f"  {name:<42s} {obj.shape[0]:>7d} rows {obj.shape[1]:>3d} cols")
    return frames


def report(frames: dict[str, pd.DataFrame]) -> None:
    print("\n" + "=" * 72)
    print("Can these tables drive OTIS?")
    print("=" * 72)
    for need, pattern in WANTED.items():
        hits = []
        for tname, df in frames.items():
            for col in df.columns:
                if re.search(pattern, col, re.I):
                    hits.append(f"{tname}.{col}")
        mark = "found  " if hits else "MISSING"
        print(f"\n[{mark}] {need}")
        for h in hits[:6]:
            print(f"           {h}")
        if len(hits) > 6:
            print(f"           ... and {len(hits) - 6} more")

    # the decisive check: does the logger record continue past the plateau?
    cond = {n: d for n, d in frames.items()
            if any(re.search(r"spcond|hobo", c, re.I) for c in d.columns)}
    print("\n" + "-" * 72)
    print("Falling limb check")
    print("-" * 72)
    if not cond:
        print("no conductivity time series found in these tables")
        return
    for tname, df in cond.items():
        tcol = next((c for c in df.columns if re.search(r"datetimelogger|collectdate|date", c, re.I)), None)
        ccol = next((c for c in df.columns if re.search(r"spcondlinear|fullrangehobo|spcond", c, re.I)), None)
        if not tcol or not ccol:
            continue
        d = df[[tcol, ccol]].dropna().copy()
        if d.empty:
            continue
        d[tcol] = pd.to_datetime(d[tcol], errors="coerce")
        d = d.dropna().sort_values(tcol)
        c = pd.to_numeric(d[ccol], errors="coerce").to_numpy()
        t = d[tcol].to_numpy()
        base = float(pd.Series(c).head(max(5, len(c) // 20)).median())
        peak = float(c.max())
        rise = peak - base
        if rise <= 0:
            continue
        i_peak = int(c.argmax())
        # how far does the record run after the signal has fallen back
        # to a tenth of its rise?
        tail = c[i_peak:]
        below = (tail - base) < 0.1 * rise
        recovered = bool(below.any())
        span_min = (t[-1] - t[0]) / pd.Timedelta(minutes=1)
        after_peak_min = (t[-1] - t[i_peak]) / pd.Timedelta(minutes=1)
        print(f"\n  {tname}  ({len(d)} points over {span_min:.0f} min)")
        print(f"    background {base:.1f}, peak {peak:.1f} uS/cm, rise {rise:.1f}")
        print(f"    record continues {after_peak_min:.0f} min after the peak")
        print(f"    returns to within 10% of background: {'YES' if recovered else 'NO'}")
        if recovered:
            print("    -> the falling limb is captured; usable for storage estimation")
        else:
            print("    -> the record stops before the tail decays; alpha and As will")
            print("       be weakly identified from this experiment")


def main() -> None:
    frames = dump(download(DPID), "rea")
    if ALSO_DISCHARGE:
        try:
            frames.update(dump(download(DPID_Q), "q"))
        except Exception as exc:
            print(f"  (salt-based discharge product not retrieved: {exc})")
    report(frames)
    print(f"\nCSVs written to {OUT.resolve()}")


if __name__ == "__main__":
    main()
