"""Benchmark PyOTIS against the original Fortran OTIS executable.

The benchmark is intentionally end-to-end: each timing includes process
startup, input parsing, numerical solution, and writing the standard OTIS
output files.  Each run uses a fresh copy of the example directory so the
original examples are never modified.
"""

from __future__ import annotations

import argparse
import csv
import os
import stat
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import psutil


ROOT = Path(__file__).resolve().parents[1]
BUILD_DIR = ROOT / "benchmarks" / "build" / "fortran"
WORK_DIR = ROOT / "benchmarks" / "work"
RESULTS_DIR = ROOT / "benchmarks" / "results"
FORTRAN_EXE = BUILD_DIR / "otis.exe"


@dataclass(frozen=True)
class Case:
    key: str
    label: str
    source_dir: Path
    note: str


CASES = [
    Case(
        key="app3_decay",
        label="App. 3\nDecay",
        source_dir=ROOT / "examples" / "app3",
        note="single reach, first-order decay",
    ),
    Case(
        key="app1_chloride",
        label="App. 1\nCl",
        source_dir=ROOT / "examples" / "app1",
        note="Uvas Creek conservative chloride",
    ),
    Case(
        key="app2_strontium",
        label="App. 2\nSr + sorp.",
        source_dir=ROOT / "examples" / "app2",
        note="Uvas Creek strontium with sorption",
    ),
    Case(
        key="app7_green_cl",
        label="App. 7\nGreen Cl",
        source_dir=ROOT / "demo" / "app7" / "cl",
        note="Green Creek unsteady chloride",
    ),
    Case(
        key="app4_unsteady",
        label="App. 4\nUnsteady",
        source_dir=ROOT / "examples" / "app4",
        note="Huey Creek unsteady flow",
    ),
]


SHARE_SOURCES = [
    "bcchange",
    "conser",
    "decomp",
    "distance",
    "dynamic",
    "error",
    "error2",
    "error3",
    "flowinit",
    "getline",
    "header.generic",
    "init",
    "input1",
    "input2",
    "input3",
    "input4",
    "input5",
    "input6",
    "input7",
    "inputq",
    "matrix",
    "openfile2",
    "openin",
    "outinit",
    "output",
    "outputss",
    "preproc",
    "preproc1",
    "preproc2",
    "preproc3",
    "qainit",
    "qchange",
    "qsteady",
    "qunsteady",
    "qweights",
    "react",
    "readq",
    "setstop",
    "settype",
    "ssconc",
    "ssdiff",
    "steady",
    "substit",
    "update",
    "weights",
    "wtavg",
    "yinterp",
    "saven",
]

OTIS_SOURCES = [
    "closef",
    "input",
    "ldainit",
    "main",
    "maininit",
    "mainrun",
    "openfile",
    "outputqc",
]


def compile_fortran(force: bool = False) -> None:
    """Compile the original Fortran OTIS forward solver with gfortran."""
    if FORTRAN_EXE.exists() and not force:
        return
    gfortran = shutil.which("gfortran")
    if not gfortran:
        raise RuntimeError("gfortran was not found on PATH")

    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    files = [ROOT / "src" / "share" / f"{name}.f" for name in SHARE_SOURCES]
    files += [ROOT / "src" / "otis" / f"{name}.f" for name in OTIS_SOURCES]

    cmd = [
        gfortran,
        "-O3",
        "-std=legacy",
        "-fallow-argument-mismatch",
        "-fno-automatic",
        "-I",
        str(ROOT / "src" / "otis"),
        "-I",
        str(ROOT / "src" / "share"),
        "-o",
        str(FORTRAN_EXE),
        *map(str, files),
    ]
    subprocess.run(cmd, cwd=ROOT, check=True)


def process_tree_rss(proc: psutil.Process) -> int:
    rss = 0
    try:
        rss += proc.memory_info().rss
        for child in proc.children(recursive=True):
            try:
                rss += child.memory_info().rss
            except psutil.Error:
                pass
    except psutil.Error:
        pass
    return rss


def run_measured(cmd: list[str], cwd: Path) -> tuple[float, float]:
    """Run a subprocess and return wall time in seconds and peak RSS in MiB."""
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "PYTHONPATH": str(ROOT),
        }
    )
    start = time.perf_counter()
    popen = subprocess.Popen(
        cmd,
        cwd=cwd,
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
    )
    proc = psutil.Process(popen.pid)
    peak_rss = 0
    while popen.poll() is None:
        peak_rss = max(peak_rss, process_tree_rss(proc))
        time.sleep(0.001)
    peak_rss = max(peak_rss, process_tree_rss(proc))
    _, stderr = popen.communicate()
    elapsed = time.perf_counter() - start
    if popen.returncode != 0:
        raise RuntimeError(
            f"Command failed with exit code {popen.returncode}: {' '.join(cmd)}\n{stderr}"
        )
    return elapsed, peak_rss / (1024.0 * 1024.0)


def copy_case(case: Case, engine: str, repeat: int) -> Path:
    target = WORK_DIR / f"{engine}_{case.key}_{repeat:03d}"
    if target.exists():
        def onexc(func, path, exc_info):
            os.chmod(path, stat.S_IWRITE)
            func(path)

        shutil.rmtree(target, onexc=onexc)
    shutil.copytree(case.source_dir, target)
    return target


def pyotis_cmd(control_file: Path) -> list[str]:
    code = (
        "import sys; "
        f"sys.path.insert(0, {str(ROOT)!r}); "
        "from pyotis.otis import run_otis; "
        f"run_otis({str(control_file)!r})"
    )
    return [sys.executable, "-c", code]


def collect_metadata(case: Case) -> dict[str, float | int | str]:
    sys.path.insert(0, str(ROOT))
    from pyotis.config import read_control_file
    from pyotis.io_utils import read_param_file

    ctrl = read_control_file(str(case.source_dir / "control.inp"))
    sim, reach, grid, *_ = read_param_file(ctrl["param_file"])
    nsteps = 1
    if sim.tstep > 0:
        nsteps = int(round((sim.tfinal - sim.tstart) / sim.tstep))
    work_units = int(grid.imax * max(nsteps, 1) * max(sim.nsolute, 1))
    return {
        "nseg": int(grid.imax),
        "nsolute": int(sim.nsolute),
        "nsteps": int(nsteps),
        "work_units": work_units,
        "tstart": float(sim.tstart),
        "tfinal": float(sim.tfinal),
        "tstep": float(sim.tstep),
    }


def summarise(values: list[float]) -> tuple[float, float]:
    arr = np.array(values, dtype=float)
    return float(np.median(arr)), float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0


def run_benchmarks(repeats: int, warmups: int, force_compile: bool) -> list[dict[str, object]]:
    compile_fortran(force=force_compile)
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, object]] = []
    for case in CASES:
        meta = collect_metadata(case)
        timings: dict[str, list[float]] = {"Fortran": [], "PyOTIS": []}
        memory: dict[str, list[float]] = {"Fortran": [], "PyOTIS": []}

        total = warmups + repeats
        for i in range(total):
            keep = i >= warmups

            f_work = copy_case(case, "fortran", i)
            f_time, f_mem = run_measured([str(FORTRAN_EXE)], f_work)
            if keep:
                timings["Fortran"].append(f_time)
                memory["Fortran"].append(f_mem)

            p_work = copy_case(case, "pyotis", i)
            p_time, p_mem = run_measured(pyotis_cmd(p_work / "control.inp"), p_work)
            if keep:
                timings["PyOTIS"].append(p_time)
                memory["PyOTIS"].append(p_mem)

        for engine in ("Fortran", "PyOTIS"):
            med_time, sd_time = summarise(timings[engine])
            med_mem, sd_mem = summarise(memory[engine])
            rows.append(
                {
                    "case": case.key,
                    "label": case.label.replace("\n", " "),
                    "engine": engine,
                    "time_s_median": med_time,
                    "time_s_sd": sd_time,
                    "peak_rss_mib_median": med_mem,
                    "peak_rss_mib_sd": sd_mem,
                    "repeats": repeats,
                    "warmups": warmups,
                    "note": case.note,
                    **meta,
                }
            )

    return rows


def write_csv(rows: list[dict[str, object]]) -> Path:
    path = RESULTS_DIR / "benchmark_pyotis_fortran.csv"
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return path


def paired_rows(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    paired = []
    by_case: dict[str, dict[str, dict[str, object]]] = {}
    for row in rows:
        by_case.setdefault(str(row["case"]), {})[str(row["engine"])] = row
    for case in CASES:
        f = by_case[case.key]["Fortran"]
        p = by_case[case.key]["PyOTIS"]
        paired.append(
            {
                "case": case.key,
                "label": case.label.replace("\n", " "),
                "note": case.note,
                "nseg": f["nseg"],
                "nsteps": f["nsteps"],
                "nsolute": f["nsolute"],
                "work_units": f["work_units"],
                "fortran_time": f["time_s_median"],
                "pyotis_time": p["time_s_median"],
                "speed_ratio": float(p["time_s_median"]) / float(f["time_s_median"]),
                "fortran_mem": f["peak_rss_mib_median"],
                "pyotis_mem": p["peak_rss_mib_median"],
            }
        )
    return paired


def write_latex(rows: list[dict[str, object]]) -> Path:
    path = RESULTS_DIR / "benchmark_pyotis_fortran_table.tex"
    pairs = paired_rows(rows)
    with path.open("w", encoding="utf-8") as f:
        f.write("\\begin{table}[htbp]\n")
        f.write("\\centering\n")
        f.write("\\caption{End-to-end benchmark of PyOTIS and the original Fortran OTIS solver. ")
        f.write("Times are medians over repeated runs on the same workstation; memory is peak RSS.}\n")
        f.write("\\label{tab:benchmark_pyotis_fortran}\n")
        f.write("\\resizebox{\\textwidth}{!}{%\n")
        f.write("\\begin{tabular}{lrrrrrrr}\n")
        f.write("\\toprule\n")
        f.write("Case & Seg. & Steps & Work units & Fortran (s) & PyOTIS (s) & RSS F/P (MiB) & Py/For \\\\\n")
        f.write("\\midrule\n")
        for row in pairs:
            work = int(row["work_units"])
            f.write(
                f"{row['label'].replace(' App.', ' App.')} & "
                f"{int(row['nseg']):,} & {int(row['nsteps']):,} & "
                f"{work:,} & {float(row['fortran_time']):.4f} & "
                f"{float(row['pyotis_time']):.4f} & "
                f"{float(row['fortran_mem']):.1f}/{float(row['pyotis_mem']):.1f} & "
                f"{float(row['speed_ratio']):.1f}$\\times$ \\\\\n"
            )
        f.write("\\bottomrule\n")
        f.write("\\end{tabular}\n")
        f.write("}\n")
        f.write("\\end{table}\n")
    paper_table = ROOT / "paper" / "benchmark_pyotis_fortran_table.tex"
    if paper_table.parent.exists():
        shutil.copy2(path, paper_table)
    paper_tables_table = ROOT / "paper" / "tables" / "benchmark_pyotis_fortran_table.tex"
    if paper_tables_table.parent.exists():
        shutil.copy2(path, paper_tables_table)
    return path


def plot_results(rows: list[dict[str, object]]) -> Path:
    import re
    pairs = paired_rows(rows)
    # Shorten to "App 1", "App 2", etc.
    labels = [re.sub(r'App\.?\s*(\d+).*', r'App \1',
                     str(row["label"]).replace('\n', ' '))
              for row in pairs]
    x = np.arange(len(labels))
    width = 0.36

    fortran_time = np.array([float(row["fortran_time"]) for row in pairs])
    pyotis_time = np.array([float(row["pyotis_time"]) for row in pairs])
    fortran_mem = np.array([float(row["fortran_mem"]) for row in pairs])
    pyotis_mem = np.array([float(row["pyotis_mem"]) for row in pairs])
    work = np.array([float(row["work_units"]) for row in pairs])

    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "DejaVu Serif", "Computer Modern Roman"],
            "font.size": 16,
            "axes.labelsize": 16,
            "axes.titlesize": 16,
            "xtick.labelsize": 15,
            "ytick.labelsize": 15,
            "legend.fontsize": 14,
            "axes.linewidth": 0.8,
            "lines.linewidth": 1.6,
            "grid.color": "0.85",
            "grid.linewidth": 0.5,
            "grid.linestyle": ":",
            "grid.alpha": 0.7,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 4.6), constrained_layout=True)

    ax = axes[0]
    ax.bar(x - width / 2, fortran_time, width, color="#4C78A8", label="Fortran OTIS")
    ax.bar(x + width / 2, pyotis_time, width, color="#F58518", label="PyOTIS")
    ax.set_yscale("log")
    ax.set_ylabel("Wall time (s)")
    ax.set_xticks(x, labels, rotation=35, ha="right")
    ax.set_title("(a)", loc="left", fontweight="bold")

    ax = axes[1]
    ax.bar(x - width / 2, fortran_mem, width, color="#4C78A8")
    ax.bar(x + width / 2, pyotis_mem, width, color="#F58518")
    ax.set_ylabel("Peak RSS (MiB)")
    ax.set_xticks(x, labels, rotation=35, ha="right")
    ax.set_title("(b)", loc="left", fontweight="bold")

    order = np.argsort(work)
    ax = axes[2]
    ax.plot(work[order], fortran_time[order], "o-", color="#4C78A8", label="Fortran OTIS")
    ax.plot(work[order], pyotis_time[order], "s-", color="#F58518", label="PyOTIS")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Segment-time-solute updates")
    ax.set_ylabel("Wall time (s)")
    ax.grid(True, which="both", color="0.85", linewidth=0.5)
    ax.set_title("(c)", loc="left", fontweight="bold")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center",
               bbox_to_anchor=(0.5, -0.08), ncol=2, frameon=False)

    out = RESULTS_DIR / "benchmark_pyotis_fortran.pdf"
    fig.savefig(out, bbox_inches="tight")
    # also copy to paper/figures/ so the manuscript can reference it
    paper_fig = ROOT / "paper" / "figures" / "fig09_benchmark.pdf"
    paper_fig.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(out, paper_fig)
    plt.close(fig)

    paper_fig2 = ROOT / "paper" / "figs" / "fig_benchmark_pyotis_fortran.pdf"
    if paper_fig2.parent.exists():
        shutil.copy2(out, paper_fig2)
    return out


def load_rows_from_csv(path: Path) -> list[dict[str, object]]:
    """Re-load benchmark rows from an existing CSV (avoids re-running benchmarks)."""
    rows = []
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            # coerce numeric fields back from str
            for k in ("time_s_median", "time_s_sd", "peak_rss_mib_median",
                      "peak_rss_mib_sd", "nseg", "nsolute", "nsteps",
                      "work_units", "tstart", "tfinal", "tstep",
                      "repeats", "warmups"):
                if k in row:
                    try:
                        row[k] = float(row[k])
                    except (ValueError, TypeError):
                        pass
            rows.append(row)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--warmups", type=int, default=1)
    parser.add_argument("--force-compile", action="store_true")
    parser.add_argument("--plot-only", action="store_true",
                        help="Re-draw figure from existing CSV without re-running benchmarks")
    args = parser.parse_args()

    csv_existing = RESULTS_DIR / "benchmark_pyotis_fortran.csv"
    if args.plot_only:
        if not csv_existing.exists():
            raise FileNotFoundError(f"No existing CSV found at {csv_existing}")
        rows = load_rows_from_csv(csv_existing)
        fig_path = plot_results(rows)
        print(f"Re-drew figure from {csv_existing}")
        print(f"Wrote {fig_path}")
        return

    rows = run_benchmarks(args.repeats, args.warmups, args.force_compile)
    csv_path = write_csv(rows)
    tex_path = write_latex(rows)
    fig_path = plot_results(rows)

    print(f"Wrote {csv_path}")
    print(f"Wrote {tex_path}")
    print(f"Wrote {fig_path}")
    paper_fig = ROOT / "paper" / "figs" / "fig_benchmark_pyotis_fortran.pdf"
    if paper_fig.exists():
        print(f"Copied figure to {paper_fig}")

    for row in paired_rows(rows):
        print(
            f"{row['case']}: Fortran={float(row['fortran_time']):.4f}s, "
            f"PyOTIS={float(row['pyotis_time']):.4f}s, "
            f"ratio={float(row['speed_ratio']):.1f}x, "
            f"mem={float(row['fortran_mem']):.1f}/{float(row['pyotis_mem']):.1f} MiB"
        )


if __name__ == "__main__":
    main()
