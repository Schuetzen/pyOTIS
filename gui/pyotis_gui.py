"""
PyOTIS interactive interface
============================
Streamlit application for the PyOTIS solute-transport framework.

Modes:
  1. Demo Examples    - run the built-in OTIS applications (App 1-7),
                        including the App 6 steady-state spatial profile
  2. Custom Parameters - enter transport parameters directly
  3. Calibration       - fit parameters with 95% confidence intervals (App 5)
  4. Playground        - breakthrough curves, Sobol sensitivity, convergence

Run:
    pip install "pyotis[gui]"
    streamlit run pyotis_gui.py
"""

import os
import sys
import copy
import tempfile
import numpy as np
import pandas as pd
import streamlit as st
import plotly.graph_objects as go
from plotly.subplots import make_subplots

# ---------------------------------------------------------------------------
# Setup path
# ---------------------------------------------------------------------------
BASE_DIR  = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(BASE_DIR)   # one level up: project root
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, BASE_DIR)

from pyotis.otis import run_otis
from pyotis.config import read_control_file
from pyotis.io_utils import (
    read_param_file, read_flow_file, compute_distance, flowinit,
    set_usconc, read_observed_xgr,
)
from pyotis.solver import (
    settype, preproc1, ssdiff, ssconc, preproc_all, saven, steady,
    dynamic_step, setstop,
)
from pyotis.parameters import PreprocessedData, StateData

# ---------------------------------------------------------------------------
# Page config
# ---------------------------------------------------------------------------
st.set_page_config(
    page_title="PyOTIS — Solute Transport Model",
    page_icon="🌊",
    layout="wide",
)

# ---------------------------------------------------------------------------
# Example metadata
# ---------------------------------------------------------------------------
EXAMPLES = {
    "App 1: Uvas Creek Chloride": {
        "control": os.path.join(REPO_ROOT, "examples", "app1", "control.inp"),
        "dir": os.path.join(REPO_ROOT, "examples", "app1"),
        "desc": "Conservative Cl transport, steady flow, 5 reaches (Bencala & Walters, 1983)",
        "xgr_prefix": "cl.out",
        "xgr_dists": [38, 105, 281, 433, 619],
        "type": "dynamic",
    },
    "App 2: Uvas Creek Strontium": {
        "control": os.path.join(REPO_ROOT, "examples", "app2", "control.inp"),
        "dir": os.path.join(REPO_ROOT, "examples", "app2"),
        "desc": "Reactive Sr with Kd sorption, steady flow, 5 reaches (Bencala, 1983)",
        "xgr_prefix": "str.out",
        "xgr_dists": [38, 105, 281, 433, 619],
        "type": "dynamic",
    },
    "App 3: Runkel (1996) Decay": {
        "control": os.path.join(REPO_ROOT, "examples", "app3", "control.inp"),
        "dir": os.path.join(REPO_ROOT, "examples", "app3"),
        "desc": "First-order decay test, 1 reach, 2200 m (Runkel, 1996)",
        "xgr_prefix": "solute.out",
        "xgr_dists": [100, 2000],
        "type": "dynamic",
    },
    "App 4: Huey Creek Lithium": {
        "control": os.path.join(REPO_ROOT, "examples", "app4", "control.inp"),
        "dir": os.path.join(REPO_ROOT, "examples", "app4"),
        "desc": "Conservative Li, unsteady flow, 4 reaches (Antarctica, 1992)",
        "xgr_prefix": "solute.out",
        "xgr_dists": [9, 213, 457, 610],
        "type": "dynamic",
    },
    "App 5: Clackamas River Rhodamine": {
        "control": os.path.join(REPO_ROOT, "examples", "app5", "run3", "control.inp"),
        "dir": os.path.join(REPO_ROOT, "examples", "app5", "run3"),
        "desc": "Rhodamine WT with calibrated params, 2 reaches (Oregon, 1992)",
        "xgr_prefix": "solute.out",
        "xgr_dists": [2414, 4828],
        "type": "dynamic",
    },
    "App 6: St. Kevin Gulch Iron": {
        "control": os.path.join(REPO_ROOT, "examples", "app6", "run3", "control.inp"),
        "dir": os.path.join(REPO_ROOT, "examples", "app6", "run3"),
        "desc": "Steady-state Fe spatial profile, 7 reaches with decay (Colorado)",
        "xgr_prefix": "fe.out",
        "xgr_dists": [],
        "type": "steady-state",
    },
    "App 7: Green Creek Chloride": {
        "control": os.path.join(REPO_ROOT, "examples", "app7", "cl", "control.inp"),
        "dir": os.path.join(REPO_ROOT, "examples", "app7", "cl"),
        "desc": "Conservative Cl tracer, unsteady flow, 4 reaches (Antarctica, 1995)",
        "xgr_prefix": "solute.out",
        "xgr_dists": [50, 226, 327, 497],
        "type": "dynamic",
    },
}

COLORS = [
    "#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd",
    "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

@st.cache_data(show_spinner=False)
def cached_run_otis(control_file):
    """Run OTIS and cache the result (keyed on control file path)."""
    tmpdir = tempfile.mkdtemp(prefix="otis_gui_")
    return run_otis(control_file, output_dir=tmpdir)


def load_xgr_reference(example_dir, prefix, dists):
    """Load Fortran reference .xgr files."""
    ref = {}
    for d in dists:
        path = os.path.join(example_dir, f"{prefix}.{d}.xgr")
        if os.path.exists(path):
            t, c = read_observed_xgr(path)
            if len(t) > 0:
                ref[d] = (t, c)
    return ref


def run_otis_with_params(base_control, param_overrides):
    """Run OTIS with modified reach parameters (for Sobol / custom)."""
    tmpdir = tempfile.mkdtemp(prefix="otis_sobol_")

    ctrl = read_control_file(base_control)
    sim, reach, grid, chem, bc, prt, rprtloc = read_param_file(ctrl['param_file'])
    flow = read_flow_file(ctrl['flow_file'], sim, reach, grid)

    # Apply overrides
    for key, val in param_overrides.items():
        if key == 'disp':
            grid.disp[:] = val
        elif key == 'area2':
            grid.area2[:] = val
        elif key == 'alpha':
            grid.alpha[:] = val
        elif key == 'area':
            grid.area[:] = val
        elif key == 'lambda_mc':
            chem.lambda_mc[:] = val

    chem_type = settype(sim.idecay, sim.isorb, sim.tstep)
    compute_distance(grid, sim.xstart)

    from pyotis.io_utils import compute_weights, qweights, qainit
    prt_obj = compute_weights(grid, rprtloc.copy(), sim.nprint, sim.iopt, sim.xstart)

    if sim.qstep == 0.0:
        flowinit(grid, sim.qstart)
    else:
        qweights(grid, flow, sim.xstart)
        qainit(grid, flow, sim)

    set_usconc(bc, sim)

    pp = PreprocessedData(
        gamman=np.array([]), btermsn=np.array([]),
        qlatinn=np.array([]), clatinn=np.array([]),
        arean=np.array([]), an=np.zeros(grid.imax),
        cn=np.zeros(grid.imax), qn=np.zeros(2), afacen=np.zeros(2),
    )
    pp, chem_type = preproc_all(grid.imax, sim.nsolute, grid, chem, sim, flow, pp)

    if chem_type != 'Steady-State':
        saven(grid.imax, sim.nsolute, pp, grid, flow)

    conc, conc2, sorb = steady(grid.imax, grid, chem, sim, pp, flow, bc.usconc)
    state = StateData(conc=conc, conc2=conc2, sorb=sorb)

    if chem_type == 'Steady-State':
        return {'conc_at_locs': {prt_obj.prtloc[ip]: conc[prt_obj.pindex[ip], 0]
                                 for ip in range(sim.nprint)},
                'peak': np.max(conc[:, 0])}

    bc.ustime[sim.nbound] = 999.0e99
    jbound = 0
    bcstop = bc.ustime[jbound + 1] if sim.ibound in (1, 2) else sim.tstart
    qstop = 999.0e99 if sim.qstep == 0.0 else sim.tstart + sim.qstep
    tstop, stoptype, bcstop = setstop(qstop, bcstop, sim.ibound)

    time = sim.tstart
    ncalls = int((int((sim.tfinal - time) / sim.tstep) + 1) / sim.iprint) + 1
    peaks = {prt_obj.prtloc[ip]: -np.inf for ip in range(sim.nprint)}

    for _ in range(ncalls):
        time, jbound, tstop, stoptype, qstop, bcstop = dynamic_step(
            grid.imax, sim.iprint, grid, sim, chem, pp, state, bc, flow,
            time, sim.tstep, sim.qstep, chem_type, jbound, tstop, stoptype,
            qstop, bcstop)
        for ip in range(sim.nprint):
            i = prt_obj.pindex[ip]
            val = state.conc[i, 0]
            if val > peaks[prt_obj.prtloc[ip]]:
                peaks[prt_obj.prtloc[ip]] = val

    return {'peak': max(peaks.values()), 'peaks': peaks}


def write_custom_inputs(tmpdir, params):
    """Write OTIS input files from user-provided parameters dict."""
    # params.inp
    with open(os.path.join(tmpdir, 'params.inp'), 'w') as f:
        f.write(f"{params['title']} | TITLE\n")
        f.write(f" {params['prtopt']}            | PRTOPT\n")
        f.write(f" {params['pstep']}         | PSTEP\n")
        f.write(f" {params['tstep']}         | TSTEP\n")
        f.write(f" {params['tstart']}         | TSTART\n")
        f.write(f"{params['tfinal']}         | TFINAL\n")
        f.write(f" {params['xstart']}          | XSTART\n")
        f.write(f" {params['dsbound']}          | DSBOUND\n")
        f.write(f"  {params['nreach']}           | NREACH\n")
        for r in params['reaches']:
            f.write(f" {r['nseg']}   {r['rchlen']}        {r['disp']}         "
                    f"{r['area2']}         {r['alpha']}\n")
        f.write(f"{params['nsolute']}    {params['idecay']}    {params['isorb']}\n")
        if params['idecay'] == 1:
            for r in params['reaches']:
                f.write(f"{r.get('lambda_mc', 0.0)}          {r.get('lambda2', 0.0)}\n")
        f.write(f"{params['nprint']}     {params.get('iopt', 0)}"
                f"             NPRINT  IOPT\n")
        for loc in params['prtlocs']:
            f.write(f"{loc}\n")
        f.write(f"{params['nbound']}    {params['ibound']}"
                f"            NBOUND  IBOUND\n")
        for i in range(params['nbound']):
            f.write(f"{params['ustime'][i]}         {params['usbc'][i]}\n")

    # q.inp
    with open(os.path.join(tmpdir, 'q.inp'), 'w') as f:
        f.write(f"{params['qstep']}                 QSTEP\n")
        f.write(f"{params['qstart']}               QSTART\n")
        for r in params['reaches']:
            f.write(f"{r.get('qlatin', 0.0)}         {r.get('qlatout', 0.0)}         "
                    f"{r['area']}         {r.get('clatin', 0.0)}\n")

    # control.inp
    with open(os.path.join(tmpdir, 'control.inp'), 'w') as f:
        f.write("params.inp\n")
        f.write("q.inp\n")
        f.write("solute.out\n")

    return os.path.join(tmpdir, 'control.inp')


# ============================================================================
# SIDEBAR
# ============================================================================
st.sidebar.title("🌊 PyOTIS")
st.sidebar.markdown("*Solute Transport Model*")
mode = st.sidebar.radio(
    "Mode",
    ["Demo Examples", "Custom Parameters", "Calibration", "Playground"],
)

# ============================================================================
# MODE 1: DEMO EXAMPLES
# ============================================================================
if mode == "Demo Examples":
    st.title("OTIS Demo Examples")
    st.markdown("Select a pre-configured example and run the simulation.")

    example_name = st.sidebar.selectbox("Example", list(EXAMPLES.keys()))
    ex = EXAMPLES[example_name]
    st.sidebar.info(ex["desc"])

    if st.sidebar.button("▶ Run Simulation", type="primary"):
        with st.spinner(f"Running {example_name}..."):
            results = cached_run_otis(ex["control"])
        st.session_state["results"] = results
        st.session_state["example"] = ex
        st.session_state["example_name"] = example_name

    if "results" in st.session_state and st.session_state.get("example_name") == example_name:
        results = st.session_state["results"]
        ex = st.session_state["example"]
        times = results["times"]
        prt_locs = sorted(results["conc"].keys())

        # Summary
        st.subheader("Simulation Summary")
        col1, col2, col3 = st.columns(3)
        col1.metric("Time Steps", len(times))
        col2.metric("Print Locations", len(prt_locs))
        col3.metric("Simulation", results["sim"].title[:30])

        # Load reference
        ref = load_xgr_reference(ex["dir"], ex["xgr_prefix"], ex["xgr_dists"])

        if ex["type"] == "dynamic":
            # BTC plot
            st.subheader("Breakthrough Curves")
            fig = go.Figure()
            for idx, loc in enumerate(prt_locs):
                clr = COLORS[idx % len(COLORS)]
                sim_arr = results["conc"][loc]
                fig.add_trace(go.Scatter(
                    x=times[:len(sim_arr)], y=sim_arr,
                    mode="lines", name=f"x = {loc:.0f} m",
                    line=dict(color=clr, width=2)))

                # Reference overlay
                nearest_d = min(ex["xgr_dists"], key=lambda d: abs(d - loc)) if ex["xgr_dists"] else None
                if nearest_d and nearest_d in ref:
                    rt, rc = ref[nearest_d]
                    fig.add_trace(go.Scatter(
                        x=rt, y=rc, mode="lines",
                        name=f"Fortran ref {nearest_d} m",
                        line=dict(color=clr, width=1, dash="dash"),
                        opacity=0.5))

            fig.update_layout(
                xaxis_title="Time [hours]", yaxis_title="Concentration",
                title=results["sim"].title, height=500,
                legend=dict(x=1.02, y=1))
            st.plotly_chart(fig, use_container_width=True)
        else:
            # Steady-state: plot concentration vs distance from the grid/state
            st.subheader("Steady-State Spatial Profile")
            grid = results["grid"]
            state = results["state"]
            dist = np.asarray(grid.dist)
            conc = np.asarray(state.conc)[:, 0]
            fig = go.Figure()
            fig.add_trace(go.Scatter(
                x=dist, y=conc, mode="lines", name="PyOTIS",
                line=dict(color=COLORS[0], width=2)))
            fig.update_layout(
                xaxis_title="Distance [m]", yaxis_title="Concentration",
                title=results["sim"].title, height=500,
                legend=dict(x=1.02, y=1))
            st.plotly_chart(fig, use_container_width=True)
            with st.expander("View Data Table"):
                st.dataframe(pd.DataFrame({"Distance_m": dist,
                                           "Concentration": conc}),
                             use_container_width=True)

        # Data table (breakthrough cases only)
        if ex["type"] == "dynamic":
            with st.expander("View Data Table"):
                df = pd.DataFrame({"Time_hr": times})
                for loc in prt_locs:
                    arr = results["conc"][loc]
                    df[f"C_{loc:.0f}m"] = arr[:len(times)] if len(arr) >= len(times) else np.pad(arr, (0, len(times) - len(arr)), constant_values=np.nan)
                st.dataframe(df, use_container_width=True)

# ============================================================================
# MODE 2: CUSTOM PARAMETERS
# ============================================================================
elif mode == "Custom Parameters":
    st.title("Custom OTIS Simulation")
    st.markdown("Configure your own simulation parameters.")

    with st.sidebar.expander("Simulation Settings", expanded=True):
        title = st.text_input("Title", "Custom Simulation")
        col1, col2 = st.columns(2)
        tstep = col1.number_input("Time Step [hr]", value=0.05, format="%.4f")
        pstep = col2.number_input("Print Step [hr]", value=0.10, format="%.4f")
        tstart = col1.number_input("Start Time [hr]", value=0.0)
        tfinal = col2.number_input("End Time [hr]", value=24.0)
        xstart = st.number_input("Start Distance [m]", value=0.0)
        dsbound = st.number_input("DS Boundary [mass/m²-s]", value=0.0, format="%.2e")
        prtopt = st.selectbox("Print Option", [1, 2])

    with st.sidebar.expander("Reaches"):
        nreach = st.number_input("Number of Reaches", 1, 10, 1)
        reaches = []
        for r in range(nreach):
            st.markdown(f"**Reach {r+1}**")
            c1, c2 = st.columns(2)
            nseg = c1.number_input(f"NSEG", value=100, key=f"nseg_{r}")
            rchlen = c2.number_input(f"Length [m]", value=100.0, key=f"rchlen_{r}")
            c3, c4 = st.columns(2)
            disp = c3.number_input(f"Disp [m²/s]", value=0.5, key=f"disp_{r}", format="%.4f")
            area = c4.number_input(f"Area [m²]", value=1.0, key=f"area_{r}")
            c5, c6 = st.columns(2)
            area2 = c5.number_input(f"Storage Area", value=0.1, key=f"area2_{r}", format="%.4f")
            alpha = c6.number_input(f"Alpha [/s]", value=1e-4, key=f"alpha_{r}", format="%.2e")
            reaches.append(dict(nseg=nseg, rchlen=rchlen, disp=disp, area=area,
                                area2=area2, alpha=alpha))

    with st.sidebar.expander("Chemistry & BC"):
        idecay = st.selectbox("Decay", [0, 1])
        isorb = st.selectbox("Sorption", [0, 1])
        nbound = st.number_input("Boundary Points", 1, 50, 3)
        ibound = st.selectbox("BC Type", [1, 2, 3])
        ustime_str = st.text_input("BC Times (comma-sep)", "0.0, 1.0, 3.0")
        usbc_str = st.text_input("BC Conc (comma-sep)", "0.0, 100.0, 0.0")

    with st.sidebar.expander("Print & Flow"):
        prtlocs_str = st.text_input("Print Locations (comma-sep)", "50.0, 100.0")
        qstart = st.number_input("Upstream Q [m³/s]", value=0.1, format="%.4f")

    if st.sidebar.button("▶ Run Custom", type="primary"):
        ustime = [float(x.strip()) for x in ustime_str.split(",")]
        usbc = [float(x.strip()) for x in usbc_str.split(",")]
        prtlocs = [float(x.strip()) for x in prtlocs_str.split(",")]

        params = dict(
            title=title, prtopt=prtopt, pstep=pstep, tstep=tstep,
            tstart=tstart, tfinal=tfinal, xstart=xstart, dsbound=dsbound,
            nreach=nreach, reaches=reaches, nsolute=1, idecay=idecay, isorb=isorb,
            nprint=len(prtlocs), prtlocs=prtlocs, nbound=nbound, ibound=ibound,
            ustime=ustime, usbc=usbc, qstep=0.0, qstart=qstart,
        )

        tmpdir = tempfile.mkdtemp(prefix="otis_custom_")
        ctrl_path = write_custom_inputs(tmpdir, params)

        with st.spinner("Running custom simulation..."):
            try:
                results = run_otis(ctrl_path, output_dir=tmpdir)
                st.session_state["custom_results"] = results
            except Exception as e:
                st.error(f"Simulation failed: {e}")

    if "custom_results" in st.session_state:
        results = st.session_state["custom_results"]
        times = results["times"]
        prt_locs = sorted(results["conc"].keys())

        fig = go.Figure()
        for idx, loc in enumerate(prt_locs):
            sim_arr = results["conc"][loc]
            fig.add_trace(go.Scatter(
                x=times[:len(sim_arr)], y=sim_arr,
                mode="lines", name=f"x = {loc:.0f} m",
                line=dict(color=COLORS[idx % len(COLORS)], width=2)))
        fig.update_layout(xaxis_title="Time [hours]", yaxis_title="Concentration",
                          title="Custom Simulation Results", height=500)
        st.plotly_chart(fig, use_container_width=True)

# ============================================================================
# MODE 3: PLAYGROUND
# ============================================================================
elif mode == "Playground":
    st.title("PyOTIS Interactive Playground")

    # The playground explores breakthrough curves, sensitivity and
    # convergence, all of which need time-series output at print locations.
    # Steady-state spatial-profile cases (e.g. App 6) have no breakthrough
    # curves, so they are not offered here.
    dynamic_examples = [k for k, v in EXAMPLES.items()
                        if v.get("type") == "dynamic"]
    example_name = st.sidebar.selectbox("Base Example", dynamic_examples)
    ex = EXAMPLES[example_name]

    if st.sidebar.button("▶ Load Example", type="primary"):
        with st.spinner("Running base simulation..."):
            results = cached_run_otis(ex["control"])
        st.session_state["pg_results"] = results
        st.session_state["pg_example"] = ex
        st.session_state["pg_name"] = example_name

    if "pg_results" not in st.session_state:
        st.info("👈 Select an example and click **Load Example** to begin.")
        st.stop()

    results = st.session_state["pg_results"]
    ex = st.session_state["pg_example"]
    times = results["times"]
    prt_locs = sorted(results["conc"].keys())

    # --- Tabs ---
    tab1, tab2, tab3, tab4 = st.tabs([
        "📈 Breakthrough Curve", "🗺️ Spatial Profile",
        "🎯 Sobol Sensitivity", "📉 Convergence"])

    # ------------------------------------------------------------------
    # Tab 1: Breakthrough Curve (BTC)
    # ------------------------------------------------------------------
    with tab1:
        st.subheader("Breakthrough Curves — Interactive")

        sel_locs = st.multiselect(
            "Select print locations", prt_locs,
            default=prt_locs[:3] if len(prt_locs) > 2 else prt_locs,
            format_func=lambda x: f"{x:.0f} m")

        show_storage = st.checkbox("Show storage zone concentration", value=False)
        show_ref = st.checkbox("Show Fortran reference", value=True)

        ref = load_xgr_reference(ex["dir"], ex["xgr_prefix"], ex["xgr_dists"])

        fig = go.Figure()
        for idx, loc in enumerate(sel_locs):
            clr = COLORS[idx % len(COLORS)]
            sim_arr = results["conc"][loc]
            fig.add_trace(go.Scatter(
                x=times[:len(sim_arr)], y=sim_arr,
                mode="lines", name=f"Channel {loc:.0f} m",
                line=dict(color=clr, width=2)))

            if show_storage and loc in results["conc2"]:
                s_arr = results["conc2"][loc]
                fig.add_trace(go.Scatter(
                    x=times[:len(s_arr)], y=s_arr,
                    mode="lines", name=f"Storage {loc:.0f} m",
                    line=dict(color=clr, width=1, dash="dot")))

            if show_ref:
                nearest_d = min(ex["xgr_dists"], key=lambda d: abs(d - loc)) if ex["xgr_dists"] else None
                if nearest_d and nearest_d in ref:
                    rt, rc = ref[nearest_d]
                    fig.add_trace(go.Scatter(
                        x=rt, y=rc, mode="lines",
                        name=f"Ref {nearest_d} m",
                        line=dict(color=clr, width=1, dash="dash"),
                        opacity=0.4, showlegend=False))

        fig.update_layout(
            xaxis_title="Time [hours]", yaxis_title="Concentration",
            title="Breakthrough Curves", height=550,
            hovermode="x unified")
        st.plotly_chart(fig, use_container_width=True)

    # ------------------------------------------------------------------
    # Tab 2: Spatial Profile
    # ------------------------------------------------------------------
    with tab2:
        st.subheader("Spatial Concentration Profile")

        if len(times) < 2:
            st.warning("Need multiple time steps for spatial profile.")
        else:
            time_idx = st.slider(
                "Select time step", 0, len(times) - 1,
                value=len(times) // 2,
                format=f"Step %d")
            st.markdown(f"**Time = {times[time_idx]:.4f} hours**")

            dists = np.array(prt_locs)
            conc_at_t = []
            conc2_at_t = []
            for loc in prt_locs:
                arr = results["conc"][loc]
                conc_at_t.append(arr[time_idx] if time_idx < len(arr) else np.nan)
                arr2 = results["conc2"][loc]
                conc2_at_t.append(arr2[time_idx] if time_idx < len(arr2) else np.nan)

            fig = go.Figure()
            fig.add_trace(go.Scatter(
                x=dists, y=conc_at_t, mode="lines+markers",
                name="Main Channel", marker=dict(size=8),
                line=dict(color=COLORS[0], width=2)))
            fig.add_trace(go.Scatter(
                x=dists, y=conc2_at_t, mode="lines+markers",
                name="Storage Zone", marker=dict(size=6),
                line=dict(color=COLORS[1], width=1, dash="dot")))
            fig.update_layout(
                xaxis_title="Distance [m]", yaxis_title="Concentration",
                title=f"Spatial Profile at t = {times[time_idx]:.2f} hr",
                height=450)
            st.plotly_chart(fig, use_container_width=True)

    # ------------------------------------------------------------------
    # Tab 3: Sobol Sensitivity
    # ------------------------------------------------------------------
    with tab3:
        st.subheader("Sobol Sensitivity Analysis")
        st.markdown("Varies key parameters and computes first-order (S1) and "
                    "total-order (ST) Sobol indices on peak concentration.")

        col1, col2 = st.columns(2)
        pct_range = col1.slider("Parameter range (±%)", 10, 80, 30)
        n_samples = col2.selectbox("Base samples (N)", [32, 64, 128, 256], index=1)

        sel_loc_sobol = st.selectbox(
            "Objective: peak concentration at",
            prt_locs, format_func=lambda x: f"{x:.0f} m")

        if st.button("▶ Run Sobol Analysis"):
            try:
                from SALib.sample import saltelli
                from SALib.analyze import sobol

                # Read baseline params
                ctrl = read_control_file(ex["control"])
                sim, reach, grid, _, _, _, _ = read_param_file(ctrl['param_file'])
                start_seg = reach.lastseg[0]
                base_disp = float(grid.disp[start_seg])
                base_area2 = float(grid.area2[start_seg])
                base_alpha = float(grid.alpha[start_seg])

                # Filter out zero-valued params
                param_names = []
                param_bounds = []
                if base_disp > 0:
                    param_names.append("Dispersion (D)")
                    param_bounds.append([base_disp * (1 - pct_range/100),
                                         base_disp * (1 + pct_range/100)])
                if base_area2 > 0:
                    param_names.append("Storage Area (As)")
                    param_bounds.append([max(0.001, base_area2 * (1 - pct_range/100)),
                                         base_area2 * (1 + pct_range/100)])
                if base_alpha > 0:
                    param_names.append("Exchange Rate (α)")
                    param_bounds.append([max(1e-8, base_alpha * (1 - pct_range/100)),
                                         base_alpha * (1 + pct_range/100)])

                if len(param_names) < 2:
                    st.warning("Need at least 2 non-zero parameters for Sobol analysis.")
                    st.stop()

                problem = {
                    'num_vars': len(param_names),
                    'names': param_names,
                    'bounds': param_bounds,
                }

                samples = saltelli.sample(problem, n_samples, calc_second_order=False)
                total_runs = len(samples)

                st.info(f"Running {total_runs} simulations...")
                progress = st.progress(0)
                Y = np.zeros(total_runs)

                for k, s in enumerate(samples):
                    overrides = {}
                    for pi, pname in enumerate(param_names):
                        if "Dispersion" in pname:
                            overrides['disp'] = s[pi]
                        elif "Storage Area" in pname:
                            overrides['area2'] = s[pi]
                        elif "Exchange" in pname:
                            overrides['alpha'] = s[pi]
                    try:
                        res = run_otis_with_params(ex["control"], overrides)
                        peaks = res.get('peaks', {})
                        nearest = min(peaks.keys(), key=lambda x: abs(x - sel_loc_sobol))
                        Y[k] = peaks[nearest]
                    except Exception:
                        Y[k] = np.nan
                    progress.progress((k + 1) / total_runs)

                # Handle NaN
                valid = ~np.isnan(Y)
                if valid.sum() < total_runs * 0.5:
                    st.error("Too many failed runs for Sobol analysis.")
                    st.stop()
                Y[np.isnan(Y)] = np.nanmean(Y)

                Si = sobol.analyze(problem, Y, calc_second_order=False)

                fig = go.Figure()
                fig.add_trace(go.Bar(
                    x=param_names, y=Si['S1'],
                    name='First Order (S1)', marker_color=COLORS[0]))
                fig.add_trace(go.Bar(
                    x=param_names, y=Si['ST'],
                    name='Total Order (ST)', marker_color=COLORS[1]))
                fig.update_layout(
                    title=f"Sobol Sensitivity — Peak Conc at {sel_loc_sobol:.0f} m",
                    yaxis_title="Sobol Index", barmode='group', height=450)
                st.plotly_chart(fig, use_container_width=True)

                with st.expander("Sobol Indices Table"):
                    df_s = pd.DataFrame({
                        'Parameter': param_names,
                        'S1': Si['S1'],
                        'S1_conf': Si['S1_conf'],
                        'ST': Si['ST'],
                        'ST_conf': Si['ST_conf'],
                    })
                    st.dataframe(df_s)

            except ImportError:
                st.error("SALib not installed. Run: `pip install SALib`")

    # ------------------------------------------------------------------
    # Tab 4: Parameter Convergence
    # ------------------------------------------------------------------
    with tab4:
        st.subheader("Parameter Estimation Convergence")
        st.markdown("Runs OTIS-P optimization and tracks parameter values at each iteration.")

        # Check if this example has the necessary files
        ctrl = read_control_file(ex["control"])
        sim_tmp, reach_tmp, grid_tmp, chem_tmp, bc_tmp, _, rprtloc_tmp = read_param_file(ctrl['param_file'])

        n_free = st.slider("Free parameters to estimate", 1, 4, min(3, len(prt_locs)))
        par_names_sel = ["Dispersion", "Area", "Storage Area", "Alpha"][:n_free]

        if st.button("▶ Run Convergence Demo"):
            from scipy.optimize import least_squares

            # Build initial and target
            start_seg = reach_tmp.lastseg[0]
            par_init = np.array([
                float(grid_tmp.disp[start_seg]),
                float(grid_tmp.area[start_seg]) if hasattr(grid_tmp, 'area') and grid_tmp.area.size > 0 else 1.0,
                float(grid_tmp.area2[start_seg]),
                float(grid_tmp.alpha[start_seg]),
            ])[:n_free]

            # Perturb initial guess
            par_guess = par_init * np.random.uniform(0.5, 2.0, size=n_free)
            par_guess = np.maximum(par_guess, 1e-6)

            # Generate "target" from base run
            target_results = results
            target_loc = prt_locs[0]
            target_conc = np.array(target_results["conc"][target_loc])

            history = [par_guess.copy()]

            def objective(par):
                overrides = {}
                pnames = ["disp", "area", "area2", "alpha"]
                for i in range(n_free):
                    overrides[pnames[i]] = max(par[i], 1e-8)
                try:
                    res = run_otis_with_params(ex["control"], overrides)
                    peaks = res.get('peaks', {})
                    nearest = min(peaks.keys(), key=lambda x: abs(x - target_loc))
                    # Simple residual: difference in peak
                    return np.array([peaks[nearest] - np.max(target_conc)])
                except Exception:
                    return np.array([1e6])

            def callback_fn(xk, *args):
                history.append(xk.copy())

            with st.spinner("Running optimization..."):
                try:
                    res = least_squares(
                        objective, par_guess,
                        bounds=(np.full(n_free, 1e-8), np.full(n_free, np.inf)),
                        method='trf', max_nfev=30,
                    )
                    # Manually record final
                    history.append(res.x.copy())
                except Exception as e:
                    st.warning(f"Optimization note: {e}")

            if len(history) > 1:
                fig = make_subplots(
                    rows=n_free, cols=1, shared_xaxes=True,
                    subplot_titles=par_names_sel[:n_free])

                for pi in range(n_free):
                    vals = [h[pi] for h in history]
                    # Normalize to initial
                    norm_vals = [v / history[0][pi] if history[0][pi] != 0 else v
                                 for v in vals]
                    fig.add_trace(go.Scatter(
                        x=list(range(len(vals))), y=norm_vals,
                        mode="lines+markers",
                        name=par_names_sel[pi],
                        line=dict(color=COLORS[pi])),
                        row=pi + 1, col=1)
                    # Target line
                    target_norm = par_init[pi] / history[0][pi] if history[0][pi] != 0 else 1.0
                    fig.add_hline(
                        y=target_norm, line_dash="dash", line_color="gray",
                        annotation_text="target", row=pi + 1, col=1)

                fig.update_layout(
                    title="Parameter Convergence (normalized to initial guess)",
                    xaxis_title="Iteration", height=250 * n_free,
                    showlegend=False)
                st.plotly_chart(fig, use_container_width=True)

                with st.expander("Convergence History"):
                    df_h = pd.DataFrame(history, columns=par_names_sel[:n_free])
                    df_h.index.name = "Iteration"
                    st.dataframe(df_h)
            else:
                st.warning("No convergence history recorded.")

# ---------------------------------------------------------------------------
# Calibration mode: OTIS-P with Jacobian-based 95% confidence intervals
# ---------------------------------------------------------------------------
elif mode == "Calibration":
    st.title("Parameter Calibration with Uncertainty")
    st.markdown(
        "Fit transport parameters against observed breakthrough curves and "
        "report the standard error, 95% confidence interval, and parameter "
        "correlation from the least-squares Jacobian — information the "
        "original OTIS-P did not expose."
    )

    # App 5 (Clackamas rhodamine) is the OTIS-P calibration case with a
    # breakthrough-curve data file. App 6 is a steady-state spatial profile,
    # not a calibration case, so it is not offered here.
    calib_examples = {
        "App 5: Clackamas River Rhodamine": ("app5", "run2"),
    }
    choice = st.sidebar.selectbox("Calibration case", list(calib_examples))
    app, run = calib_examples[choice]
    conf = st.sidebar.slider("Confidence level", 0.80, 0.99, 0.95, 0.01)

    if st.sidebar.button("▶ Run Calibration", type="primary"):
        import tempfile
        import pyotis

        base = os.path.join(REPO_ROOT, "examples", app, run)
        with st.spinner("Calibrating (repeated forward runs)…"):
            try:
                out = pyotis.calibrate(
                    os.path.join(base, "control.inp"),
                    os.path.join(base, "data.inp"),
                    os.path.join(base, "star.inp"),
                    output_dir=tempfile.mkdtemp(),
                    confidence=conf,
                )
            except Exception as exc:  # noqa: BLE001
                st.error(f"Calibration failed: {exc}")
                out = None

        if out is not None:
            uncertainties = out.get("uncertainty", [])
            any_reported = False
            for r, u in enumerate(uncertainties):
                if u is None:
                    continue
                any_reported = True
                st.subheader(f"Reach {r + 1}")
                df = u.to_dataframe()
                st.dataframe(df.style.format(precision=5),
                             use_container_width=True)
                # flag poorly identified parameters (CI spanning zero)
                spans_zero = [
                    nm for nm, lo, hi in zip(u.names, u.ci_lower, u.ci_upper)
                    if lo < 0 < hi
                ]
                if spans_zero:
                    st.warning(
                        "Confidence interval spans zero (poorly identified): "
                        + ", ".join(spans_zero)
                    )
                with st.expander("Parameter correlation matrix"):
                    corr = pd.DataFrame(u.correlation, index=u.names,
                                        columns=u.names)
                    st.dataframe(corr.style.format(precision=3)
                                 .background_gradient(cmap="RdBu_r", vmin=-1,
                                                      vmax=1),
                                 use_container_width=True)
            if not any_reported:
                st.info("No free parameters were estimated for this case.")

# ---------------------------------------------------------------------------
# Footer
# ---------------------------------------------------------------------------
st.sidebar.markdown("---")
st.sidebar.markdown(
    "**PyOTIS** — one-dimensional stream solute transport\n\n"
    "Reimplements OTIS / OTIS-P / E-OTIS (Runkel, 1998, USGS WRI 98-4018)\n\n"
    "Ying & Wang"
)
