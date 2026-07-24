"""
postproc.py - Post-processor and visualization.

Converts the C post-processor (postproc.c) that transforms OTIS output
into XGraph format, and adds matplotlib-based plotting.

Original C functions converted:
    open_files, input, echo, process, setoptions,
    open_solute_file, open_xgraph_file, read_recs, write_recs
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from .io_utils import read_observed_xgr


def read_otis_output(filename, nprint, prtopt):
    """Read an OTIS solute output file.

    Parameters
    ----------
    filename : str
        Path to the solute output file (e.g., cl.out).
    nprint : int
        Number of print locations.
    prtopt : int
        Print option (1=channel only, 2=channel+storage).

    Returns
    -------
    times : ndarray (ntimes,)
    conc : ndarray (ntimes, nprint) - main channel concentrations
    conc2 : ndarray (ntimes, nprint) or None - storage zone concentrations
    """
    data = []
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            vals = [float(x) for x in line.split()]
            data.append(vals)

    if not data:
        return np.array([]), np.array([]), None

    data = np.array(data)
    times = data[:, 0]
    conc = data[:, 1:nprint + 1]

    conc2 = None
    if prtopt == 2 and data.shape[1] > nprint + 1:
        conc2 = data[:, nprint + 1:2 * nprint + 1]

    return times, conc, conc2


def write_xgraph(filename, title, times, conc, location, xlabel='Time [hours]',
                 ylabel='Concentration'):
    """Write an XGraph-format file for one print location.

    Converts the C function write_recs + xgraph_header (xgraph_header.c).
    """
    with open(filename, 'w') as f:
        f.write('Device: Postscript\n')
        f.write('Disposition: To Device\n')
        f.write('FileorDev: ps\n')
        f.write(f'Titletext: {title}\n')
        f.write(f'XUnitText: {xlabel}\n')
        f.write(f'YUnitText: {ylabel}\n')
        f.write('Ticks: On\n')
        f.write('Markers: On\n')
        f.write('Geometry: 1000x575\n\n')
        f.write(f' "stream @{location:f}, File:{os.path.basename(filename)} \n')
        for t, c in zip(times, conc):
            f.write(f'{t:14.6e}  {c:14.6e}\n')


def postprocess(solute_file, nprint, prtopt, prtloc, title='OTIS Output',
                output_dir=None):
    """Run the post-processor on an OTIS output file.

    Converts the C postproc main() function.

    Parameters
    ----------
    solute_file : str
        Path to the OTIS solute output file.
    nprint : int
    prtopt : int
    prtloc : list/ndarray of print location distances
    title : str
    output_dir : str, optional
    """
    if output_dir is None:
        output_dir = os.path.dirname(solute_file)

    times, conc, conc2 = read_otis_output(solute_file, nprint, prtopt)

    basename = os.path.basename(solute_file)

    for ip in range(nprint):
        xgr_file = os.path.join(output_dir, f'{basename}.{prtloc[ip]:.0f}.xgr')
        write_xgraph(xgr_file, title, times, conc[:, ip], prtloc[ip])

        if conc2 is not None:
            xgr_file2 = os.path.join(output_dir, f'{basename}.{prtloc[ip]:.0f}.stor.xgr')
            write_xgraph(xgr_file2, title + ' (Storage)', times, conc2[:, ip],
                         prtloc[ip], ylabel='Storage Concentration')


def plot_results(results, obs_files=None, save_path=None, show=True):
    """Plot OTIS simulation results with optional observed data overlay.

    Parameters
    ----------
    results : dict
        Output from run_otis() or run_otisp().
    obs_files : dict, optional
        Mapping of print location distance -> observed data file path.
    save_path : str, optional
        If provided, save the figure to this path.
    show : bool
        Whether to display the plot.

    Returns
    -------
    fig : matplotlib.figure.Figure
    """
    times = results['times']
    locations = sorted(results['conc'].keys())
    nsolute = results['sim'].nsolute

    n_locs = len(locations)
    fig, axes = plt.subplots(n_locs, 1, figsize=(10, 4 * n_locs), squeeze=False)

    for idx, loc in enumerate(locations):
        ax = axes[idx, 0]
        conc_arr = results['conc'][loc]

        # Plot simulated
        ax.plot(times[:len(conc_arr)], conc_arr, 'b-', linewidth=1.5,
                label=f'Simulated @ {loc:.0f} m')

        # Plot observed if available
        if obs_files and loc in obs_files:
            obs_t, obs_c = read_observed_xgr(obs_files[loc])
            if len(obs_t) > 0:
                ax.plot(obs_t, obs_c, 'ro', markersize=4, label='Observed')

        ax.set_xlabel('Time [hours]')
        ax.set_ylabel('Concentration')
        ax.set_title(f'{results["sim"].title} - Location {loc:.0f} m')
        ax.legend()
        ax.grid(True, alpha=0.3)

    plt.tight_layout()

    if save_path:
        fig.savefig(save_path, dpi=150, bbox_inches='tight')
        print(f"  Figure saved to: {save_path}")

    if show:
        plt.show()

    return fig


def plot_comparison(results, obs_dir, prtloc, save_path=None, show=True):
    """Plot comparison of simulated vs observed at all print locations.

    Automatically finds obs*.dat files in the obs_dir.

    Parameters
    ----------
    results : dict from run_otis()
    obs_dir : str - directory containing obs*.dat files
    prtloc : list/ndarray - print location distances
    save_path : str, optional
    show : bool
    """
    obs_files = {}
    for loc in prtloc:
        # Try common naming: obs{distance}.dat
        fname = os.path.join(obs_dir, f'obs{int(loc)}.dat')
        if os.path.exists(fname):
            obs_files[loc] = fname
        else:
            # Try with decimal
            fname = os.path.join(obs_dir, f'obs{loc:.0f}.dat')
            if os.path.exists(fname):
                obs_files[loc] = fname

    return plot_results(results, obs_files, save_path, show)
