"""
config.py - Configuration constants and control file parsing.

Replaces Fortran include files: fmodules.inc, lda.inc
Original Fortran PARAMETER statements defined maximum array dimensions.
In Python we use dynamic arrays, but keep these as reference/validation limits.
"""

import os


# ---------------------------------------------------------------------------
# Maximum dimensions (from fmodules.inc) - used only for validation
# ---------------------------------------------------------------------------
MAXREACH = 30
MAXPRINT = 30
MAXBOUND = 200
MAXSEG = 5000
MAXSOLUTE = 3
MAXFLOWLOC = 30

# OTIS-P specific
MAXOBS = 200
MAXPAR = 10


def getline(lines, idx):
    """Read the next non-comment, non-blank line from a list of lines.

    Mimics the Fortran GETLINE subroutine that skips lines beginning with '#'.

    Parameters
    ----------
    lines : list of str
        All lines from the file.
    idx : int
        Current index into *lines*.

    Returns
    -------
    line : str
        The next data line (stripped).
    idx : int
        Updated index pointing past the returned line.
    """
    while idx < len(lines):
        line = lines[idx].strip()
        idx += 1
        if line and not line.startswith('#'):
            return line, idx
    return '', idx


def read_control_file(filename):
    """Parse an OTIS control file (control.inp).

    The control file lists the names of the parameter file, flow file,
    and solute/sorption output files (one per line, comments start with '#').

    Parameters
    ----------
    filename : str
        Path to the control file.

    Returns
    -------
    dict with keys:
        param_file, flow_file, solute_files (list), sorption_files (list)
    """
    with open(filename, 'r') as f:
        all_lines = f.readlines()

    base_path = os.path.dirname(filename)
    data_lines = [l.strip() for l in all_lines if l.strip() and not l.strip().startswith('#')]

    param_file = os.path.join(base_path, data_lines[0])
    flow_file = os.path.join(base_path, data_lines[1])
    # Remaining lines are solute output files (and possibly sorption files)
    remaining = [os.path.join(base_path, l) for l in data_lines[2:]]

    return {
        'param_file': param_file,
        'flow_file': flow_file,
        'output_files': remaining,
    }
