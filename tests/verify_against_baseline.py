"""Verify current results against captured baseline.

Run after each refactoring phase to ensure numerical equivalence.

Usage:
    python tests/verify_against_baseline.py
"""
import sys, os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
BASELINE = os.path.join(ROOT, 'tests', 'baseline')

ATOL = 1e-10  # absolute tolerance for floating-point comparison
RTOL = 1e-8   # relative tolerance


def compare_npz(label, baseline_file, current_data):
    """Compare current results against a baseline .npz file."""
    if not os.path.exists(baseline_file):
        print(f'  {label}: SKIP (no baseline)')
        return True

    base = np.load(baseline_file)
    passed = True
    for key in base.files:
        if key not in current_data:
            print(f'  {label}/{key}: MISSING in current results')
            passed = False
            continue
        b = base[key]
        c = current_data[key]
        if b.shape != c.shape:
            print(f'  {label}/{key}: SHAPE MISMATCH {b.shape} vs {c.shape}')
            passed = False
            continue
        if np.allclose(b, c, atol=ATOL, rtol=RTOL):
            maxdiff = np.max(np.abs(b - c))
            print(f'  {label}/{key}: PASS (max diff = {maxdiff:.2e})')
        else:
            maxdiff = np.max(np.abs(b - c))
            maxrel = np.max(np.abs(b - c) / (np.abs(b) + 1e-30))
            print(f'  {label}/{key}: FAIL (max abs = {maxdiff:.2e}, '
                  f'max rel = {maxrel:.2e})')
            passed = False
    return passed


def verify_otis():
    """Verify OTIS forward solver for all 6 apps."""
    from pyotis.otis import run_otis

    APPS = {
        'app1': 'examples/app1/control.inp',
        'app2': 'examples/app2/control.inp',
        'app3': 'examples/app3/control.inp',
        'app4': 'examples/app4/control.inp',
        'app5': 'examples/app5/run3/control.inp',
        'app6': 'examples/app6/run3/control.inp',
    }

    import tempfile

    all_pass = True
    for name, ctrl in APPS.items():
        ctrl_path = os.path.join(ROOT, ctrl)
        if not os.path.exists(ctrl_path):
            print(f'  {name}: SKIP (control file not found)')
            continue
        # Write forward outputs to a scratch dir so we never clobber the
        # observed-data files that OTIS-P decks reuse as output names.
        res = run_otis(ctrl_path, output_dir=tempfile.mkdtemp())
        current = {'times': np.asarray(res['times'])}
        for loc, arr in res['conc'].items():
            a = np.asarray(arr)
            if a.size > 0:
                current[f'conc_{loc:.2f}'] = a
        for loc, arr in res['conc2'].items():
            a = np.asarray(arr)
            if a.size > 0:
                current[f'conc2_{loc:.2f}'] = a

        baseline_file = os.path.join(BASELINE, f'{name}.npz')
        ok = compare_npz(name, baseline_file, current)
        if not ok:
            all_pass = False
    return all_pass


def verify_otisp():
    """Verify OTIS-P calibration for App 5."""
    from pyotis.otisp import run_otisp

    res = run_otisp(
        os.path.join(ROOT, 'examples/app5/run3/control.inp'),
        os.path.join(ROOT, 'examples/app5/run2/data.inp'),
        os.path.join(ROOT, 'examples/app5/run3/star.inp'),
    )
    current = {}
    for i, r in enumerate(res.get('estimates', [])):
        if r is not None:
            current[f'reach{i}_params'] = np.array(r)
    if res.get('final_rss') is not None:
        current['final_rss'] = np.array(res['final_rss'])

    return compare_npz('otisp_app5',
                       os.path.join(BASELINE, 'otisp_app5.npz'), current)


def verify_eotis():
    """Verify E-OTIS conservative and reactive benchmarks."""
    from pyotis.eotis import run_eotis, run_eotis_conservative
    from pyotis.eotis_reactions import ReachParams, BackgroundConc, ReactionParams

    # Conservative
    res_con = run_eotis_conservative(
        dx=5.0, dt=1.0, T_total=900.0,
        injection_mass=10.0, injection_volume=1.0, injection_duration=60,
        A=0.4, As=0.2, D=0.5, alpha=1e-4,
    )
    loc_idx = int(np.argmin(np.abs(res_con['x'] - 140.0)))
    current_con = {
        'x': res_con['x'], 't': res_con['t'],
        'mc_140m': res_con['mc'][loc_idx, :],
        'sz_140m': res_con['sz'][loc_idx, :],
    }
    ok1 = compare_npz('eotis_conservative',
                      os.path.join(BASELINE, 'eotis_conservative.npz'),
                      current_con)

    # Reactive
    reach = ReachParams(reach_length=200.0, discharge=0.005, temperature=15.0)
    bg = BackgroundConc()
    rp = ReactionParams()
    res_react = run_eotis(
        dx=5.0, dt=1.0, T_total=900.0,
        injection_mass=10.0, injection_volume=1.0, injection_duration=60,
        A=0.4, As=0.2, D=0.5, alpha=1e-4,
        injection_species='dissp',
        reach=reach, bg=bg, rp=rp,
    )
    loc_idx = int(np.argmin(np.abs(res_react['x'] - 140.0)))
    current_react = {'t': res_react['t']}
    for sp in res_react['mc']:
        current_react[f'mc_{sp}_140m'] = res_react['mc'][sp][loc_idx, :]
        current_react[f'sz_{sp}_140m'] = res_react['sz'][sp][loc_idx, :]
    ok2 = compare_npz('eotis_reactive',
                      os.path.join(BASELINE, 'eotis_reactive.npz'),
                      current_react)

    return ok1 and ok2


if __name__ == '__main__':
    print('=' * 60)
    print('  PyOTIS Regression Test Against Baseline')
    print('=' * 60)

    print('\n--- OTIS Forward Solver (6 apps) ---')
    otis_ok = verify_otis()

    print('\n--- OTIS-P Calibration (App 5) ---')
    otisp_ok = verify_otisp()

    print('\n--- E-OTIS (conservative + reactive) ---')
    eotis_ok = verify_eotis()

    print('\n' + '=' * 60)
    if otis_ok and otisp_ok and eotis_ok:
        print('  ALL TESTS PASSED')
    else:
        print('  SOME TESTS FAILED')
        if not otis_ok:
            print('    - OTIS forward solver')
        if not otisp_ok:
            print('    - OTIS-P calibration')
        if not eotis_ok:
            print('    - E-OTIS')
    print('=' * 60)
