"""Shared helpers of the spec-derived tests (tester, 2026-12-04).

Nothing here calls the code under test to compute an expected value: the
helpers only build scratch folders (the LindaColloDUP procedure of
APPLY_LCDUP.txt step 0 and the patches of step 4) and run commands.
"""
import os
import shutil
import subprocess
import sys

REPO = os.path.realpath(os.path.join(os.path.dirname(__file__), '..', '..'))
ROOT = os.path.join(REPO, 'hpc', 'Phenomenological_finalv1')
LCDUP = os.path.join(ROOT, 'LindaColloDUP')
RC = os.path.join(REPO, 'hpc', 'replay_compare')
RANGE = os.path.join(REPO, 'hpc', 'range_check')

# APPLY_LCDUP.txt step 0: the 7 pipeline files copied from the root folder.
STEP0_FILES = ('HPC_main_sweep.py', 'HPC_single_run.py', 'ASD_fun_BD_cpp.py',
               'aggregate_sweep.py', 'burst_metrics.py', 'burst_plots.py',
               'synapse_pdist.csv')

# Block 4: the campaign freeze list and its 13 free axes.
CAMPAIGN_FREEZE = ('Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa,EC50_nmda,'
                   'alpha_syn,O_G,Omega_G')
EXPECTED_FREE = {'Sigma', 'gbarA', 'delta_gA', 'tauA', 'U_0_ar', 'U_max', 'U_0_sr',
                 'Omega_f_sr', 'Omega_f_ar', 'Omega_d', 'g_ampa', 'g_nmda', 'x0'}


def build_lcdup(dest, patches=('freeze', 'box')):
    """A scratch copy of hpc/Phenomenological_finalv1/ (so that '..' resolves
    as in the clone) with the LindaColloDUP package and the step-0 copies.
    patches: any of 'freeze', 'box', 'sigma', applied in that order.
    Returns the LindaColloDUP folder."""
    root = os.path.join(dest, 'hpc', 'Phenomenological_finalv1')
    os.makedirs(root)
    for f in STEP0_FILES:
        shutil.copy2(os.path.join(ROOT, f), root)
    lc = os.path.join(root, 'LindaColloDUP')
    shutil.copytree(LCDUP, lc)
    for f in STEP0_FILES:
        shutil.copy2(os.path.join(ROOT, f), lc)
    script = {'freeze': 'apply_freeze_patch.py', 'box': 'apply_box_patch.py',
              'sigma': 'apply_sigma_floor_patch.py'}
    for p in patches:
        r = subprocess.run([sys.executable, script[p]], cwd=lc, capture_output=True, text=True)
        assert r.returncode == 0, (p, r.stdout, r.stderr)
    return lc


def run(cmd, cwd=None, env=None, timeout=600, input=None):
    e = dict(os.environ)
    if env:
        e.update(env)
    return subprocess.run(cmd, cwd=cwd, env=e, capture_output=True, text=True,
                          timeout=timeout, input=input)


def import_registry(lib_dir):
    """PARAM_NAMES, PARAM_BOUNDS, LOG_PARAMS, PARAM_BOUNDS_THETA, NOMINAL_PARAMS
    of lib_dir/HPC_main_sweep.py, imported in a subprocess (a fresh module)."""
    import json
    code = ('import json, sys; sys.path.insert(0, %r); import HPC_main_sweep as S; '
            'print("@@" + json.dumps({"names": list(S.PARAM_NAMES), '
            '"bounds": S.PARAM_BOUNDS.tolist(), "log": sorted(int(i) for i in S.LOG_PARAMS), '
            '"theta": S.PARAM_BOUNDS_THETA.tolist(), "nominal": [float(x) for x in S.NOMINAL_PARAMS], '
            '"all": sorted(int(i) for i in S.resolve_sweep_group("all")), '
            '"ns": sorted(int(i) for i in S.resolve_sweep_group("neuron_synapse"))}))' % lib_dir)
    r = run([sys.executable, '-c', code], cwd=lib_dir)
    assert r.returncode == 0, r.stderr
    line = [ln for ln in r.stdout.splitlines() if ln.startswith('@@')][-1]
    return json.loads(line[2:])
