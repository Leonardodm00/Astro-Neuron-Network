"""Spec-derived tests of SPEC Block 18 (the Sigma floor of campaign n02) and
of the Block 4 launch package it amends. Oracles: SPEC.md Block 18 "The
patch", "After the patch", "Launcher and worker"; Block 4 dry-run lines.

Every expected value is written from the spec (numbers typed here), never
obtained from the code under test.
"""
import os
import re
import shutil
import stat
import sys
import tempfile

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(__file__))
from _spec_helpers import (CAMPAIGN_FREEZE, EXPECTED_FREE, build_lcdup,  # noqa: E402
                           import_registry, run)

MARK = '[LindaColloDUP Sigma floor 2026-12-04]'


@pytest.fixture(scope='module')
def tree():
    d = tempfile.mkdtemp(prefix='spec18_')
    unpatched = build_lcdup(os.path.join(d, 'u'), patches=('freeze', 'box'))
    yield d, unpatched
    shutil.rmtree(d, ignore_errors=True)


def _fresh(tree, name, patches=('freeze', 'box')):
    d, _ = tree
    return build_lcdup(os.path.join(d, name), patches=patches)


# ---------------------------------------------------------------- the patch

def test_patch_changes_exactly_the_sigma_row(tree):
    lc = _fresh(tree, 'p1')
    path = os.path.join(lc, 'HPC_main_sweep.py')
    before = open(path).read().splitlines()
    mode_before = stat.S_IMODE(os.stat(path).st_mode)
    r = run([sys.executable, 'apply_sigma_floor_patch.py'], cwd=lc)
    assert r.returncode == 0 and 'PATCHED' in r.stdout, r.stdout
    after = open(path).read().splitlines()
    assert len(before) == len(after)
    diff = [i for i, (a, b) in enumerate(zip(before, after)) if a != b]
    assert len(diff) == 1, diff                       # spec: nothing else changes
    new = after[diff[0]]
    assert '# 0  Sigma' in new and new.count(MARK) == 1
    m = re.match(r'^\s*\(\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*\)', new)
    assert (float(m.group(1)), float(m.group(2))) == (2.0, 15.0)
    assert open(path).read().count(MARK) == 1
    backups = [f for f in os.listdir(lc) if f.startswith('HPC_main_sweep.py.bak-sigma-')]
    assert len(backups) == 1                          # spec: timestamped .bak-sigma-<stamp>
    assert open(os.path.join(lc, backups[0])).read().splitlines() == before
    assert stat.S_IMODE(os.stat(path).st_mode) == mode_before
    # second run: no-op, ALREADY PATCHED, exit 0
    text1 = open(path).read()
    r2 = run([sys.executable, 'apply_sigma_floor_patch.py'], cwd=lc)
    assert r2.returncode == 0 and 'ALREADY PATCHED' in r2.stdout
    assert open(path).read() == text1


def test_after_the_patch_registry(tree):
    _, unpatched = tree
    lc = _fresh(tree, 'p2', patches=('freeze', 'box', 'sigma'))
    a = import_registry(lc)
    b = import_registry(unpatched)
    assert a['names'][0] == 'Sigma'
    np.testing.assert_array_equal(a['bounds'][0], [2.0, 15.0])
    assert 0 not in a['log']                          # log10(15/2) = 0.875 < 1
    np.testing.assert_array_equal(a['theta'][0], [2.0, 15.0])   # theta = Sigma / mV
    np.testing.assert_array_equal(np.array(a['bounds'])[1:], np.array(b['bounds'])[1:])
    assert a['log'] == b['log']
    np.testing.assert_array_equal(np.array(a['theta'])[1:], np.array(b['theta'])[1:])


def test_freeze_still_leaves_13_free_axes(tree):
    lc = _fresh(tree, 'p3', patches=('freeze', 'box', 'sigma'))
    code = ('import sys; sys.path.insert(0, %r); import HPC_main_sweep as S; '
            'a = S._apply_freeze(%r, S.resolve_sweep_group("neuron_synapse")); '
            'print("@@" + ",".join(S.PARAM_NAMES[k] for k in a))' % (lc, CAMPAIGN_FREEZE))
    r = run([sys.executable, '-c', code], cwd=lc)
    got = [ln for ln in r.stdout.splitlines() if ln.startswith('@@')][0][2:].split(',')
    assert set(got) == EXPECTED_FREE and len(got) == 13


@pytest.mark.parametrize('case', ['cr', 'dup', 'other_box', 'target_no_marker',
                                  'partial', 'log_target'])
def test_refusals_write_nothing(tree, case):
    lc = _fresh(tree, 'r_' + case)
    path = os.path.join(lc, 'HPC_main_sweep.py')
    text = open(path).read()
    row = [ln for ln in text.splitlines() if '# 0  Sigma' in ln][0]
    if case == 'cr':
        data = text.replace('\n', '\r\n').encode()
    elif case == 'dup':
        data = text.replace(row, row + '\n' + row).encode()
    elif case == 'other_box':
        data = text.replace(row, row.replace('(3.0,', '(4.0,')).encode()
    elif case == 'target_no_marker':
        data = text.replace(row, row.replace('(3.0,', '(2.0,')).encode()
    elif case == 'partial':
        data = text.replace(row, row + '  ' + MARK).encode()
    elif case == 'log_target':
        # the script's TARGET_BOX cannot be changed from the CLI: exercise the
        # rule through the documented function, on the real file text
        sys.path.insert(0, lc)
        try:
            import importlib
            mod = importlib.import_module('apply_sigma_floor_patch')
            importlib.reload(mod)
            new, status, problems = mod.patch_text(text, target=(1.5, 15.0))
        finally:
            sys.path.remove(lc)
        assert status == 'refused' and new == text and problems
        return
    open(path, 'wb').write(data)
    r = run([sys.executable, 'apply_sigma_floor_patch.py'], cwd=lc)
    assert r.returncode == 1 and 'REFUSED' in r.stdout, (case, r.stdout)
    assert open(path, 'rb').read() == data
    assert not [f for f in os.listdir(lc) if '.bak-sigma-' in f]


def test_self_test_passes():
    from _spec_helpers import LCDUP
    r = run([sys.executable, 'apply_sigma_floor_patch.py', '--self-test'], cwd=LCDUP)
    assert r.returncode == 0 and 'SELF-TEST: PASS' in r.stdout


# ------------------------------------------------------- launcher and worker

def _stub_env(tree, lc, tag):
    d, _ = tree
    stub = os.path.join(d, 'stub_' + tag)
    os.makedirs(stub, exist_ok=True)
    q = os.path.join(stub, 'qsub')
    open(q, 'w').write('#!/bin/bash\necho "QSUB $*" >> %s/qsub.log\necho 123.stub\n' % stub)
    os.chmod(q, 0o755)
    scan = os.path.join(d, 'scan_' + tag)
    os.makedirs(scan, exist_ok=True)
    return {'PATH': stub + os.pathsep + os.environ['PATH'], 'SEED_SCAN_TREE': scan,
            'SIZING_CONFIRMED': '1', 'REFRACTORY_CLAMP': 'yes', 'DRYRUN': '1'}, stub


def test_launcher_dry_run_patched(tree):
    lc = _fresh(tree, 'l1', patches=('freeze', 'box', 'sigma'))
    env, stub = _stub_env(tree, lc, 'l1')
    r = run(['bash', 'launch_LCDUP.sh'], cwd=lc, env=env)
    out = r.stdout
    assert r.returncode == 0, r.stdout + r.stderr
    assert 'Sigma box      : [2, 15] mV (linear)' in out
    assert 'lcdup15_rho1300_neur_n02' in out                   # default tag (Block 18)
    assert 'conn_prob      : U[0.01, 0.4] per topology' in out    # Block 4 [2026-11-02]
    assert 'g boxes        : g_ampa [0.01, 10.0] nS; g_nmda [0.01, 10.0] nS' in out
    assert re.search(r'-q cfd -l select=1:ncpus=192,walltime=24:00:00 \\\s+-J 0-162%1', out)
    assert re.search(r'-q cpu -l select=1:ncpus=48,walltime=24:00:00 \\\s+-J 0-651%4', out)
    assert 'SIGMA_FLOOR=2' in out                              # forwarded with qsub -v
    assert not os.path.exists(os.path.join(stub, 'qsub.log'))  # DRYRUN submits nothing
    assert 'Nn=159' in out


def test_launcher_refuses_unpatched_default(tree):
    lc = _fresh(tree, 'l2')
    env, _ = _stub_env(tree, lc, 'l2')
    r = run(['bash', 'launch_LCDUP.sh'], cwd=lc, env=env)
    assert r.returncode == 2
    assert 'apply_sigma_floor_patch.py' in r.stderr


def test_launcher_sigma_floor_3_unpatched_passes(tree):
    lc = _fresh(tree, 'l3')
    env, _ = _stub_env(tree, lc, 'l3')
    env['SIGMA_FLOOR'] = '3'
    env['CAMPAIGN_TAG'] = 'n01box_test'
    r = run(['bash', 'launch_LCDUP.sh'], cwd=lc, env=env)
    assert r.returncode == 0, r.stderr
    assert 'Sigma box      : [3, 15] mV (linear)' in r.stdout


@pytest.mark.parametrize('case', ['dup_row', 'log_box', 'floor_mismatch'])
def test_launcher_sigma_refusals(tree, case):
    lc = _fresh(tree, 'l4' + case)
    env, _ = _stub_env(tree, lc, 'l4' + case)
    path = os.path.join(lc, 'HPC_main_sweep.py')
    text = open(path).read()
    row = [ln for ln in text.splitlines() if '# 0  Sigma' in ln][0]
    if case == 'dup_row':
        text = text.replace(row, row + '\n' + row)
        env['SIGMA_FLOOR'] = '3'
    elif case == 'log_box':
        text = text.replace(row, row.replace('(3.0,', '(1.5,'))
        env['SIGMA_FLOOR'] = '1.5'
    else:
        env['SIGMA_FLOOR'] = '2.5'
    open(path, 'w').write(text)
    r = run(['bash', 'launch_LCDUP.sh'], cwd=lc, env=env)
    assert r.returncode == 2, (case, r.returncode, r.stderr[-400:])


def test_launcher_other_guards_unchanged(tree):
    lc = _fresh(tree, 'l5', patches=('freeze', 'box', 'sigma'))
    env, _ = _stub_env(tree, lc, 'l5')
    env['SIZING_CONFIRMED'] = '0'
    assert run(['bash', 'launch_LCDUP.sh'], cwd=lc, env=env).returncode == 3
    env['SIZING_CONFIRMED'] = '1'
    env['REFRACTORY_CLAMP'] = 'no'
    assert run(['bash', 'launch_LCDUP.sh'], cwd=lc, env=env).returncode == 4


def test_worker_sigma_check(tree):
    """submit_LCDUP.sh: with SIGMA_FLOOR set and a file that disagrees, exit 2
    before anything runs; without SIGMA_FLOOR the check is not made."""
    lc = _fresh(tree, 'w1')
    base = {'REPO_DIR': lc, 'PBS_O_WORKDIR': lc, 'LCDUP_NO_ENV': '1', 'PBS_NCPUS': '1',
            'SEED_BASE': '1000', 'CAMPAIGN_TAG': 'wtest', 'NODETAG': 'w',
            'FREEZE_ENC': 'Cm:I_inj:VA@-48:DeltaA:VR@-58.2:EC50_ampa:EC50_nmda:alpha_syn:O_G:Omega_G',
            'N_TOPOLOGIES': '0'}
    r = run(['bash', 'submit_LCDUP.sh'], cwd=lc, env=dict(base, SIGMA_FLOOR='2'), timeout=120)
    assert r.returncode == 2 and 'Sigma box [3, 15]' in r.stderr, r.stderr[-500:]
    r2 = run(['bash', 'submit_LCDUP.sh'], cwd=lc, env=dict(base, SIGMA_FLOOR='3', DRYRUN='1'),
             timeout=120)
    assert 'Sigma box              : [3, 15] mV (linear)' in r2.stdout, r2.stdout[-800:] + r2.stderr[-800:]


def test_scripts_bytes():
    from _spec_helpers import LCDUP
    for f in ('launch_LCDUP.sh', 'submit_LCDUP.sh', 'apply_sigma_floor_patch.py',
              'smoke_test_sigma_floor.py'):
        b = open(os.path.join(LCDUP, f), 'rb').read()
        assert b.count(b'\r') == 0 and max(b) < 128, f
    for f in ('launch_LCDUP.sh', 'submit_LCDUP.sh'):
        assert run(['bash', '-n', os.path.join(LCDUP, f)]).returncode == 0
