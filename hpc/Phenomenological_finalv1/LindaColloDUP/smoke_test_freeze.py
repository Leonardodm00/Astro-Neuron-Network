#!/usr/bin/env python3
"""
smoke_test_freeze.py -- checks the --freeze patch, the g box patch, the n02
ranges patch, the n03 x0 patch and the LindaColloDUP axis set.

Run inside the LindaColloDUP folder, after apply_freeze_patch.py,
apply_box_patch.py, apply_n02_ranges_patch.py and (campaign n03, the default)
apply_n03_x0_patch.py, with the campaign environment active (numpy +
matplotlib; no brian2, no compilation):

    conda activate brian_final
    python smoke_test_freeze.py                 # ~10 s, campaign n03
    python smoke_test_freeze.py --ranges n02    # a copy without the x0 patch, n02's freeze list
    python smoke_test_freeze.py --freeze "..."  # test another freeze list

Expected last line:  RESULT: <n> passed, 0 failed
Exit status 0 iff every check passes.

Checks
  T1  the patch is present: _apply_freeze exists, --freeze parses
  T2  empty --freeze changes nothing
  T3  the campaign freeze list leaves exactly the 13 agreed free axes
  T4  NAME=VALUE replaces the nominal value; NAME alone keeps it
  T5  bad lists are refused (unknown, outside the group, repeated, bad value)
  T6  build_axis_declaration: 13 run_args axes + conn_prob swept, frozen axes
      fixed at the right values, no gliotransmission axis swept
  T7  main() end to end with --n_topologies 0: job_args.json records the
      13 free axes, the freeze list, the frozen values and the g boxes
      (g_ampa [0.01, 10] nS, g_nmda [0.01, 30] nS since campaign n02; no
      simulation)
  T8  the g boxes (box patch 2026-10-30, n02 ranges patch 2026-12-04):
      g_ampa spans [0.01, 10] nS and g_nmda [0.01, 30] nS, both log-uniform,
      theta box [ln lo, ln hi]; the file carries both box markers
  T9  submit_LCDUP.sh (2026-10-31) takes its interpreter from CONDA_PREFIX:
      run with stub module and conda (whose activate points CONDA_PREFIX at
      a stub environment) and a stub python function on PATH, the worker and
      the manifest rebuild go to CONDA_PREFIX/bin/python and never to the
      python on PATH (on davinci a module-loaded python can win there);
      the worker's stub file has the five rows at the n02 boxes, the 6
      markers and the discard line, and RANGES=n02 is set, so the worker's
      ranges check runs and passes
  T10 the n02 ranges patch (SPEC Block 18, 2026-12-04, D-009, D-016): the marker 6
      times, once on each of the five rows, and the discard line;
      PARAM_BOUNDS[0, 4, 10, 15, 16] = (1, 15), (3, 20000), (0.02, 4.5),
      (0.01, 30), (0.005, 30); index 0 not in LOG_PARAMS and LOG_PARAMS equal to the
      clone's root registry's (../HPC_main_sweep.py, imported in a
      subprocess); PARAM_BOUNDS_THETA of the five axes = (1, 15),
      (ln 3, ln 20000), (ln 0.02, ln 4.5), (ln 0.01, ln 30), (ln 0.005, ln 30); every other row
      of PARAM_BOUNDS equal to the root registry's, g_ampa's to the g box
      (and, with --ranges n03, x0's to the n03 box);
      theta_to_natural of sample_theta draws inside PARAM_BOUNDS on every
      axis, with Sigma equal to theta_0
  T11 the x0 box (SPEC Block 30, 2026-12-23, D-047). --ranges n03: the marker
      of apply_n03_x0_patch.py once, on the row "# 17 x0"; PARAM_BOUNDS[17] =
      (0.01, 0.5), log, theta (ln 0.01, ln 0.5). --ranges n02: no such marker
      and the registry's (0.05, 0.5).
  With --ranges n03 (the default) the freeze list is campaign n03's (EC50_ampa
  and EC50_nmda held at 6.4 and 3.87 mM, D-046), T7 expects x0 [0.01, 0.5] log
  among the swept axes and T9's worker stub carries the x0 row with its marker
  and RANGES=n03; with --ranges n02 the list is n02's and T9 runs with
  RANGES=n02 on a stub whose x0 row is the registry's.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

# The campaign's freeze list (keep identical to FREEZE in launch_LCDUP.sh):
# campaign n03, EC50_ampa and EC50_nmda held at 6.4 and 3.87 mM (D-046).
CAMPAIGN_FREEZE = ('Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa=6.4,EC50_nmda=3.87,'
                   'alpha_syn,O_G,Omega_G')
# Campaign n02's list (the two constants at their nominals), used with --ranges n02.
N02_FREEZE = ('Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa,EC50_nmda,'
              'alpha_syn,O_G,Omega_G')
# The g boxes after apply_box_patch.py (g_ampa; keep identical to BOXES there)
# and apply_n02_ranges_patch.py (g_nmda; keep identical to ROWS there).
CAMPAIGN_G_BOXES = {'g_ampa': (0.01, 10.0), 'g_nmda': (0.01, 30.0)}
BOX_MARK = '[LindaColloDUP box 2026-10-30]'
# The five rows after apply_n02_ranges_patch.py (keep identical to ROWS there):
# registry index -> (name, n02 box, log axis), natural units (mV, ms, 1/s, nS, nS).
N02_ROWS = {0: ('Sigma', (1.0, 15.0), False), 4: ('tauA', (3.0, 20000.0), True),
            10: ('Omega_d', (0.02, 4.5), True),
            15: ('g_nmda', (0.01, 30.0), True), 16: ('delta_gA', (0.005, 30.0), True)}
N02_MARK = '[LindaColloDUP n02 ranges 2026-12-04]'
N02_DISCARD = ('LOG_PARAMS.discard(0)   # ' + N02_MARK +
               ' Sigma stays linear on [1, 15] mV (D-009)')
# The row of x0: after apply_n03_x0_patch.py (keep identical to NEW_BOX and MARK
# there), and the registry's box without it.
X0_INDEX = 17
N03_X0_BOX = (0.01, 0.5)
REGISTRY_X0_BOX = (0.05, 0.5)
N03_MARK = '[LindaColloDUP n03 x0 2026-12-23]'
EXPECTED_FREE = {'Sigma', 'gbarA', 'delta_gA', 'tauA',
                 'U_0_ar', 'U_max', 'U_0_sr', 'Omega_f_sr', 'Omega_f_ar', 'Omega_d',
                 'g_ampa', 'g_nmda', 'x0'}
GLIO_COUPLING = {'alpha_syn', 'O_G', 'Omega_G'}   # inert under MODE=Neuronal

_n_pass = 0
_n_fail = 0


def check(cond, msg):
    global _n_pass, _n_fail
    if cond:
        _n_pass += 1
        print('  ok   ' + msg)
    else:
        _n_fail += 1
        print('  FAIL ' + msg)


def parse_values(spec):
    out = {}
    for item in spec.split(','):
        item = item.strip()
        if not item:
            continue
        name, _, val = item.partition('=')
        out[name.strip()] = float(val) if val.strip() else None
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--freeze', default=None,
                    help="default: the campaign's list for --ranges (n03's, or n02's)")
    ap.add_argument('--group', default='neuron_synapse')
    ap.add_argument('--ranges', choices=('n03', 'n02'), default='n03',
                    help='n03: the copy has the x0 patch (default); n02: it has not')
    a = ap.parse_args()
    if a.freeze is None:
        a.freeze = CAMPAIGN_FREEZE if a.ranges == 'n03' else N02_FREEZE
    x0_box = N03_X0_BOX if a.ranges == 'n03' else REGISTRY_X0_BOX

    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, here)
    import HPC_main_sweep as S

    print('=' * 72)
    print('smoke_test_freeze -- %s (N_DIMS=%d)' % (os.path.join(here, 'HPC_main_sweep.py'), S.N_DIMS))
    print('freeze list: ' + a.freeze)
    print('ranges     : ' + a.ranges)
    print('=' * 72)
    nominal0 = np.array(S.NOMINAL_PARAMS, dtype=np.float64).copy()
    # The 37-D pipeline has the astrocyte contact gate; pass it switched off
    # exactly as submit_LCDUP.sh does (the 36-D pipeline has no such flags).
    opts = {o for act in S.build_parser()._actions for o in act.option_strings}
    gate_off = (['--stoa_gate_lo', '1.0', '--stoa_gate_hi', '1.0']
                if '--stoa_gate_lo' in opts else [])
    print('contact-gate flags: %s' % ('present, passed as 1.0/1.0' if gate_off else 'absent (36-D)'))

    def reset():
        S.NOMINAL_PARAMS[:] = nominal0

    print('\n[T1] patch present')
    check(hasattr(S, '_apply_freeze'), '_apply_freeze defined')
    try:
        ns = S.build_parser().parse_args(['--out_dir', 'x', '--freeze', 'Cm'])
        check(ns.freeze == 'Cm', '--freeze parses into args.freeze')
    except SystemExit:
        check(False, '--freeze parses into args.freeze')
    ns0 = S.build_parser().parse_args(['--out_dir', 'x'])
    check(ns0.freeze == '', '--freeze defaults to empty')

    group = S.resolve_sweep_group(a.group)
    print('\n[T2] empty freeze is a no-op')
    check(S._apply_freeze('', group) == sorted(group), "'' returns the group unchanged")
    check(np.array_equal(S.NOMINAL_PARAMS, nominal0), "'' leaves NOMINAL_PARAMS unchanged")

    print('\n[T3] campaign axis set')
    reset()
    act = S._apply_freeze(a.freeze, group)
    names = [S.PARAM_NAMES[i] for i in act]
    check(set(names) == EXPECTED_FREE,
          'free axes == the agreed 13 (got %d: %s)' % (len(names), names))
    check(act == sorted(act), 'returned indices sorted')
    check(not set(names) & GLIO_COUPLING, 'alpha_syn, O_G, Omega_G not free')
    missing = [n for n in EXPECTED_FREE if n not in S.PARAM_NAMES]
    check(not missing, 'every expected axis exists in this registry %s' % (missing or ''))

    print('\n[T4] frozen values')
    vals = parse_values(a.freeze)
    for name, v in sorted(vals.items()):
        k = S.PARAM_NAMES.index(name)
        want = nominal0[k] if v is None else v
        check(abs(S.NOMINAL_PARAMS[k] - want) < 1e-12,
              '%-10s frozen at %g (%s)' % (name, want, 'nominal' if v is None else 'given'))
    untouched = [i for i in range(S.N_DIMS) if S.PARAM_NAMES[i] not in vals]
    check(np.array_equal(S.NOMINAL_PARAMS[untouched], nominal0[untouched]),
          'no other nominal value changed')
    # The campaign's VA/VR values equal the registry nominals, so the checks
    # above cannot see a broken NAME=VALUE path; test it with a value that is not.
    reset()
    kva = S.PARAM_NAMES.index('VA')
    probe = float(nominal0[kva]) - 2.0
    S._apply_freeze('VA=%g' % probe, group)
    check(abs(S.NOMINAL_PARAMS[kva] - probe) < 1e-12 and abs(probe - nominal0[kva]) > 1.0,
          'NAME=VALUE overrides a nominal (VA=%g, nominal %g)' % (probe, nominal0[kva]))
    reset()
    S._apply_freeze(a.freeze, group)

    print('\n[T5] bad freeze lists are refused')
    for bad, why in (('NoSuchAxis', 'unknown name'),
                     ('O_beta', 'axis outside the group'),
                     ('Cm,Cm', 'repeated name'),
                     ('gbarA=0', 'non-positive value on a log axis'),
                     ('VA=nan', 'non-finite value')):
        reset()
        try:
            S._apply_freeze(bad, group)
            check(False, '%-14r refused (%s)' % (bad, why))
        except ValueError:
            check(True, '%-14r refused (%s)' % (bad, why))
    reset()

    print('\n[T6] axis declaration')
    act = S._apply_freeze(a.freeze, group)
    ns = S.build_parser().parse_args(['--out_dir', 'x', '--mode', 'Neuronal',
                                      '--sweep_group', a.group, '--freeze', a.freeze]
                                     + gate_off)
    d = S.build_axis_declaration(ns, act)
    run_level = {k for k, v in d['swept_axes'].items() if v.get('level') == 'run_args'}
    check(run_level == EXPECTED_FREE, 'swept run_args axes == the 13')
    check('conn_prob' in d['swept_axes'], 'conn_prob swept at topology level')
    for name, v in vals.items():
        if v is not None:
            check(abs(d['fixed_axes'].get(name, float('nan')) - v) < 1e-12,
                  'declaration fixes %s at %g' % (name, v))
    check(not run_level & GLIO_COUPLING, 'no gliotransmission-coupling axis swept')
    reset()

    print('\n[T7] main() end to end, --n_topologies 0 (no simulation)')
    tmp = tempfile.mkdtemp(prefix='freeze_smoke_')
    try:
        argv = ['HPC_main_sweep.py', '--out_dir', tmp, '--lib_dir', here,
                '--n_topologies', '0', '--n_workers', '1', '--mode', 'Neuronal',
                '--sweep_group', a.group, '--freeze', a.freeze,
                '--density', '1300', '--c_max', '350', '--Na', '0',
                '--seed_master', '12345'] + gate_off
        old = sys.argv
        sys.argv = argv
        try:
            S.main()
        finally:
            sys.argv = old
        ja = json.load(open(os.path.join(tmp, 'job_args.json')))
        check(set(ja.get('_active_param_names', [])) == EXPECTED_FREE,
              'job_args.json _active_param_names == the 13')
        check(ja.get('freeze') == a.freeze, 'job_args.json records the freeze list')
        check(ja.get('Nn') == 159 and ja.get('Na') == 0,
              'population Nn=159, Na=0 (got Nn=%s, Na=%s)' % (ja.get('Nn'), ja.get('Na')))
        fx = ja.get('_axis_declaration', {}).get('fixed_axes', {})
        for name, v in vals.items():
            if v is not None:
                check(abs(fx.get(name, float('nan')) - v) < 1e-12,
                      'job_args fixed_axes %s == %g' % (name, v))
        sw = ja.get('_axis_declaration', {}).get('swept_axes', {})
        check(all(abs(sw.get(g, {}).get('low', -1) - b[0]) < 1e-12
                  and abs(sw.get(g, {}).get('high', -1) - b[1]) < 1e-12
                  and sw.get(g, {}).get('log') is True for g, b in CAMPAIGN_G_BOXES.items()),
              'job_args swept_axes g_ampa == [%g, %g] nS, g_nmda == [%g, %g] nS, log'
              % (CAMPAIGN_G_BOXES['g_ampa'] + CAMPAIGN_G_BOXES['g_nmda']))
        check(abs(sw.get('x0', {}).get('low', -1) - x0_box[0]) < 1e-12
              and abs(sw.get('x0', {}).get('high', -1) - x0_box[1]) < 1e-12
              and sw.get('x0', {}).get('log') is True,
              'job_args swept_axes x0 == [%g, %g], log (--ranges %s)' % (x0_box + (a.ranges,)))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
        reset()

    print('\n[T8] g boxes (box patch, n02 ranges patch)')
    src = open(os.path.join(here, 'HPC_main_sweep.py'), encoding='utf-8').read()
    check(src.count(BOX_MARK) == 2, 'HPC_main_sweep.py carries both box markers (got %d)' % src.count(BOX_MARK))
    for g, gb in CAMPAIGN_G_BOXES.items():
        k = S.PARAM_NAMES.index(g)
        lo, hi = (float(x) for x in S.PARAM_BOUNDS[k])
        tlo, thi = (float(x) for x in S.PARAM_BOUNDS_THETA[k])
        check(abs(lo - gb[0]) < 1e-12 and abs(hi - gb[1]) < 1e-12
              and k in S.LOG_PARAMS
              and abs(tlo - np.log(gb[0])) < 1e-12 and abs(thi - np.log(gb[1])) < 1e-12,
              '%s box [%g, %g] nS, log, theta [%.4f, %.4f]' % (g, lo, hi, tlo, thi))

    t9_submit(here, a.freeze, a.ranges)
    t10_ranges(here, S, src, a.ranges)
    t11_x0(S, src, a.ranges)

    print('\n' + '=' * 72)
    print('RESULT: %d passed, %d failed' % (_n_pass, _n_fail))
    print('=' * 72)
    return 1 if _n_fail else 0


def t9_submit(here, freeze, ranges):
    """T9: the job script's interpreter comes from CONDA_PREFIX. Runs a copy
    of submit_LCDUP.sh in a scratch folder (stub HPC_main_sweep.py with the
    freeze and box markers), with module and conda as stub shell functions in
    an environment built from scratch, a stub conda.sh whose activate points
    CONDA_PREFIX at a stub environment, and a python function that would log
    PATHPY if the script ever called python from PATH."""
    print('\n[T9] submit_LCDUP.sh takes its python from CONDA_PREFIX (~5 s)')
    t9 = tempfile.mkdtemp(prefix='lcdup_t9_')
    try:
        base = os.path.join(t9, 'condabase')
        os.makedirs(os.path.join(base, 'etc', 'profile.d'))
        open(os.path.join(base, 'etc', 'profile.d', 'conda.sh'), 'w').write(
            'conda() { if [ "${1:-}" = activate ]; then export CONDA_PREFIX="$STUB_BASE/envs/stub"; fi; return 0; }\n'
            'module() { return 0; }\n')
        envbin = os.path.join(base, 'envs', 'stub', 'bin')
        os.makedirs(envbin)
        stub_py = os.path.join(envbin, 'python')
        open(stub_py, 'w').write('#!/bin/sh\nprintf \'%s\\n\' "$*" >> "$STUB_LOG"\nexit 0\n')
        os.chmod(stub_py, 0o755)
        repo = os.path.join(t9, 'repo')
        os.makedirs(repo)
        shutil.copy(os.path.join(here, 'submit_LCDUP.sh'), repo)
        open(os.path.join(repo, 'HPC_main_sweep.py'), 'w').write(
            '# stub\ndef _apply_freeze(\n    (1.0, 15.0),  # 0  Sigma %s\n'
            '    (3.0, 20000.0),  # 4  tauA %s\n'
            '    (0.02, 4.5),  # 10 Omega_d %s\n'
            '    (0.01, 10.0),  # 14 g_ampa %s\n    (0.01, 30.0),  # 15 g_nmda %s  %s\n'
            '    (0.005, 30.0),  # 16 delta_gA %s\n    %s\nLOG_PARAMS = {\n}\n%s\n'
            % (N02_MARK, N02_MARK, N02_MARK, BOX_MARK, BOX_MARK, N02_MARK, N02_MARK,
               ('(0.01, 0.5),  # 17 x0 [dimensionless]  ' + N03_MARK) if ranges == 'n03'
               else '(0.05, 0.5),  # 17 x0 [dimensionless]',
               N02_DISCARD))
        log = os.path.join(t9, 'calls.log')
        funcs = ('python() { printf \'PATHPY %s\\n\' "$*" >> "$STUB_LOG"; return 0; }\n'
                 'conda() { if [ "${1:-}" = info ]; then printf \'%s\\n\' "$STUB_BASE"; fi; return 0; }\n'
                 'module() { return 0; }\n'
                 'export -f python conda module\n'
                 'exec "$BASH" "$1"\n')
        env = dict(PATH=os.environ.get('PATH', '/usr/bin:/bin'), HOME=t9, LC_ALL='C',
                   STUB_LOG=log, STUB_BASE=base, NODETAG='t9', PBS_ARRAY_INDEX='0',
                   FREEZE_ENC=freeze.replace(',', ':').replace('=', '@'),   # as launch_LCDUP.sh encodes it
                   REPO_DIR=repo, PBS_O_WORKDIR=repo, PBS_NCPUS='2', SEED_BASE='1000', CAMPAIGN_TAG='t9',
                   RANGES=ranges)
        bash = shutil.which('bash') or '/bin/bash'
        try:
            r = subprocess.run([bash, '-c', funcs, 't9', os.path.join(repo, 'submit_LCDUP.sh')],
                               env=env, capture_output=True, text=True, timeout=120)
        except (OSError, subprocess.TimeoutExpired) as exc:
            check(False, 'submit_LCDUP.sh ran under the stubs (%s)' % exc)
            return
        calls = open(log).read().splitlines() if os.path.exists(log) else []
        script = os.path.join(repo, 'HPC_main_sweep.py')
        worker = [c for c in calls if c.startswith(script)]
        check(r.returncode == 0 and len(worker) == 2 and '--rebuild_manifest_only' in worker[-1]
              and ('--freeze ' + freeze + ' ') in worker[0] + ' '
              and not any(c.startswith('PATHPY') for c in calls),
              'worker and manifest rebuild ran with CONDA_PREFIX/bin/python, none with a python '
              'from PATH (exit %d, %d calls)' % (r.returncode, len(calls)))
        if r.returncode != 0 or len(worker) != 2:
            tail = (r.stdout + r.stderr).strip().splitlines()[-6:]
            print('    ' + '\n    '.join(tail + calls))
    finally:
        shutil.rmtree(t9, ignore_errors=True)


def t10_ranges(here, S, src, ranges):
    """T10: the n02 ranges patch, read through the imported module (SPEC Block 18)."""
    print('\n[T10] n02 ranges patch')
    lines = src.splitlines()
    marked = [ln for ln in lines if N02_MARK in ln]
    check(src.count(N02_MARK) == 6 and len(marked) == 6
          and all(sum(('# %d' % k) in ln and n in ln for ln in marked) == 1
                  for k, (n, _b, _l) in N02_ROWS.items())
          and lines.count(N02_DISCARD) == 1,
          'HPC_main_sweep.py carries the n02 marker 6 times: once on each of the five rows '
          'and on the discard line (got %d)' % src.count(N02_MARK))
    for k, (name, box, is_log) in sorted(N02_ROWS.items()):
        lo, hi = (float(x) for x in S.PARAM_BOUNDS[k])
        tlo, thi = (float(x) for x in S.PARAM_BOUNDS_THETA[k])
        want_t = (np.log(box[0]), np.log(box[1])) if is_log else box
        # exact: the module computes the same float64 literals and np.log of them
        check(S.PARAM_NAMES[k] == name and lo == box[0] and hi == box[1]
              and (k in S.LOG_PARAMS) == is_log and tlo == want_t[0] and thi == want_t[1],
              'PARAM_BOUNDS[%d] == %s [%g, %g] (%s), theta [%.4f, %.4f] (got [%g, %g], theta [%.4f, %.4f])'
              % (k, name, box[0], box[1], 'log' if is_log else 'linear', want_t[0], want_t[1],
                 lo, hi, tlo, thi))
    check(0 not in S.LOG_PARAMS, 'index 0 (Sigma) not in LOG_PARAMS: the axis stays linear')
    root = os.path.dirname(here)
    code = ('import json, sys; sys.path.insert(0, %r); import HPC_main_sweep as R; '
            'print(json.dumps([list(R.PARAM_NAMES), R.PARAM_BOUNDS.tolist(), '
            'sorted(int(k) for k in R.LOG_PARAMS)]))' % root)
    try:
        r = subprocess.run([sys.executable, '-c', code], cwd=root, capture_output=True,
                           text=True, timeout=300)
        names, rows, root_log = json.loads(r.stdout.strip().splitlines()[-1])
    except Exception as exc:   # reported as a failed check, never hidden
        check(False, 'other PARAM_BOUNDS rows and LOG_PARAMS equal the root registry (%s: %s)'
              % (os.path.join(root, 'HPC_main_sweep.py'), exc))
        return
    check(sorted(int(k) for k in S.LOG_PARAMS) == root_log,
          'LOG_PARAMS equals the root registry\'s (the set without this patch; %d axes)'
          % len(root_log))
    want = np.array(rows, dtype=np.float64)
    ka = S.PARAM_NAMES.index('g_ampa')
    want[ka] = CAMPAIGN_G_BOXES['g_ampa']
    check(tuple(float(x) for x in want[X0_INDEX]) == REGISTRY_X0_BOX,
          'the root registry\'s x0 row is [%g, %g]' % REGISTRY_X0_BOX)
    if ranges == 'n03':
        want[X0_INDEX] = N03_X0_BOX
    others = [i for i in range(S.N_DIMS) if i not in N02_ROWS]
    check(list(names) == list(S.PARAM_NAMES) and want.shape == S.PARAM_BOUNDS.shape
          and np.array_equal(S.PARAM_BOUNDS[others], want[others]),
          'the other %d rows of PARAM_BOUNDS equal the root registry\'s (g_ampa: the g box%s)'
          % (len(others), '; x0: the n03 box' if ranges == 'n03' else ''))
    # 500 draws: any draw outside the box or a Sigma != theta_0 is a failure;
    # the 1e-12 relative slack covers exp(log(x)) roundoff at the bounds only.
    rng = np.random.default_rng(20261204)
    inside, sigma_eq = True, True
    for _ in range(500):
        th = S.sample_theta(rng)
        nat = S.theta_to_natural(th)
        lo, hi = S.PARAM_BOUNDS[:, 0], S.PARAM_BOUNDS[:, 1]
        tol = 1e-12 * np.maximum(1.0, np.abs(S.PARAM_BOUNDS).max(axis=1))
        inside = inside and bool(np.all(nat >= lo - tol) and np.all(nat <= hi + tol))
        sigma_eq = sigma_eq and nat[0] == th[0]
    check(inside, 'theta_to_natural(sample_theta) inside PARAM_BOUNDS on every axis (500 draws)')
    check(sigma_eq, 'Sigma == theta_0 on every draw (linear axis)')


def t11_x0(S, src, ranges):
    """T11: the x0 box (SPEC Block 30): patched for n03, the registry's for n02."""
    print('\n[T11] x0 box (--ranges %s)' % ranges)
    lines = src.splitlines()
    marked = [ln for ln in lines if N03_MARK in ln]
    lo, hi = (float(x) for x in S.PARAM_BOUNDS[X0_INDEX])
    tlo, thi = (float(x) for x in S.PARAM_BOUNDS_THETA[X0_INDEX])
    check(S.PARAM_NAMES[X0_INDEX] == 'x0', 'registry index %d is x0' % X0_INDEX)
    if ranges == 'n03':
        check(src.count(N03_MARK) == 1 and len(marked) == 1
              and ('# %d' % X0_INDEX) in marked[0] and 'x0' in marked[0],
              'HPC_main_sweep.py carries the n03 x0 marker once, on the row "# 17 x0" (got %d)'
              % src.count(N03_MARK))
        box = N03_X0_BOX
    else:
        check(src.count(N03_MARK) == 0, 'HPC_main_sweep.py carries no n03 x0 marker (got %d)'
              % src.count(N03_MARK))
        box = REGISTRY_X0_BOX
    # exact: the module computes the same float64 literals and np.log of them
    check(lo == box[0] and hi == box[1] and X0_INDEX in S.LOG_PARAMS
          and tlo == np.log(box[0]) and thi == np.log(box[1]),
          'PARAM_BOUNDS[%d] == x0 [%g, %g] (log), theta [%.4f, %.4f] (got [%g, %g], theta [%.4f, %.4f])'
          % (X0_INDEX, box[0], box[1], np.log(box[0]), np.log(box[1]), lo, hi, tlo, thi))


if __name__ == '__main__':
    sys.exit(main())
