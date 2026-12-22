#!/usr/bin/env python3
"""
smoke_test_astro_model.py -- checks of SPEC Block 29 (D-039, 2026-12-22): the
astrocytes' default model is the FM calcium set without the exogenous IP3
flux, O_N is drawn from [0.001, 0.1] 1/(uM s), I_bias is in no sweep group;
the model of before (AM, with the flux) stays available as an explicit choice
and still gives the runs of before.

  M1  one default everywhere: the library (ASTRO_SET_DEFAULT,
      ASTRO_EXO_FLUX_DEFAULT), the constants of HPC_single_run.py and the
      options of both parsers say FM, off; the two sets hold the agreed K_P and
      O_delta; O_N: box [0.001, 0.1], nominal 0.003, the same in the library;
      I_bias keeps index 23 and is in no sweep group
  M2  the equations: by default no I_bias, no I_exogenous, and dI/dt without
      that term; with the flux on, the equations, the namespace and the
      per-astrocyte constants are those of PRE_COMMIT (git show; skipped
      without git), O_N's nominal aside
  M3  the driven start (Block 13) under the default model against the live
      equations (Brian2, float64, one astrocyte, constant glutamate): at O_N
      0.01 and 1.7 mM a fixed point, without glutamate the quiescent one, at
      O_N 0.002 a train of pulses above C_Theta whose sampled cycle the live
      run follows, pulses at the nominal O_N too; control: a state computed
      with the flux on is not a fixed point of the default model
  M4  what the flux did and does not do any more: with it, an FM astrocyte
      without glutamate releases again and again; without it, the same cell
      returns to rest from high IP3 and calcium and does not release
  M5  refusals: --I_bias without --astro_exo_flux on; exo_flux as a string; an
      unknown set; and the record keys (Full: both, Neuronal: none)
  M6  (compiled; skipped with --no-sim) HPC_single_run.py: the default run
      records FM, off in the npz and in run_summary.txt and starts every
      astrocyte from the driven state of M3's model; AM with the flux and O_N
      0.3 gives the calcium of every astrocyte and the spikes of PRE_COMMIT,
      bit for bit, and the default run gives another calcium
  M7  (compiled) HPC_main_sweep.py: a tiny default sweep records FM, off in
      job_args.json, the axis declaration, the manifest (version 7), every
      sidecar and npz; 32 free axes without I_bias, held at 0.8; O_N inside its
      box; the worker with AM, the flux on, O_N 0.3 and I_bias 0.55 gives the
      spikes of PRE_COMMIT's worker
  M8  one campaign folder, one astrocyte model: a Full-mode sweep task stops
      before writing when its own job_args.json or a sibling task's
      (<campaign>/sweep_*_task*/) is Full-mode with another calcium set or flux
      setting (no keys = AM with the flux); rebuild_manifest refuses a
      Full-mode task without the keys and leaves its manifest as it is
  In the comparisons of M6 and M7 with PRE_COMMIT no asynchronous quantum is
  released (U_0_ar 0; 1e-12 in the worker, whose coordinate is a logarithm), in
  either code: they compare the astrocyte model, and must hold as well once
  asynchronous release opens the receptors (D-030, SPEC Block 26).

Run (from this folder; any machine with Brian2):
    python3 smoke_test_astro_model.py --no-sim | tail -1     (M1-M5, about 30 s)
    python3 smoke_test_astro_model.py | tail -1              (also M6, M7: a C++ compiler, about 4 min)
Expected: "RESULT: N passed, 0 failed" (with --no-sim also ", 2 skipped").
"""
import glob
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
PRE_COMMIT = '5c13c1d'          # last commit before Block 29
PIPELINE = ('HPC_main_sweep.py', 'HPC_single_run.py', 'ASD_fun_BD_cpp.py', 'synapse_pdist.csv')
Y_REF = 1700.0                  # uM, ASTRO_IC_Y_REF_UM
C_THETA = 0.5                   # uM, registry nominal C_Theta
SPIKES = ('spk_N_t', 'spk_N_i', 'spk_A_t', 'spk_A_i')
RESULTS = {'passed': 0, 'failed': 0, 'skipped': 0}


def check(cond, label):
    RESULTS['passed' if cond else 'failed'] += 1
    print('  %s %s' % ('ok  ' if cond else 'FAIL', label))
    return bool(cond)


def skip(label):
    RESULTS['skipped'] += 1
    print('  SKIP %s' % label)


def raises(exc, f, *a, **k):
    try:
        f(*a, **k)
    except exc as e:
        return str(e) or type(e).__name__
    except BaseException:
        return None
    return None


def old_code(tmp):
    """The pipeline of PRE_COMMIT in tmp/pre, or None without git."""
    d = os.path.join(tmp, 'pre')
    if os.path.isdir(d):
        return d
    os.makedirs(d)
    for f in PIPELINE:
        r = subprocess.run(['git', '-C', HERE, 'show', '%s:hpc/Phenomenological_finalv1/%s' % (PRE_COMMIT, f)],
                           capture_output=True)
        if r.returncode != 0:
            shutil.rmtree(d)
            return None
        open(os.path.join(d, f), 'wb').write(r.stdout)
    return d


# ---------------------------------------------------------------------------
def m1():
    import ASD_fun_BD_cpp as M
    import HPC_single_run as R
    import HPC_main_sweep as S
    from brian2 import umole, second
    print('\n[M1] one default everywhere')
    a1 = R.build_parser().parse_args(['--out_dir', 'x'])
    a2 = S.build_parser().parse_args(['--out_dir', 'x'])
    check(M.ASTRO_SET_DEFAULT == R.ASTRO_SET_DEFAULT == a1.astro_set == a2.astro_set == 'FM'
          and M.ASTRO_EXO_FLUX_DEFAULT is False
          and R.ASTRO_EXO_FLUX_DEFAULT == a1.astro_exo_flux == a2.astro_exo_flux == 'off',
          'library, single run and sweep: FM, exogenous flux off')
    got = {s: (float(M.get_Astroparam(s)['K_P'] / umole), float(M.get_Astroparam(s)['O_delta'] / (umole / second)))
           for s in ('FM', 'AM')}
    check(np.allclose(got['FM'], (0.05, 0.05)) and np.allclose(got['AM'], (0.1, 0.01)),
          'K_P, O_delta: FM %s, AM %s (uM, uM/s)' % (got['FM'], got['AM']))
    check(M.get_Astroparam()['K_P'] == M.get_Astroparam('FM')['K_P'], 'get_Astroparam() is the FM set')
    k = S.PARAM_NAMES.index('O_N')
    lib_on = float(M.get_Astroparam()['O_N'] * umole * second)
    check(tuple(S.PARAM_BOUNDS[k]) == (0.001, 0.1) and k in S.LOG_PARAMS
          and np.isclose(S.NOMINAL_PARAMS[k], 0.003) and np.isclose(lib_on, S.NOMINAL_PARAMS[k])
          and np.isclose(R.NOMINAL_PARAMS[k], S.NOMINAL_PARAMS[k]),
          'O_N: log on [0.001, 0.1] 1/(uM s), nominal %g in the registry and in the library' % S.NOMINAL_PARAMS[k])
    j = S.PARAM_NAMES.index('I_bias')
    check(j == 23 and not any(j in v for g in (S.SWEEP_GROUPS, R.SWEEP_GROUPS) for v in g.values())
          and len(S.resolve_sweep_group('tripartite')) == 32,
          'I_bias keeps index 23, in no sweep group; tripartite has 32 free axes')


def _group(M, **kw):
    import brian2 as b2
    b2.start_scope()
    b2.set_device('runtime')
    b2.prefs.codegen.target = 'numpy'
    return M.Astrocyte_Group(2, 'Full', seed_astro=11, ics='steady', connections=None, **kw)[0]


def m2(tmp):
    import ASD_fun_BD_cpp as M
    print('\n[M2] the equations')
    A = _group(M)
    terms = str(A.equations['I'].expr)
    check('I_bias' not in A.variables and 'I_exogenous' not in A.variables and 'I_coupling_tot' in terms
          and 'exogenous' not in terms, 'default: no I_bias, no I_exogenous; dI/dt = %s' % ' '.join(terms.split()))
    old = old_code(tmp)
    if old is None:
        return skip('M2, the comparison with %s: git show failed' % PRE_COMMIT)
    spec = importlib.util.spec_from_file_location('ASD_fun_pre29', os.path.join(old, 'ASD_fun_BD_cpp.py'))
    P = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(P)
    a = _group(M, oscillations='AM', exo_flux=True)
    ea = {k: str(v) for k, v in a.user_equations.items()}
    va = {k: np.asarray(getattr(a, k)[:]).tolist() for k in ('O_beta', 'O_3K', 'Omega_5P', 'I_bias', 'F', 'I_Theta',
                                                              'omega_I', 'Gamma_A', 'I', 'C', 'h')}
    na = {k: v for k, v in a.namespace.items() if k != 'O_N'}
    b = _group(P)
    eb = {k: str(v) for k, v in b.user_equations.items()}
    vb = {k: np.asarray(getattr(b, k)[:]).tolist() for k in va}
    nb = {k: v for k, v in b.namespace.items() if k != 'O_N'}
    check(ea == eb and len(ea) > 15, 'AM with the flux: the %d equations of %s, word for word' % (len(ea), PRE_COMMIT))
    check(va == vb and set(na) == set(nb) and all(np.all(np.asarray(na[k]) == np.asarray(nb[k])) for k in na),
          'and its constants and initial values (O_N\'s nominal aside)')


def _live(cells, T_s, model):
    """live_run of smoke_test_astro_ic.py (the library's own equations, uncoupled,
    float64, constant glutamate, a release unit per cell) for `model`."""
    import smoke_test_astro_ic as T
    T.MODEL, T.NOMINAL = model, {}
    T.UNITS = {k: u for k, u in T._units().items() if model['exo_flux'] or k != 'I_bias'}
    return T.live_run(cells, T_s)


def m3():
    import ASD_fun_BD_cpp as M
    print('\n[M3] the driven start under the default model, against the live equations (12 s)')
    new = dict(oscillations='FM', exo_flux=False)
    st = {'O_N 0.01, 1.7 mM': ({'O_N': 0.01}, Y_REF), 'no glutamate': ({}, 0.0),
          'O_N 0.002, 1.7 mM': ({'O_N': 0.002}, Y_REF), 'nominal, 1.7 mM': ({}, Y_REF)}
    states = {k: M.astro_driven_state(p, Y) for k, (p, Y) in st.items()}
    for k, s in states.items():
        print('    %-18s %s Gamma_A %.3f I %.3f C %.3f uM (C range %.3f-%.3f)%s'
              % (k, 'pulses' if s['oscillating'] else 'fixed ', s['Gamma_A'], s['I'], s['C'], s['C_min'], s['C_max'],
                 (', period %.2f s' % s['period']) if s['period'] else ''))
    keys = list(st)
    cyc = states[keys[2]]['cycle']
    half = dict(zip(('Gamma_A', 'I', 'C', 'h'), (float(v) for v in cyc[len(cyc) // 2])))
    planted = M.astro_driven_state({'O_N': 0.01}, Y_REF, oscillations='FM', exo_flux=True)
    cells = [dict(params=st[k][0], Y=st[k][1], ics=states[k]) for k in keys[:3]]
    cells += [dict(params={'O_N': 0.002}, Y=Y_REF, ics=half), dict(params={'O_N': 0.01}, Y=Y_REF, ics=planted)]
    out = _live(cells, 12.0, new)
    for j in (0, 1):
        dev = max(float(np.max(np.abs(out[v][j] - out[v][j][0])) / max(abs(out[v][j][0]), 1e-12))
                  for v in ('Gamma_A', 'I', 'C', 'h'))
        check(not states[keys[j]]['oscillating'] and dev < 1e-6,
              '%s: a fixed point that holds for 12 s (largest relative change %.1e)' % (keys[j], dev))
    check(states[keys[0]]['C'] < C_THETA and states[keys[1]]['C'] < 0.05,
          'it lies below C_Theta (plateau, no release); without glutamate the cell rests (%.3f uM)' % states[keys[1]]['C'])
    s = states[keys[2]]
    check(s['oscillating'] and s['period'] is not None and s['C_max'] > C_THETA and s['cycle'].shape == (1000, 4),
          'O_N 0.002: pulses up to %.2f uM, above C_Theta %.1f' % (s['C_max'], C_THETA))
    s0 = states[keys[3]]
    check(s0['oscillating'] and s0['C_max'] > C_THETA, 'the nominal O_N: pulses up to %.2f uM' % s0['C_max'])
    w = out['t'] <= 6.0
    dev = float(np.max(np.abs(out['C'][3][w] - np.interp(out['t'][w] + 0.5 * s['period'], out['t'], out['C'][2]))))
    # 5e-3 uM: 0.5 % of a pulse; the upstroke rises by a few uM/s, so this is about 1 ms of timing
    check(dev < 5e-3 and len(out['rel'][2]) >= 1 and len(out['rel'][3]) >= 1,
          'the live run follows the sampled cycle: phase 0.5 = phase 0 half a period later (largest difference '
          '%.1e uM over 6 s), releases %d and %d in 12 s' % (dev, len(out['rel'][2]), len(out['rel'][3])))
    drift = float(np.max(np.abs(out['C'][4] - out['C'][4][0])))
    check(drift > 1e-3, 'control: the state computed with the flux on drifts by %.1e uM (> 1e-3)' % drift)


def m4():
    print('\n[M4] an FM astrocyte without glutamate, 60 s')
    rest = dict(Gamma_A=0.0, I=0.0014, C=0.0265, h=0.8466)
    high = dict(Gamma_A=0.0, I=1.0, C=0.4, h=0.5)
    on = _live([dict(params={}, Y=0.0, ics=rest)], 60.0, dict(oscillations='FM', exo_flux=True))
    off = _live([dict(params={}, Y=0.0, ics=rest), dict(params={}, Y=0.0, ics=high)], 60.0,
                dict(oscillations='FM', exo_flux=False))
    late = on['rel'][0][on['rel'][0] > 20.0]
    check(len(late) >= 2, 'with the flux: %d releases, %d of them after 20 s' % (len(on['rel'][0]), len(late)))
    check(len(off['rel'][0]) == 0 and not np.any(off['rel'][1] > 20.0)
          and abs(off['C'][1][-1] - off['C'][0][-1]) < 1e-3,
          'without it: none from rest; from I 1 uM, C 0.4 uM none after 20 s, and C is back at rest (%.4f uM) at 60 s'
          % off['C'][1][-1])


def m5():
    import ASD_fun_BD_cpp as M
    import HPC_single_run as R
    print('\n[M5] refusals and record keys')
    p = R.build_parser()
    msg = raises(SystemExit, R.resolve_params, p.parse_args(['--out_dir', 'x', '--I_bias', '0.5']))
    check(msg is not None and '--astro_exo_flux on' in msg, '--I_bias without the flux: refused')
    v = R.resolve_params(p.parse_args(['--out_dir', 'x', '--I_bias', '0.5', '--astro_exo_flux', 'on']))
    check(v[23] == 0.5, '--I_bias with --astro_exo_flux on: taken')
    check(raises(TypeError, M.astro_driven_state, {}, 0.0, exo_flux='off') is not None
          and raises(TypeError, M.Astrocyte_Group, 2, 'Full', ics=None, exo_flux='off') is not None
          and raises(ValueError, R.astro_model_kwargs, 'FM', False) is not None,
          "exo_flux='off' (a true value in Python) is refused by the library; the drivers' helper refuses a bool")
    check(raises(ValueError, M.get_Astroparam, 'XM') is not None, 'an unknown calcium set: refused')
    check(R.astro_model_record_keys('Full', 'FM', 'off') == {'astro_set': 'FM', 'astro_exo_flux': 'off'}
          and R.astro_model_record_keys('Neuronal', 'FM', 'off') == {},
          'record keys: both in Full mode, none under Neuronal')


def m8():
    import HPC_main_sweep as S
    print('\n[M8] one campaign folder, one astrocyte model; the manifest of a former task is not restamped')
    old = dict(mode='Full', _sweep_group='tripartite')                      # a task of before Block 29: no keys
    new = dict(mode='Full', astro_set='FM', astro_exo_flux='off')
    with tempfile.TemporaryDirectory() as tmp:
        def task(camp, name, ja):
            d = os.path.join(tmp, camp, name); os.makedirs(d)
            if ja is not None:
                json.dump(ja, open(os.path.join(d, 'job_args.json'), 'w'))
            return d
        me = task('c_mixed', 'sweep_cpu_task0001', None); task('c_mixed', 'sweep_cpu_task0000', old)
        msg = raises(SystemExit, S.refuse_mixed_astro_models, me, 'Full', 'FM', 'off')
        check(msg is not None and 'sweep_cpu_task0000' in msg and 'AM' in msg and 'CAMPAIGN_TAG' in msg,
              'a default task beside a task of before Block 29: refused, naming the task and its model')
        check(S.refuse_mixed_astro_models(me, 'Full', 'AM', 'on') == 1, 'the former model beside it: accepted')
        check(S.refuse_mixed_astro_models(me, 'Neuronal', 'FM', 'off') == 0, 'a Neuronal task: not checked')
        own = task('c_resume', 'sweep_cpu_task0000', old)
        check(raises(SystemExit, S.refuse_mixed_astro_models, own, 'Full', 'FM', 'off') is not None,
              'a former task resumed with the default model: refused on its own job_args.json')
        a = task('c_new', 'sweep_cfd_task0000', new); b = task('c_new', 'sweep_cpu_task0007', None)
        task('c_new', 'sweep_cpu_task0003', dict(mode='Neuronal')); task('c_new', 'sweep_cpu_task0004', new)
        check(S.refuse_mixed_astro_models(b, 'Full', 'FM', 'off') == 3
              and raises(SystemExit, S.refuse_mixed_astro_models, b, 'Full', 'FM', 'on') is not None,
              'a campaign of one model (and a Neuronal task in it): accepted, 3 files read; another flux setting: refused')
        other = task('c_mixed', 'run_x', None)
        check(S.refuse_mixed_astro_models(other, 'Full', 'FM', 'off') == 0, 'an out_dir without the launchers\' naming: not checked')
        own_manifest = os.path.join(own, 'manifest.json'); open(own_manifest, 'w').write('KEEP')
        msg = raises(SystemExit, S.rebuild_manifest, own)
        check(msg is not None and 'before 2026-12-22' in msg and open(own_manifest).read() == 'KEEP',
              'rebuild_manifest on a Full-mode task without the keys: refused, its manifest untouched')
        m = S.rebuild_manifest(a)
        check(m['manifest_version'] == 7 and os.path.exists(os.path.join(a, 'manifest.json')),
              'rebuild_manifest on a task with the keys: written, version 7')
        n = task('c_neur', 'sweep_cpu_task0000', dict(mode='Neuronal'))
        check(S.rebuild_manifest(n)['manifest_version'] == 7, 'rebuild_manifest on a Neuronal task without the keys: written')


# ---------------------------------------------------------------------------
# compiled runs: one process per build (Brian2's device is global)
# ---------------------------------------------------------------------------
GEOM = ['--simtime', '2', '--density', '1200', '--density_astro', '1200', '--c_max', '150', '--conn_rule', 'flat',
        '--topology_mode', 'wallach']
SINGLE = r'''
import json, sys
import numpy as np
sys.path.insert(0, %(code)r)
import HPC_single_run as R
if %(o_n)r is not None:
    R.NOMINAL_PARAMS[R.PARAM_NAMES.index('O_N')] = %(o_n)r
for f in ('plot_spatial_layout', 'plot_3d_layered_topology', 'plot_neuronal_raster', 'plot_astrocyte_raster'):
    setattr(R, f, lambda *a, **k: None)
keep = {}
run = R.build_and_run
def traced(topo, args, params, **k):
    res = run(topo, args, params, record=dict(all_dt_ms=5.0), **k)
    keep.update(topo=topo, args=args, params=params, res=res)
    np.save(args.out_dir + '/C.npy', res['record']['C'])
    return res
R.build_and_run = traced
sys.argv = ['HPC_single_run.py'] + %(argv)r
R.main()
if %(ics)r:
    import ASD_fun_BD_cpp as M
    a, r = keep['args'], keep['res']['record']
    linked = np.zeros(a.Na, bool)
    linked[np.unique(np.asarray(keep['topo']['StoA_j'], dtype=np.int64))] = True
    par = {n: float(keep['params'][R.PARAM_NAMES.index(n)]) for n in M.ASTRO_IC_PARAMS}
    exp, _ = M.astro_driven_ics(par, linked, M.astro_ic_phases(a.Na, R.derive_network_seeds(a.seed_device, 0)['seed_ic_astro']))
    print('M6 ' + json.dumps(dict(err=float(np.max(np.abs(r['C'][:, 0] - exp['C']) / exp['C'])), linked=int(linked.sum()), Na=int(a.Na))))
'''
WORKER = r'''
import json, os, sys
import numpy as np
sys.path.insert(0, %(code)r)
import HPC_single_run as R
import HPC_main_sweep as S
if __name__ == '__main__':
    a = R.build_parser().parse_args(['--out_dir', 'x', '--lib_dir', %(code)r])
    topo = R.build_topology(Nn=27, Na=27, c_max=150.0, conn_prob=0.2, syn_prob_csv=R._resolve_syn_pdist_csv(a), displ_bias=20.0,
                            gj_dist=200.0, stoa_cutoff=70.0, stoa_sigma=200.0, seed_neuron=101, seed_synapse=102, seed_astro=103,
                            mode='Full', topology_mode='wallach', gj_max_dist=150.0, stoa_gate_p=0.8, seed_stoa_gate=5)
    p = np.array(S.NOMINAL_PARAMS, dtype=np.float64)
    p[36], p[23], p[5] = 0.3, 0.55, 1e-12      # O_N, I_bias, U_0_ar (no asynchronous quantum)
    cli = dict(lib_dir=%(code)r, out_dir=%(out)r, simtime=2.0, mode='Full', Nn=27, Na=27, seed_device=50, seed_neuron=39,
               seed_synapse=35, seed_astro=60, **%(model)r)
    S._worker_entry(dict(worker_id=0, topo=topo, topo_idx=0, topo_dir=%(out)r, conn_prob=0.2, conn_rule='flat', conn_periodic=False,
                         p0_conn=float('nan'), d0_conn=float('nan'), beta_conn=float('nan'), stoa_gate_p=0.8, params_list=[p],
                         theta_list=[S.natural_to_theta(p)], iter_indices=[0], seed_runs=[7], topo_seed_base=12345, cli=cli,
                         scratch_root=os.path.join(%(out)r, 'scratch')))
'''


def child(code, cwd):
    r = subprocess.run([sys.executable, '-c', code] if '\n' in code else code.split('\0'), cwd=cwd, capture_output=True, text=True)
    return r.returncode, r.stdout, r.stderr


def m6_m7(tmp):
    old = old_code(tmp)
    dirs = {k: os.path.join(tmp, k) for k in ('one', 'one_am', 'one_old', 'sweep', 'wk_am', 'wk_old')}
    for d in dirs.values():
        os.makedirs(d)
    argv = lambda k, code, extra=(): ['--out_dir', dirs[k], '--lib_dir', code, '--mode', 'Full', '--conn_prob', '0.2',
                                      '--seed_run', '7', '--dpi', '50'] + GEOM + list(extra)
    no_ar = ['--U_0_ar', '0']
    am = ['--astro_set', 'AM', '--astro_exo_flux', 'on'] + no_ar
    jobs = {'one': SINGLE % dict(code=HERE, o_n=None, ics=True, argv=argv('one', HERE)),
            'sweep': '\0'.join([sys.executable, os.path.join(HERE, 'HPC_main_sweep.py'), '--out_dir', dirs['sweep'], '--lib_dir', HERE,
                                '--mode', 'Full', '--sweep_group', 'tripartite', '--n_workers', '1', '--n_topologies', '1',
                                '--n_params_per_worker', '2', '--conn_prob_lo', '0.1', '--conn_prob_hi', '0.3', '--seed_master', '11',
                                '--dpi', '50', '--scratch_root', os.path.join(dirs['sweep'], 'scratch')] + GEOM)}
    if old:
        jobs.update(one_am=SINGLE % dict(code=HERE, o_n=0.3, ics=False, argv=argv('one_am', HERE, am)),
                    one_old=SINGLE % dict(code=old, o_n=0.3, ics=False, argv=argv('one_old', old, no_ar)),
                    wk_am=WORKER % dict(code=HERE, out=dirs['wk_am'], model=dict(astro_set='AM', astro_exo_flux='on')),
                    wk_old=WORKER % dict(code=old, out=dirs['wk_old'], model={}))
    with ThreadPoolExecutor(max_workers=2) as pool:
        got = dict(zip(jobs, pool.map(lambda c: child(c, tmp), jobs.values())))

    def ran(k):
        ok = got[k][0] == 0
        if not ok:
            print(got[k][1][-2000:], got[k][2][-3000:])
        return ok

    print('\n[M6] HPC_single_run.py, compiled (27 + 27 cells, 2 s)')
    if check(ran('one'), 'the default run: exit 0'):
        z = np.load(os.path.join(dirs['one'], 'iter_0000000.npz'))
        txt = open(os.path.join(dirs['one'], 'run_summary.txt'), encoding='utf-8').read()
        check(str(z['astro_set']) == 'FM' and str(z['astro_exo_flux']) == 'off'
              and 'calcium set FM, exogenous IP3 flux off' in txt
              and 'not read: the exogenous IP3 flux is off' in [ln for ln in txt.splitlines() if 'I_bias' in ln][0],
              'npz and run_summary.txt name the model, and mark I_bias as not read')
        d = json.loads([ln for ln in got['one'][1].splitlines() if ln.startswith('M6 ')][0][3:])
        check(d['err'] < 1e-6 and 0 < d['linked'] < d['Na'] + 1,
              'C at t = 0 of every astrocyte = the driven state of the default model (largest relative error %.1e; '
              '%d of %d linked)' % (d['err'], d['linked'], d['Na']))
    if old is None:
        skip('M6, M7: the comparisons with %s (git show failed)' % PRE_COMMIT)
    elif check(ran('one_am') and ran('one_old'), 'AM with the flux, and %s: exit 0' % PRE_COMMIT):
        a, b = (np.load(os.path.join(dirs[k], 'iter_0000000.npz')) for k in ('one_am', 'one_old'))
        ca, cb = (np.load(os.path.join(dirs[k], 'C.npy')) for k in ('one_am', 'one_old'))
        check(all(np.array_equal(a[k], b[k]) for k in SPIKES) and a['spk_N_t'].size > 0 and np.array_equal(ca, cb)
              and ca.shape[0] == 27 and (str(a['astro_set']), str(a['astro_exo_flux'])) == ('AM', 'on'),
              'AM with the flux, O_N 0.3 = %s: the calcium of the %d astrocytes and the %d neuron spikes, bit for bit'
              % (PRE_COMMIT, ca.shape[0], a['spk_N_t'].size))
        if got['one'][0] == 0:
            cd = np.load(os.path.join(dirs['one'], 'C.npy'))
            check(float(np.max(np.abs(cd - ca))) > 0.05, 'the default run gives another calcium (largest difference %.2f uM)'
                  % np.max(np.abs(cd - ca)))

    print('\n[M7] HPC_main_sweep.py, compiled')
    if check(ran('sweep') and 'topo_00000 done: 2 ok' in got['sweep'][1], 'a default sweep, 2 draws: exit 0, 2 ok'):
        out = dirs['sweep']
        ja = json.load(open(os.path.join(out, 'job_args.json')))
        mf = json.load(open(os.path.join(out, 'manifest.json')))
        side = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(out, 'topo_00000', 'iter_*.json')))]
        npz = [np.load(f) for f in sorted(glob.glob(os.path.join(out, 'topo_00000', 'iter_*.npz')))]
        name = lambda d: (str(d['astro_set']), str(d['astro_exo_flux']))
        check(name(ja) == name(ja['_axis_declaration']) == name(mf['axis_declaration']) == ('FM', 'off')
              and mf['manifest_version'] == 7 and len(side) == len(npz) == 2
              and all(name(d) == ('FM', 'off') for d in side + npz),
              'job_args.json, the axis declaration, manifest.json (version 7), sidecars and npz: FM, off')
        k = ja['_active_param_names']
        on = [s['params'][36] for s in side]
        check(len(k) == 32 and 'I_bias' not in k and all(s['params'][23] == 0.8 for s in side)
              and all(0.001 <= v <= 0.1 for v in on) and 'I_bias' in ja['_axis_declaration']['inert_axes'],
              '32 free axes, I_bias held at 0.8 and declared not read; O_N drawn at %s' % ', '.join('%.4f' % v for v in on))
    if old is not None and check(ran('wk_am') and ran('wk_old'), 'the worker, AM with the flux, and that of %s: exit 0' % PRE_COMMIT):
        fs = [os.path.join(dirs[k], 'iter_00000.npz') for k in ('wk_am', 'wk_old')]
        if check(all(os.path.exists(f) for f in fs), 'both wrote their run'):
            a, b = map(np.load, fs)
            check(all(np.array_equal(a[k], b[k]) for k in SPIKES) and a['spk_N_t'].size > 0 and a['params'][23] == 0.55,
                  'the worker, AM with the flux, O_N 0.3, I_bias 0.55 = %s, spike for spike (%d neuron spikes, %d astrocyte '
                  'events)' % (PRE_COMMIT, a['spk_N_t'].size, a['spk_A_t'].size))


def main():
    if importlib.util.find_spec('brian2') is None:
        print('brian2 not importable: nothing checked')
        return 1
    from brian2 import BrianLogger
    for name in ('resolution_conflict', 'unused_brian_object'):
        BrianLogger.suppress_name(name)
    tmp = tempfile.mkdtemp(prefix='astro_model_')
    try:
        m1()
        m2(tmp)
        m3()
        m4()
        m5()
        m8()
        if '--no-sim' in sys.argv:
            skip('M6 (--no-sim)')
            skip('M7 (--no-sim)')
        elif shutil.which('g++') is None and shutil.which('c++') is None:
            skip('M6: no C++ compiler')
            skip('M7: no C++ compiler')
        else:
            m6_m7(tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print('\nRESULT: %d passed, %d failed%s' % (RESULTS['passed'], RESULTS['failed'],
          (', %d skipped' % RESULTS['skipped']) if RESULTS['skipped'] else ''))
    return 0 if RESULTS['failed'] == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
