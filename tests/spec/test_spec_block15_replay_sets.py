"""Spec-derived tests of SPEC Block 15 (replay_sets).

Oracles: Block 15 "Method" (group 'all' = 35 of 38 axes; freeze by repr;
conn_prob_lo = hi; n_topologies 1, n_workers n_s, n_params_per_worker 1;
seed_master = seed_base + k), amendment 2 tolerances (a) 1e-9 max(1,|n|),
(b) 1e-5 max(1,|e|), (c) 1e-2 |p|, "Notation" (distinct vectors by exact
(p38, c), order of first appearance), "Outputs" (INDEX_COLUMNS order),
amendment 1 (cells by status), "Status of a run slot", activity classes
(D-004, the same thresholds as Block 14).
The library's registry (names, nominal values, log axes) is read from the
pipeline copy, which is not the code under test here.
"""
import json
import os
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(__file__))
from _spec_helpers import LCDUP, ROOT, RC, build_lcdup, import_registry, run  # noqa: E402

INDEX_COLUMNS = ['set_id', 'well', 'condition', 'kind', 'batch', 'reliability',
                 'source_subregion', 'source_window_idx', 'vector_idx', 'n_sets_sharing',
                 'sweep_dir', 'topo_idx', 'iter_idx', 'status', 'seed_run', 'conn_prob',
                 'n_neuronal_spikes', 'mean_FR_Hz', 'frac_active', 'activity_class', 'npz_relpath']


@pytest.fixture(scope='module')
def env():
    d = tempfile.mkdtemp(prefix='spec15_')
    lc = build_lcdup(d, patches=('freeze', 'box'))
    reg = import_registry(lc)
    sys.path.insert(0, lc)
    import importlib
    RS = importlib.import_module('replay_sets')
    lib = RS.load_library(lc)
    yield dict(d=d, lc=lc, reg=reg, RS=RS, lib=lib)
    sys.path.remove(lc)
    shutil.rmtree(d, ignore_errors=True)


def make_sets(reg, path, n_wells=30, shared_wells=(1, 5, 9, 13), seed=0, named=True, theta=True,
              round6=False):
    rng = np.random.default_rng(seed)
    names, bounds, logs, nom = reg['names'], np.array(reg['bounds']), set(reg['log']), reg['nominal']
    outside = set(range(38)) - set(reg['all'])
    rows = []
    for w in range(n_wells):
        base = None
        for kind in ('J', 'S'):
            if kind == 'S' and w in shared_wells:
                p, c = base
            else:
                p = np.empty(37)
                for j in range(37):
                    lo, hi = bounds[j]
                    if j in outside or lo == hi:
                        p[j] = nom[j]
                    elif j in logs:
                        p[j] = float(np.exp(rng.uniform(np.log(lo), np.log(hi))))
                    else:
                        p[j] = float(rng.uniform(lo, hi))
                c = float(rng.uniform(0.01, 0.4))
                base = (p, c)
            r = {'set_id': 'w%d_%s' % (w, kind), 'well': w, 'condition': 'C%d' % (w % 3),
                 'batch': 'b%d' % (w % 2), 'reliability': 'good', 'source_subregion': w % 4,
                 'source_window_idx': w % 5, 'conn_prob_1': c}
            for j in range(37):
                r['params37_%d' % j] = p[j]
            if theta:
                for j in range(37):
                    e = np.log(p[j]) if j in logs else p[j]
                    r['theta37_%d' % j] = float('%.6g' % e) if round6 else e
            if named:
                r['Sigma_mV'] = float('%.6g' % p[0]) if round6 else p[0]
                r['g_ampa_nS'] = float('%.6g' % p[14]) if round6 else p[14]
            rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(path, index=False, float_format='%.17g')
    return df


# ----------------------------------------------------------------- library

def test_library_group(env):
    lib, reg = env['lib'], env['reg']
    assert lib.n_dims == 38 and lib.param_names[-1] == 'g_sic'
    assert len(lib.group_idx) == 35
    out = sorted(set(range(38)) - set(lib.group_idx))
    assert [lib.param_names[j] for j in out] == ['DeltaT', 'VT', 'gL']


def test_library_refusals(env):
    RS = env['RS']
    with pytest.raises(ValueError):
        RS.load_library(ROOT)          # the root copy: no _apply_freeze
    d = os.path.join(env['d'], 'lib37')
    lc = build_lcdup(d, patches=('freeze',))
    p = os.path.join(lc, 'HPC_main_sweep.py')
    txt = open(p).read()
    # a 37-D registry: drop the g_sic row and its name (a stand-in for the old copy)
    i0 = txt.index('    (4.0,    400.0),    # 37 g_sic')
    i1 = txt.index('], dtype=np.float64)', i0)
    txt = txt[:i0] + txt[i1:]
    txt = txt.replace('assert PARAM_BOUNDS.shape == (38, 2)', 'pass')
    open(p, 'w').write(txt)
    with pytest.raises(Exception):
        RS.load_library(lc)
    RS.load_library(env['lc'])         # leave the right module cached


# ------------------------------------------------------------- freeze spec

def test_freeze_spec_round_trip(env):
    RS, lib = env['RS'], env['lib']
    rng = np.random.default_rng(11)
    vals = np.concatenate([rng.standard_normal(500) * 10 ** rng.uniform(-300, 300, 500),
                           rng.uniform(-1, 1, 500)])
    for v in vals:
        assert float(repr(float(v))) == v
    p = rng.uniform(0.1, 2.0, 38)
    spec = RS.freeze_spec(p, lib)
    items = spec.split(',')
    assert len(items) == 35
    got = {}
    for it in items:
        n, v = it.split('=')
        got[lib.param_names.index(n)] = float(v)
    assert sorted(got) == sorted(lib.group_idx)
    for j, v in got.items():
        assert v == p[j]                                   # exact


def test_sweep_argv(env):
    RS, lib = env['RS'], env['lib']
    cfg = RS.ReplayConfig()
    a = RS.sweep_argv(cfg, env['lc'], '/o', '/s', 0.123456789, 'Sigma=3.0', 17, 2)

    def val(opt):
        return a[a.index(opt) + 1]
    assert val('--conn_prob_lo') == val('--conn_prob_hi') == repr(0.123456789)
    assert val('--n_topologies') == '1' and val('--n_workers') == '2'
    assert val('--n_params_per_worker') == '1' and val('--seed_master') == '17'
    assert val('--sweep_group') == 'all' and val('--freeze') == 'Sigma=3.0'
    assert val('--mode') == 'Neuronal' and val('--conn_rule') == 'flat'
    assert float(val('--simtime')) == 180.0 and float(val('--c_max')) == 350.0
    assert float(val('--density')) == 1300.0
    assert '--conn_periodic' not in a
    # every option is declared by the patched sweep's parser and parses
    import HPC_main_sweep as S
    ns = S.build_parser().parse_args(a)
    assert ns.seed_master == 17 and ns.conn_prob_lo == 0.123456789


def test_sweep_argv_matches_submit_args(env):
    """'the option set equals the one in submit_LCDUP.sh's ARGS'."""
    import re
    RS = env['RS']
    txt = open(os.path.join(LCDUP, 'submit_LCDUP.sh')).read()
    i = txt.index('ARGS=(')
    block = txt[i:txt.index('\n)', i)]
    extra = re.findall(r'ARGS\+=\(\s*(--[A-Za-z_]+)', txt)
    opts = set(re.findall(r'(--[A-Za-z_]+)', block)) | set(extra)
    a = RS.sweep_argv(RS.ReplayConfig(conn_periodic=True), '/l', '/o', '/s', 0.1, 'x', 1, 2)
    mine = {x for x in a if x.startswith('--') and x[2:3].isalpha()}
    assert mine - opts == set(), mine - opts
    assert opts - mine - {'--freeze'} <= set(), opts - mine


# -------------------------------------------------------------------- plan

def test_plan_invariants(env, tmp_path):
    RS, reg = env['RS'], env['reg']
    df = make_sets(reg, tmp_path / 's.csv')
    plan = RS.build_plan(str(tmp_path / 's.csv'), env['lc'], str(tmp_path / 'c'), 't', 1000)
    vecs = plan['vectors']
    assert len(df) == 60 and len(vecs) == 56
    seen = [s for v in vecs for s in v['set_ids']]
    assert sorted(seen) == sorted(df.set_id) and len(seen) == len(set(seen))
    for k, v in enumerate(vecs):
        assert v['vector_idx'] == k and v['seed_master'] == 1000 + k
        assert v['sweep_dir'] == 'sweep_replay_task%04d' % k
        assert len(v['params']) == 38 and v['params'][37] == reg['nominal'][37]
    # order of first appearance and exact values
    first = df.drop_duplicates('set_id')
    exp_order = []
    keys = []
    for _, r in first.iterrows():
        key = tuple(r['params37_%d' % j] for j in range(37)) + (r['conn_prob_1'],)
        if key not in keys:
            keys.append(key)
            exp_order.append(r['set_id'])
    assert [v['set_ids'][0] for v in vecs] == exp_order
    for v, key in zip(vecs, keys):
        assert tuple(v['params'][:37]) == key[:37] and v['conn_prob'] == key[37]
    shared = [v['set_ids'] for v in vecs if len(v['set_ids']) > 1]
    assert sorted(shared) == [['w13_J', 'w13_S'], ['w1_J', 'w1_S'], ['w5_J', 'w5_S'], ['w9_J', 'w9_S']]
    path = RS.write_plan(plan, str(tmp_path / 'c'))
    back = RS.read_plan(path)
    for a, b in zip(plan['vectors'], back['vectors']):
        assert a['params'] == b['params'] and a['conn_prob'] == b['conn_prob']   # bit for bit


def test_tolerances(env, tmp_path):
    RS, reg = env['RS'], env['reg']
    df = make_sets(reg, tmp_path / 's.csv', round6=True)
    RS.build_plan(str(tmp_path / 's.csv'), env['lc'], str(tmp_path / 'c'), 't', 0)   # 6 digits accepted
    names = reg['names']
    jd = names.index('DeltaT')
    n = reg['nominal'][jd]

    def plan_with(mut):
        d = make_sets(reg, tmp_path / 'm.csv')
        mut(d)
        d.to_csv(tmp_path / 'm.csv', index=False, float_format='%.17g')
        return RS.build_plan(str(tmp_path / 'm.csv'), env['lc'], str(tmp_path / 'c2'), 't', 0)

    # (a) DeltaT: 1 part in 1e12 accepted and stored as the nominal; 1e-6 refused
    p = plan_with(lambda d: d.__setitem__('params37_%d' % jd, n * (1 + 1e-12)))
    assert all(v['params'][jd] == n for v in p['vectors'])
    with pytest.raises(ValueError):
        plan_with(lambda d: d.__setitem__('params37_%d' % jd, n * (1 + 1e-6)))
    # (b) theta of a log axis holding the natural value -> refused
    jl = [j for j in reg['log'] if j < 37 and j in reg['all']][0]
    with pytest.raises(ValueError):
        plan_with(lambda d: d.__setitem__('theta37_%d' % jl, d['params37_%d' % jl]))
    # (b) boundary: 0.5 of the bound accepted, 2x refused (linear axis Sigma, |e| >= 2)
    plan_with(lambda d: d.__setitem__('theta37_0', d['params37_0'] * (1 + 0.5e-5)))
    with pytest.raises(ValueError):
        plan_with(lambda d: d.__setitem__('theta37_0', d['params37_0'] * (1 + 2e-5)))
    # (c) named column x 1000 refused; within 1 % accepted, beyond refused
    with pytest.raises(ValueError):
        plan_with(lambda d: d.__setitem__('g_ampa_nS', d['g_ampa_nS'] * 1000))
    plan_with(lambda d: d.__setitem__('Sigma_mV', d['Sigma_mV'] * 1.009))
    with pytest.raises(ValueError):
        plan_with(lambda d: d.__setitem__('Sigma_mV', d['Sigma_mV'] * 1.011))
    # swapped theta columns -> refused
    with pytest.raises(ValueError):
        plan_with(lambda d: d.rename(columns={'theta37_0': 'theta37_1', 'theta37_1': 'theta37_0'},
                                     inplace=True))


@pytest.mark.parametrize('case', ['dup', 'wellmismatch', 'conn0', 'conn_gt1', 'nan', 'conn_nan'])
def test_sets_refusals(env, tmp_path, case):
    RS, reg = env['RS'], env['reg']
    d = make_sets(reg, tmp_path / 's.csv')
    if case == 'dup':
        d.loc[1, 'set_id'] = d.loc[0, 'set_id']
    elif case == 'wellmismatch':
        d.loc[0, 'well'] = 99
    elif case == 'conn0':
        d.loc[0, 'conn_prob_1'] = 0.0
    elif case == 'conn_gt1':
        d.loc[0, 'conn_prob_1'] = 1.0000001
    elif case == 'nan':
        d.loc[0, 'params37_3'] = np.nan
    else:
        d.loc[0, 'conn_prob_1'] = np.nan
    d.to_csv(tmp_path / 's.csv', index=False, float_format='%.17g')
    with pytest.raises(ValueError):
        RS.build_plan(str(tmp_path / 's.csv'), env['lc'], str(tmp_path / 'c'), 't', 0)
    r = run([sys.executable, os.path.join(env['lc'], 'replay_sets.py'), 'plan', '--sets',
             str(tmp_path / 's.csv'), '--lib_dir', env['lc'], '--out', str(tmp_path / 'c'),
             '--tag', 't', '--seed_base', '0'], cwd=env['lc'])
    assert r.returncode == 1 and not (tmp_path / 'c' / 'replay_plan.json').exists()


# ------------------------------------------------------------------ verify

def _fab(env, tmp_path, n_seeds=2):
    RS, reg = env['RS'], env['reg']
    make_sets(reg, tmp_path / 's.csv', n_wells=4, shared_wells=(1,))
    c = tmp_path / 'camp'
    plan = RS.build_plan(str(tmp_path / 's.csv'), env['lc'], str(c), 't', 500, n_seeds=n_seeds)
    path = RS.write_plan(plan, str(c))
    return RS, RS.read_plan(path), path


def _side(plan, k, s, **kw):
    v = plan['vectors'][k]
    topo = os.path.join(plan['out_dir'], v['sweep_dir'], 'topo_00000')
    os.makedirs(topo, exist_ok=True)
    j = dict(params=v['params'], conn_prob=v['conn_prob'], seed_run=1000 * k + s + 1,
             n_neuronal_spikes=100, mean_FR_Hz=5.0, frac_active=0.5)
    j.update(kw)
    json.dump(j, open(os.path.join(topo, 'iter_%05d.json' % s), 'w'))
    return topo


def test_verify_statuses_and_cells(env, tmp_path):
    RS, plan, path = _fab(env, tmp_path)
    nv = len(plan['vectors'])
    assert nv == 7
    # v0: ok/ok; v1: last-bit change in one param (mismatch) + ok; v2: failed + missing;
    # v3: equal seed_run -> both mismatch; v4: conn_prob differs; v5, v6: ok with class boundaries
    _side(plan, 0, 0); _side(plan, 0, 1)
    p = list(plan['vectors'][1]['params']); p[0] = float(np.nextafter(p[0], np.inf))
    _side(plan, 1, 0, params=p); _side(plan, 1, 1)
    topo = os.path.join(plan['out_dir'], plan['vectors'][2]['sweep_dir'], 'topo_00000')
    os.makedirs(topo)
    open(os.path.join(topo, '_failures.jsonl'), 'w').write(
        json.dumps({'topo_idx': 0, 'iter_idx': 0, 'seed_run': 4242, 'error_type': 'X'}) + '\n')
    _side(plan, 3, 0, seed_run=7); _side(plan, 3, 1, seed_run=7)
    _side(plan, 4, 0, conn_prob=plan['vectors'][4]['conn_prob'] + 1e-12); _side(plan, 4, 1)
    _side(plan, 5, 0, frac_active=0.1, mean_FR_Hz=20.0)       # active (boundaries)
    _side(plan, 5, 1, frac_active=0.0999, mean_FR_Hz=500.0)   # silent
    _side(plan, 6, 0, frac_active=0.5, mean_FR_Hz=300.0)      # saturated
    _side(plan, 6, 1, frac_active=0.5, mean_FR_Hz=20.0001)    # high
    r = run([sys.executable, os.path.join(env['lc'], 'replay_sets.py'), 'verify', '--plan', path],
            cwd=env['lc'])
    assert r.returncode == 1
    assert r.stdout.strip().splitlines()[-1].startswith('[replay] verify:')
    df = pd.read_csv(os.path.join(plan['out_dir'], 'replay_index.csv'), dtype=str, keep_default_na=False)
    assert list(df.columns) == INDEX_COLUMNS
    assert len(df) == 2 * len(plan['sets'])
    st = {(int(a), int(b)): s for a, b, s in zip(df.vector_idx, df.iter_idx, df.status)}
    assert st[(0, 0)] == st[(0, 1)] == 'ok'
    assert st[(1, 0)] == 'mismatch' and st[(1, 1)] == 'ok'
    assert st[(2, 0)] == 'failed' and st[(2, 1)] == 'missing'
    assert st[(3, 0)] == st[(3, 1)] == 'mismatch'
    assert st[(4, 0)] == 'mismatch' and st[(4, 1)] == 'ok'
    cls = {(int(a), int(b)): s for a, b, s in zip(df.vector_idx, df.iter_idx, df.activity_class)}
    assert [cls[(5, 0)], cls[(5, 1)], cls[(6, 0)], cls[(6, 1)]] == ['active', 'silent', 'saturated', 'high']
    # amendment 1: cells by status
    always = INDEX_COLUMNS[:INDEX_COLUMNS.index('iter_idx') + 1] + ['status', 'conn_prob']
    for _, row in df.iterrows():
        for col in always:
            if col in ('batch', 'reliability', 'condition'):
                continue
            assert row[col] != '', (row['status'], col)
        s = row['status']
        if s == 'ok':
            assert all(row[c] != '' for c in INDEX_COLUMNS), dict(row)
        elif s == 'mismatch':
            assert row['seed_run'] != '' and row['mean_FR_Hz'] != '' and row['frac_active'] != ''
            assert row['n_neuronal_spikes'] != ''
            assert row['activity_class'] == '' and row['npz_relpath'] == ''
        elif s == 'failed':
            assert row['seed_run'] == '4242'
            for c in ('n_neuronal_spikes', 'mean_FR_Hz', 'frac_active', 'activity_class', 'npz_relpath'):
                assert row[c] == '', c
        else:
            for c in ('seed_run', 'n_neuronal_spikes', 'mean_FR_Hz', 'frac_active',
                      'activity_class', 'npz_relpath'):
                assert row[c] == '', c
    # the conn_prob cell is the planned value, exactly
    for _, row in df.iterrows():
        assert float(row['conn_prob']) == plan['vectors'][int(row['vector_idx'])]['conn_prob']
    # Block 16 reads it (boundary 15 -> 16)
    sys.path.insert(0, RC)
    import loading as LD
    idx = LD.read_replay_index(plan['out_dir'])
    assert len(idx) == len(df)


def test_verify_exit0_when_all_ok(env, tmp_path):
    RS, plan, path = _fab(env, tmp_path)
    for k in range(len(plan['vectors'])):
        _side(plan, k, 0); _side(plan, k, 1)
    r = run([sys.executable, os.path.join(env['lc'], 'replay_sets.py'), 'verify', '--plan', path],
            cwd=env['lc'])
    assert r.returncode == 0, r.stdout[-500:]


_ABSENT = object()


def _side_raw(plan, k, s, drop=(), **kw):
    """A sidecar as _side writes it, with some keys removed (drop)."""
    v = plan['vectors'][k]
    topo = os.path.join(plan['out_dir'], v['sweep_dir'], 'topo_00000')
    os.makedirs(topo, exist_ok=True)
    j = dict(params=v['params'], conn_prob=v['conn_prob'], seed_run=1000 * k + s + 1,
             n_neuronal_spikes=100, mean_FR_Hz=5.0, frac_active=0.5)
    j.update(kw)
    for d in drop:
        j.pop(d)
    # json.dump writes NaN / Infinity tokens, which json.load reads back
    with open(os.path.join(topo, 'iter_%05d.json' % s), 'w') as f:
        json.dump(j, f)


# Amendment 3 (final check F2): a sidecar lacking a finite mean_FR_Hz or
# frac_active, or an integer n_neuronal_spikes or seed_run (key absent, null,
# or not finite) makes the run 'mismatch'; readable cells filled, others empty.
_A3_CASES = [
    ('mean_FR_Hz', 'null'), ('mean_FR_Hz', 'nan'), ('mean_FR_Hz', 'absent'), ('mean_FR_Hz', 'inf'),
    ('frac_active', 'null'), ('frac_active', 'nan'), ('frac_active', 'absent'),
    ('n_neuronal_spikes', 'null'), ('n_neuronal_spikes', 'absent'),
    ('seed_run', 'null'), ('seed_run', 'absent'),
]


@pytest.mark.parametrize('key,how', _A3_CASES, ids=['%s-%s' % c for c in _A3_CASES])
def test_amendment3_incomplete_sidecar_is_mismatch(env, tmp_path, key, how):
    RS, plan, path = _fab(env, tmp_path)
    for k in range(len(plan['vectors'])):
        _side(plan, k, 0); _side(plan, k, 1)
    val = {'null': None, 'nan': float('nan'), 'inf': float('inf')}.get(how)
    if how == 'absent':
        _side_raw(plan, 0, 1, drop=(key,))
    else:
        _side_raw(plan, 0, 1, **{key: val})
    r = run([sys.executable, os.path.join(env['lc'], 'replay_sets.py'), 'verify', '--plan', path],
            cwd=env['lc'])
    assert r.returncode == 1, r.stdout[-400:]
    assert r.stdout.strip().splitlines()[-1].startswith('[replay] verify:')
    df = pd.read_csv(os.path.join(plan['out_dir'], 'replay_index.csv'), dtype=str, keep_default_na=False)
    bad = df[(df.vector_idx == '0') & (df.iter_idx == '1')]
    assert len(bad) >= 1 and (bad.status == 'mismatch').all(), bad.status.tolist()
    for _, row in bad.iterrows():
        assert row[key] == '', (key, row[key])                   # the unreadable cell is empty
        for other in ('seed_run', 'n_neuronal_spikes', 'mean_FR_Hz', 'frac_active'):
            if other != key:
                assert row[other] != '', other                    # readable cells filled
        assert row['activity_class'] == '' and row['npz_relpath'] == ''
    # every ok row is complete, and Block 16 reads the index without refusing it
    for _, row in df[df.status == 'ok'].iterrows():
        assert all(row[c] != '' for c in INDEX_COLUMNS), dict(row)
    assert (df.status == 'ok').sum() == len(df) - len(bad)
    sys.path.insert(0, RC)
    import loading as LD
    idx = LD.read_replay_index(plan['out_dir'])
    assert len(idx) == len(df)


def test_amendment3_integer_cells_written_as_integers(env, tmp_path):
    """ok rows: seed_run and n_neuronal_spikes are integer cells (no '.0'),
    so that Block 16 reads seed_run as Int64 exactly (seed values up to 2^31
    and beyond 2^53 are kept exactly)."""
    RS, plan, path = _fab(env, tmp_path)
    for k in range(len(plan['vectors'])):
        _side(plan, k, 0, seed_run=2 ** 53 + 1 + 2 * k); _side(plan, k, 1, seed_run=2 ** 31 + k)
    r = run([sys.executable, os.path.join(env['lc'], 'replay_sets.py'), 'verify', '--plan', path],
            cwd=env['lc'])
    assert r.returncode == 0, r.stdout[-400:]
    df = pd.read_csv(os.path.join(plan['out_dir'], 'replay_index.csv'), dtype=str, keep_default_na=False)
    for _, row in df.iterrows():
        k, s = int(row['vector_idx']), int(row['iter_idx'])
        want = 2 ** 53 + 1 + 2 * k if s == 0 else 2 ** 31 + k
        assert row['seed_run'] == str(want), (row['seed_run'], want)
        assert row['n_neuronal_spikes'] == '100'


def test_amendment3_float_or_bool_integers(env, tmp_path):
    """Spec: 'an integer n_neuronal_spikes and seed_run'. A JSON float 100.0
    or a bool is not an integer: recorded here as observed (mismatch)."""
    RS, plan, path = _fab(env, tmp_path)
    for k in range(len(plan['vectors'])):
        _side(plan, k, 0); _side(plan, k, 1)
    _side_raw(plan, 0, 1, n_neuronal_spikes=100.0)
    _side_raw(plan, 1, 1, seed_run=True)
    run([sys.executable, os.path.join(env['lc'], 'replay_sets.py'), 'verify', '--plan', path],
        cwd=env['lc'])
    df = pd.read_csv(os.path.join(plan['out_dir'], 'replay_index.csv'), dtype=str, keep_default_na=False)
    for k in (0, 1):
        assert set(df[(df.vector_idx == str(k)) & (df.iter_idx == '1')].status) == {'mismatch'}


def test_amendment3_string_rate_is_not_finite_number(env, tmp_path):
    """Spec: 'a finite mean_FR_Hz'. A JSON string "5.0" is not a number."""
    RS, plan, path = _fab(env, tmp_path)
    for k in range(len(plan['vectors'])):
        _side(plan, k, 0); _side(plan, k, 1)
    _side_raw(plan, 0, 1, mean_FR_Hz='5.0')
    r = run([sys.executable, os.path.join(env['lc'], 'replay_sets.py'), 'verify', '--plan', path],
            cwd=env['lc'])
    df = pd.read_csv(os.path.join(plan['out_dir'], 'replay_index.csv'), dtype=str, keep_default_na=False)
    st = set(df[(df.vector_idx == '0') & (df.iter_idx == '1')].status)
    assert st == {'mismatch'}, (st, r.returncode)


def test_amendment3_thresholds_pinned_in_smoke_test(env, tmp_path):
    """Amendment 3 reference: the smoke test pins ReplayConfig's thresholds to
    InspectConfig's, and is skipped with a reason when ../campaign_inspect.py
    is absent. Run the smoke test's reference in a copy without that file."""
    d = tmp_path / 'lonely'
    shutil.copytree(env['lc'], d / 'LindaColloDUP')
    r = run([sys.executable, 'smoke_test_replay.py'], cwd=str(d / 'LindaColloDUP'), timeout=900)
    line = [ln for ln in r.stdout.splitlines() if 'test_reference_thresholds' in ln]
    assert line and line[0].startswith('SKIP') and len(line[0].split(None, 3)) == 4, line
    # and the values agree today (independent read of both configs)
    sys.path.insert(0, ROOT)
    import campaign_inspect as CI
    a, b = env['RS'].ReplayConfig(), CI.InspectConfig()
    assert (a.silent_frac_active, a.high_rate_hz, a.saturated_rate_hz) == (0.1, 20.0, 300.0)
    assert (b.a_min, b.r_high_hz, b.r_sat_hz) == (0.1, 20.0, 300.0)


def test_dryrun_reserves_seed_span_with_note(env, tmp_path):
    """Block 15 Job [S8, 4d6ebcf]: DRYRUN writes no plan but reserves the
    seed span in artifacts/seed_ledger.tsv with the note DRYRUN-not-submitted."""
    reg = env['reg']
    d = tmp_path / 'lc'
    shutil.copytree(env['lc'], d)
    make_sets(reg, tmp_path / 's.csv', n_wells=3)
    stub = tmp_path / 'bin'
    stub.mkdir()
    (stub / 'qsub').write_text('#!/bin/bash\necho QSUB >> %s/q.log\necho 1.x\n' % tmp_path)
    (stub / 'qsub').chmod(0o755)
    (tmp_path / 'scan').mkdir()
    e = {'PATH': str(stub) + os.pathsep + os.environ['PATH'], 'REFRACTORY_CLAMP': 'yes', 'DRYRUN': '1',
         'SETS_CSV': str(tmp_path / 's.csv'), 'SEED_SCAN_TREE': str(tmp_path / 'scan'),
         'REPLAY_TAG': 'spec_led'}
    r = run(['bash', str(d / 'launch_replay.sh')], cwd=str(d), env=e)
    assert r.returncode == 0, r.stderr[-800:]
    led = d / 'artifacts' / 'seed_ledger.tsv'
    assert led.is_file()
    rows = [ln.split('\t') for ln in led.read_text().splitlines() if ln and not ln.startswith('#')]
    mine = [x for x in rows if 'replay_spec_led' in x]
    assert len(mine) == 1 and mine[0][-1] == 'DRYRUN-not-submitted', rows
    assert int(mine[0][4]) == 5                                  # span = 5 distinct vectors
    assert not (d / 'campaign_replay_spec_led').exists() and not (tmp_path / 'q.log').exists()


# --------------------------------------------------------------------- run

def test_run_skip_done_and_rename_partial(env, tmp_path):
    RS, plan, path = _fab(env, tmp_path)
    stub = tmp_path / 'stub_python'
    stub.write_text('#!/bin/bash\n'
                    'out=""; while [ $# -gt 0 ]; do [ "$1" = --out_dir ] && out="$2"; shift; done\n'
                    'mkdir -p "$out/topo_00000"; for s in 0 1; do echo "{}" > "$out/topo_00000/iter_0000$s.json"; done\n'
                    'echo called >> %s/calls.log\n' % tmp_path)
    stub.chmod(0o755)
    _side(plan, 0, 0); _side(plan, 0, 1)                      # done
    _side(plan, 1, 0)                                         # partial
    assert RS.vector_state(plan, 0) == 'done' and RS.vector_state(plan, 1) == 'partial'
    assert RS.vector_state(plan, 2) == 'absent'
    assert RS.run_vector(plan, 0, str(stub)) == 0
    assert not (tmp_path / 'calls.log').exists()              # skipped
    RS.run_vector(plan, 1, str(stub))
    sweep = os.path.join(plan['out_dir'], plan['vectors'][1]['sweep_dir'])
    renamed = [n for n in os.listdir(plan['out_dir'])
               if n.startswith(plan['vectors'][1]['sweep_dir'] + '.partial-')]
    assert len(renamed) == 1 and RS.vector_state(plan, 1) == 'done'
    assert os.path.isfile(os.path.join(plan['out_dir'], renamed[0], 'topo_00000', 'iter_00000.json'))
    assert os.path.isfile(os.path.join(sweep, 'replay_sweep.log'))


def test_activity_class_equals_block14(env):
    RS = env['RS']
    sys.path.insert(0, ROOT)
    import campaign_inspect as CI
    rng = np.random.default_rng(2)
    r = np.concatenate([[20.0, 300.0, 299.999, 20.000001, 0.0], 10 ** rng.uniform(-2, 3, 300)])
    a = np.concatenate([[0.1, 0.5, 0.5, 0.5, 0.0999], rng.uniform(0, 1, 300)])
    names = ('silent', 'active', 'high', 'saturated')
    b14 = [names[c] for c in CI.classify(r, a, CI.InspectConfig())]
    b15 = [RS.activity_class(x, y, RS.ReplayConfig()) for y, x in zip(r, a)]
    assert b14 == b15


def test_replay_config_defaults(env):
    RS = env['RS']
    c = RS.ReplayConfig()
    assert (c.mode, c.conn_rule, c.simtime, c.c_max, c.density) == ('Neuronal', 'flat', 180.0, 350.0, 1300.0)
    assert (c.displ_bias, c.seed_stoa_gate, c.seed_device, c.seed_neuron, c.seed_synapse, c.seed_astro) == \
        (20.0, 71, 50, 39, 35, 60)
    assert (c.n_topologies, c.n_params_per_worker) == (1, 1)


def test_job_scripts(env, tmp_path):
    for f in ('launch_replay.sh', 'submit_replay.sh'):
        p = os.path.join(LCDUP, f)
        assert run(['bash', '-n', p]).returncode == 0
        assert b'\r' not in open(p, 'rb').read()
    # launcher DRYRUN with a stub qsub: one qsub line, nothing submitted, no plan
    reg = env['reg']
    make_sets(reg, tmp_path / 's.csv', n_wells=3)
    stub = tmp_path / 'bin'
    stub.mkdir()
    (stub / 'qsub').write_text('#!/bin/bash\necho QSUB >> %s/q.log\necho 1.x\n' % tmp_path)
    (stub / 'qsub').chmod(0o755)
    (tmp_path / 'scan').mkdir()
    e = {'PATH': str(stub) + os.pathsep + os.environ['PATH'], 'REFRACTORY_CLAMP': 'yes', 'DRYRUN': '1',
         'SETS_CSV': str(tmp_path / 's.csv'), 'SEED_SCAN_TREE': str(tmp_path / 'scan'),
         'REPLAY_TAG': 'spec_t'}
    r = run(['bash', os.path.join(env['lc'], 'launch_replay.sh')], cwd=env['lc'], env=e)
    assert r.returncode == 0, r.stderr[-800:]
    assert r.stdout.count('[dry run] qsub') == 1 and not (tmp_path / 'q.log').exists()
    assert not os.path.exists(os.path.join(env['lc'], 'campaign_replay_spec_t'))
    assert '[replay] distinct vectors: 5' in r.stdout
