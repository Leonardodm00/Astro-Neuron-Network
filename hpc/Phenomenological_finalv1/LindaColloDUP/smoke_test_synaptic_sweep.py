#!/usr/bin/env python3
"""Smoke test of the sweep generator and of the synaptic analysis (SPEC Block
21): the synaptic levels, the set_id parser, the effect test on a planted
table; and the oracles G1 to G8 of the neuron design (amendment 2).

    python3 smoke_test_synaptic_sweep.py          # no simulation
    python3 smoke_test_synaptic_sweep.py --sim    # adds G8, about two minutes

G1 to G8 use smoke_test_replay.py's synthetic sets (60 rows, 56 distinct
vectors) and its scratch copy of the root pipeline, here with campaign n02's
ranges patch too. G6 needs git and commit e32b3bf; G8 needs --sim, Brian2 and
a C++ compiler; each is skipped otherwise.
Last line: "-- <p> pass, <f> fail, <s> skip".  Pure ASCII, LF line endings.
"""
import contextlib
import io
import json
import math
import os
import shutil
import subprocess
import sys
import time
import traceback
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import synaptic_sweep_sets as G       # noqa: E402
import synaptic_sweep_analysis as A   # noqa: E402
import replay_sets as RS              # noqa: E402
import smoke_test_replay as T         # noqa: E402  (its synthetic sets and scratch folder)

RUN_SIM = '--sim' in sys.argv
REF_COMMIT = 'e32b3bf'                # the generator before amendment 2 (G6)
SEED_BASE = 5000
# The neuron design as SPEC Block 21, amendment 2 states it, typed here from
# the entry: axis -> (lo, hi, scale)
SPEC_NEURON = {
    'Cm': (9.2, 34.5, 'linear'), 'VR': (-68.2, -53.0, 'linear'), 'VA': (-73.0, -38.0, 'linear'),
    'Sigma': (1.0, 15.0, 'linear'), 'gbarA': (0.01, 10.0, 'log'), 'delta_gA': (0.005, 30.0, 'log'),
    'tauA': (3.0, 20000.0, 'log'),
}
_C = {}


# --------------------------------------------------------------- helpers ---

def n02_folder():
    """A scratch copy of the root pipeline with the freeze, g box and n02
    ranges patches."""
    if 'folder' not in _C:
        d = T.build_folder(T._TMP / 'n02')
        shutil.copy(os.path.join(HERE, 'apply_n02_ranges_patch.py'), d)
        r = subprocess.run([sys.executable, 'apply_n02_ranges_patch.py'], cwd=str(d),
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stdout + r.stderr
        _C['folder'] = d
    return _C['folder']


def inputs():
    """(sets DataFrame, sets csv, base plan json, library): the synthetic
    sets with named columns for the three candidates as well, and the plan of
    their base replay."""
    if 'inputs' not in _C:
        df = T.make_sets(T.library())
        lib = RS.load_library(str(n02_folder()))
        at = df.columns.get_loc(RS.CONN_PROB_COLUMN)
        for axis, unit in (('Cm', 'pF'), ('VR', 'mV'), ('VA', 'mV')):
            df.insert(at, '%s_%s' % (axis, unit), df['params37_%d' % lib.param_names.index(axis)])
        csv = T.write_sets(df, T._TMP / 'sweep_base_sets.csv')
        plan = RS.build_plan(str(csv), str(n02_folder()), str(T._TMP / 'base_out'), 'base', SEED_BASE)
        path = RS.write_plan(plan, str(T._TMP / 'base_out'))
        _C['inputs'] = (RS.load_sets(str(csv)), csv, path, lib)
    return _C['inputs']


def run_generator(out, *extra, lib_dir=None, sets=None):
    """(exit status, stdout) of the generator's main."""
    _, csv, plan, _ = inputs()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = G.main(['--sets', str(sets or csv), '--base_plan', str(plan),
                     '--lib_dir', str(lib_dir or n02_folder()), '--out_dir', str(out)] + list(extra))
    return rc, buf.getvalue()


def neuron():
    """(chunk DataFrames read back from the files, manifest, folder)."""
    if 'neuron' not in _C:
        out = T._TMP / 'neursweep_sets'
        rc, text = run_generator(out, '--design', 'neuron')
        assert rc == 0, text
        assert text.strip().splitlines()[-1] == (
            '[synsweep] wrote 2160 rows (60 sets, 56 distinct base vectors, x 7 axes x 5 levels + base) '
            'in 8 chunk(s)'), text
        assert sorted(os.listdir(out)) == ['neursweep_c%d.csv' % k for k in range(8)] + ['neursweep_manifest.json']
        chunks = [pd.read_csv(out / ('neursweep_c%d.csv' % k), float_precision='round_trip') for k in range(8)]
        _C['neuron'] = (chunks, json.loads((out / 'neursweep_manifest.json').read_text()), out)
    return _C['neuron']


# ---------------------------------------------------------------- checks ---


def test_levels():
    for axis, (lo, hi) in G.N01_BOXES.items():
        x = G.levels(lo, hi)
        assert x.size == 5 and abs(x[0] - lo) < 1e-12 * lo and abs(x[-1] - hi) < 1e-12 * hi, axis
        assert np.allclose(np.diff(np.log(x)), np.log(hi / lo) / 4), axis
    assert G.N01_BOXES['U_0_sr'] == (0.1, 1.0)


def test_parse():
    assert A.parse_set_id('w23_J__Omega_f_sr_l4') == ('w23_J', 'Omega_f_sr', 4)
    assert A.parse_set_id('w4_S__x0_l0') == ('w4_S', 'x0', 0)


def test_planted_effect():
    rng = np.random.default_rng(1)
    rows = []
    for base in ['w1_J', 'w2_S', 'w3_J']:
        for axis in ['U_0_ar', 'Omega_d']:
            for lv in range(5):
                for _s in range(3):
                    mu = 5.0 * (1.5 ** lv) if axis == 'Omega_d' else 5.0
                    r = {'base': base, 'axis': axis, 'level': lv}
                    for k in A.RASTER + A.ELECTRODES:
                        r[k] = (0.3 + rng.normal(0, 0.02)) if k in A.LINEAR else mu * np.exp(rng.normal(0, 0.1))
                    rows.append(r)
    e = A.effects(pd.DataFrame(rows))
    g = e[~e.readout.isin(list(A.LINEAR))]
    assert g[g.axis == 'Omega_d'].effect.all(), 'planted effect missed'
    # BH bounds the share of false discoveries among discoveries (5 %), not their number:
    # the null axis may give a few; check the share, with room for one test's chance
    false = int(g[g.axis == 'U_0_ar'].effect.sum())
    found = int(g.effect.sum())
    print('    planted: %d discoveries, %d on the null axis' % (found, false))
    assert false / max(found, 1) <= 0.10, 'false-discovery share %d/%d' % (false, found)
    assert not e[e.readout.isin(list(A.LINEAR))].effect.any()
    s = A.summarise(e)
    assert set(s.columns) >= {'axis', 'readout', 'n_vectors', 'n_effect', 'frac_effect'}


def test_g1_neuron_levels():
    _, manifest, _ = neuron()
    lib = inputs()[3]
    assert manifest['design'] == 'neuron' and list(manifest['axes']) == list(SPEC_NEURON)
    for axis, (lo, hi, scale) in SPEC_NEURON.items():
        e = manifest['axes'][axis]
        assert set(e) == {'index', 'scale', 'box', 'levels'}, e
        assert e['index'] == lib.param_names.index(axis) and e['scale'] == scale and e['box'] == [lo, hi], e
        x = e['levels']
        assert len(x) == 5
        if scale == 'linear':
            assert x[0] == lo and x[-1] == hi, axis
            step = (hi - lo) / 4
            assert all(abs((b - a) - step) <= 1e-12 * step for a, b in zip(x, x[1:])), (axis, x)
        else:                         # exp(ln x) returns x to a few ulp times |ln x|: 1e-12 is ample
            assert abs(x[0] - lo) <= 1e-12 * lo and abs(x[-1] - hi) <= 1e-12 * hi, axis
            q = (hi / lo) ** 0.25
            assert all(abs(b / a - q) <= 1e-12 * q for a, b in zip(x, x[1:])), (axis, x)
        if axis in ('VR', 'VA'):
            assert max(x) < 0, (axis, x)


def test_g2_theta_and_value():
    chunks, manifest, _ = neuron()
    df = pd.concat(chunks)
    n = 0
    named = {'Cm': 'Cm_pF', 'VR': 'VR_mV', 'VA': 'VA_mV', 'Sigma': 'Sigma_mV', 'gbarA': 'gbarA_nS',
             'delta_gA': 'delta_gA_nS', 'tauA': 'tauA_ms'}
    for axis, (_, _, scale) in SPEC_NEURON.items():
        e = manifest['axes'][axis]
        j = e['index']
        for _, r in df[df.sweep_axis == axis].iterrows():
            x = e['levels'][int(r['sweep_level'])]
            th = x if scale == 'linear' else math.log(x)
            assert r['sweep_value'] == x and r['params37_%d' % j] == x, (r['set_id'], r['sweep_value'], x)
            assert r[named[axis]] == x, (r['set_id'], named[axis])
            assert abs(r['theta37_%d' % j] - th) <= 1e-15 * abs(th), (r['set_id'], r['theta37_%d' % j], th)
            if 'u_' + axis in df.columns:
                assert r['u_' + axis] == r['sweep_level'] / 4.0, r['set_id']
            n += 1
    assert n == 60 * 35


def test_g2_other_columns_kept():
    """A level's row differs from its set only in the swept axis's columns."""
    chunks, manifest, _ = neuron()
    sets = inputs()[0].set_index('set_id')
    df = pd.concat(chunks)
    cols = RS.params_columns() + RS.theta_columns() + [RS.CONN_PROB_COLUMN]
    ref = sets.loc[df['sweep_base'], cols].to_numpy(dtype=float)
    changed = df[cols].to_numpy(dtype=float) != ref
    own = np.zeros_like(changed)
    for i, axis in enumerate(df['sweep_axis']):
        if axis != 'base':
            j = manifest['axes'][axis]['index']
            own[i, j] = own[i, j + RS.N_DIMS_FILE] = True
    assert not (changed & ~own).any()


def test_g3_base_rows():
    chunks, _, _ = neuron()
    sets = inputs()[0].set_index('set_id')
    b = pd.concat(chunks)
    b = b[b.sweep_axis == 'base']
    assert sorted(b.sweep_base) == sorted(sets.index)
    for _, r in b.iterrows():
        assert A.parse_set_id(r['set_id']) == (r['sweep_base'], 'base', 0), r['set_id']
        assert r['sweep_level'] == 0 and np.isnan(r['sweep_value'])
        want = sets.loc[r['sweep_base']]
        assert all(r[c] == want[c] for c in RS.params_columns() + [RS.CONN_PROB_COLUMN]), r['set_id']


def test_g4_counts():
    chunks, manifest, _ = neuron()
    df = pd.concat(chunks)
    with open(inputs()[2]) as fh:
        seed_of = {s: v['seed_master'] for v in json.load(fh)['vectors'] for s in v['set_ids']}
    assert len(df) == 60 * 36 == manifest['n_rows'] and df.set_id.is_unique
    for base, g in df.groupby('sweep_base'):
        assert len(g) == 36 and set(g.seed_master) == {seed_of[base]}, base
    seeds = sorted(set(seed_of.values()))
    assert len(seeds) == 56 == manifest['n_base_vectors']
    for k, c in enumerate(chunks):                # rank of the base seed_master mod n_chunks
        assert sorted(set(c.seed_master)) == seeds[k::8], k


def test_g5_refusals():
    # Sigma's n02 box without the line that keeps it linear: the registry's own
    # rule (log10(hi / lo) >= 1) then makes it logarithmic
    bad = T._TMP / 'sigma_log'
    shutil.copytree(n02_folder(), bad)
    f = bad / 'HPC_main_sweep.py'
    lines = f.read_text().splitlines(True)
    kept = [x for x in lines if not x.startswith('LOG_PARAMS.discard(0)')]
    assert len(kept) == len(lines) - 1
    f.write_text(''.join(kept))
    assert 0 in RS.load_library(str(bad)).log_idx
    out = T._TMP / 'refused'
    rc, text = run_generator(out, '--design', 'neuron', lib_dir=bad)
    assert rc == 2 and 'Sigma' in text, (rc, text)
    for axis, box, code in (('gbarA', ('0', '10'), 2), ('tauA', ('-3', '10'), 2), ('Cm', ('20', '20'), 2),
                            ('VR', ('-53', '-68.2'), 2), ('VR', ('-60.5', '-55'), 0)):
        rc, text = run_generator(out if code else T._TMP / 'accepted', '--design', 'neuron',
                                 '--axes', axis, '--box', *box)
        assert rc == code and (code == 0 or axis in text), (axis, box, rc, text)
    rc, text = run_generator(out, '--design', 'neuron', '--axes', 'x0')     # the other design's axis
    assert rc == 2, text
    assert not out.exists(), 'a refused call wrote files'


def test_g6_synaptic_unchanged():
    if shutil.which('git') is None:
        raise unittest.SkipTest('no git')
    old = T._TMP / 'old_generator'
    old.mkdir()
    for name in ('synaptic_sweep_sets.py', 'replay_sets.py'):
        r = subprocess.run(['git', 'show', '%s:./%s' % (REF_COMMIT, name)], cwd=HERE, capture_output=True)
        if r.returncode != 0:
            raise unittest.SkipTest('commit %s not readable here' % REF_COMMIT)
        (old / name).write_bytes(r.stdout)
    _, csv, plan, _ = inputs()
    for k, extra in enumerate(([], ['--bases', 'w3_J,w5_S', '--axes', 'Omega_d', '--box', '0.02', '0.05',
                                    '--n_levels', '4', '--n_chunks', '1'])):
        got = []
        for tag, script in (('old', old / 'synaptic_sweep_sets.py'),
                            ('new', Path(HERE) / 'synaptic_sweep_sets.py')):
            out = T._TMP / ('syn_%s_%d' % (tag, k))
            r = subprocess.run([sys.executable, '-B', str(script), '--sets', str(csv), '--base_plan', str(plan),
                                '--lib_dir', str(n02_folder()), '--out_dir', str(out)] + extra,
                               capture_output=True, timeout=600)
            assert r.returncode == 0, r.stderr.decode()
            got.append((r.stdout, {f.name: f.read_bytes() for f in out.iterdir()}))
        assert got[0] == got[1], 'the synaptic design changed (%s)' % extra
        assert len(got[0][1]) == (9 if k == 0 else 2)


def test_g7_replay_checks():
    _, _, out = neuron()
    lib = inputs()[3]
    n_vectors = 0
    for k in range(8):
        path = out / ('neursweep_c%d.csv' % k)
        sets = RS.load_sets(str(path))
        assert RS.check_sets_against_library(sets, lib) == []
        n_vectors += len(RS.distinct_vectors(sets, lib))
    assert n_vectors == 56 * 36, n_vectors        # one run per point: 2,016 (D-037)
    _, stats = RS.consistency_checks(sets, lib)
    assert all(not stats[x]['skipped'] and stats[x]['n_columns'] > 0 for x in 'abc'), stats
    plan = RS.build_plan(str(path), str(n02_folder()), str(T._TMP / 'g7'), 'g7', 1, n_seeds=1)
    assert {v['seed_master'] for v in plan['vectors']} == set(sets['seed_master'])
    # the check is live: ln on a linear axis is refused
    j = lib.param_names.index('Cm')
    sets.loc[0, 'theta37_%d' % j] = math.log(sets.loc[0, 'params37_%d' % j])
    assert len(RS.check_sets_against_library(sets, lib)) == 1


def test_with_base_synaptic():
    out = T._TMP / 'syn_base'
    rc, text = run_generator(out, '--with_base', '--bases', 'w3_J', '--n_chunks', '1')
    assert rc == 0 and 'x 7 axes x 5 levels + base) in 1 chunk(s)' in text, text
    df = pd.read_csv(out / 'synsweep_c0.csv')
    assert len(df) == 36 and list(df[df.sweep_axis == 'base'].set_id) == ['w3_J__base_l0']


def test_g8_sim():
    if not RUN_SIM:
        raise unittest.SkipTest('compiled run: pass --sim')
    if shutil.which('g++') is None and shutil.which('c++') is None:
        raise unittest.SkipTest('no C++ compiler')
    try:
        import brian2  # noqa: F401
    except ImportError:
        raise unittest.SkipTest('no Brian2')
    out = T._TMP / 'g8_sets'
    rc, text = run_generator(out, '--design', 'neuron', '--bases', 'w3_J', '--axes', 'Cm', '--n_levels', '2',
                             '--n_chunks', '1')
    assert rc == 0, text
    camp = T._TMP / 'g8_campaign'
    rc, text = T._main(['plan', '--sets', str(out / 'neursweep_c0.csv'), '--lib_dir', str(n02_folder()),
                        '--out', str(camp), '--tag', 'g8', '--seed_base', '1', '--n_seeds', '1',
                        '--c_max', '120', '--simtime', '2'])
    assert rc == 0, text
    path = str(camp / RS.PLAN_NAME)
    t0 = time.time()
    rc, text = T._main(['run', '--plan', path, '--all', '--jobs', '1', '--python', sys.executable,
                        '--scratch_root', str(T._TMP / 'g8_scratch')])
    dt = time.time() - t0
    plan = RS.read_plan(path)
    logs = ''.join((camp / v['sweep_dir'] / 'replay_sweep.log').read_text()[-1500:] for v in plan['vectors'])
    assert rc == 0, text + logs
    idx = RS.verify(plan).set_index('set_id')
    assert len(idx) == 3 and set(idx['status']) == {'ok'}, idx['status']
    df = pd.read_csv(out / 'neursweep_c0.csv', float_precision='round_trip').set_index('set_id')
    j = inputs()[3].param_names.index('Cm')
    trains = {}
    for v in plan['vectors']:
        sid, = v['set_ids']
        want = 'Cm=%r' % float(df.loc[sid, 'params37_%d' % j])
        ran = json.loads((camp / v['sweep_dir'] / 'job_args.json').read_text())['freeze']
        assert want in v['freeze'].split(',') and want in ran.split(','), (sid, want)
        with np.load(camp / v['sweep_dir'] / 'topo_00000' / 'iter_00000.npz') as z:
            trains[sid] = (z['spk_N_t'], z['spk_N_i'])
        print('    [g8] %-14s %s pF: %d spikes, seed_run %s'
              % (sid, want, len(trains[sid][0]), idx.loc[sid, 'seed_run']))
    lo, hi = trains['w3_J__Cm_l0'], trains['w3_J__Cm_l1']
    # same topology and run seed: a difference comes from Cm, not from the noise
    assert idx['seed_run'].nunique() == 1, idx['seed_run']
    assert len(lo[0]) and len(hi[0]), 'a silent run cannot show an effect of Cm'
    assert not (np.array_equal(lo[0], hi[0]) and np.array_equal(lo[1], hi[1])), 'Cm does not reach the simulation'
    print('    [g8] 3 runs in %.0f s' % dt)


def main():
    n_pass = n_fail = n_skip = 0
    for t in (test_levels, test_parse, test_planted_effect, test_g1_neuron_levels, test_g2_theta_and_value,
              test_g2_other_columns_kept, test_g3_base_rows, test_g4_counts, test_g5_refusals,
              test_g6_synaptic_unchanged, test_g7_replay_checks, test_with_base_synaptic, test_g8_sim):
        try:
            t()
            n_pass += 1
            print('PASS  %s' % t.__name__)
        except unittest.SkipTest as exc:
            n_skip += 1
            print('SKIP  %s: %s' % (t.__name__, exc))
        except Exception:              # reported with its traceback, never hidden
            n_fail += 1
            print('FAIL  %s:\n%s' % (t.__name__, traceback.format_exc()))
    print('-- %d pass, %d fail, %d skip' % (n_pass, n_fail, n_skip))
    return 1 if n_fail else 0


if __name__ == '__main__':
    sys.exit(main())
