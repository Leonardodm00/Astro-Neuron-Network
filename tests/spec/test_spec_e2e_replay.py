"""End to end (tester step 6) on the real entry points of Blocks 15, 16, 17
and 14, with Brian2 compiled runs on a minimal case (SPEC section 7:
C_MAX 120 um, SIMTIME 2 s; 2 vectors x 2 seeds):

  replay_sets.py plan / run --all / verify          (Block 15)
  make_replay_figures.py --campaign --mea --recordings (Blocks 16, 17)
  aggregate_sweep.py --write-index; campaign_inspect.py (Block 14)

The virtual MEA (hpc/MEA Traces/, out of scope) and the recorded windows (no
file exists, SPEC section 7) are replaced by files written here in the
formats of Block 16. The vectors include Sigma = 2.5 mV (inside n02's box
only) and U_0_sr = 0.9 (outside the registry box [0.01, 0.7]): freezing by
value must still put the exact float64 into the sidecar.

Run with:  python3 -m pytest -q tests/spec/test_spec_e2e_replay.py
"""
import glob
import json
import os
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(__file__))
from _spec_helpers import RC, ROOT, build_lcdup, import_registry, run  # noqa: E402
from test_spec_block15_replay_sets import make_sets  # noqa: E402

pytestmark = pytest.mark.skipif(shutil.which('g++') is None, reason='needs a C++ compiler')


def _campaign(lc, sets, name, seed_base):
    out = os.path.join(os.path.dirname(sets), name)
    py = sys.executable
    r = run([py, 'replay_sets.py', 'plan', '--sets', sets, '--lib_dir', lc, '--out', out, '--tag', name,
             '--seed_base', str(seed_base), '--simtime', '2', '--c_max', '120'], cwd=lc)
    assert r.returncode == 0, r.stdout + r.stderr
    plan = os.path.join(out, 'replay_plan.json')
    r = run([py, 'replay_sets.py', 'run', '--plan', plan, '--all', '--jobs', '1'], cwd=lc, timeout=1800)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    r = run([py, 'replay_sets.py', 'verify', '--plan', plan], cwd=lc)
    return out, r


@pytest.fixture(scope='module')
def e2e():
    d = tempfile.mkdtemp(prefix='spece2e_')
    lc = build_lcdup(d, patches=('freeze', 'box', 'sigma'))
    reg = import_registry(lc)
    sets = os.path.join(d, 'sets.csv')
    df = make_sets(reg, sets, n_wells=1, shared_wells=())
    iu = reg['names'].index('U_0_sr')
    df.loc[0, 'params37_0'] = 2.5
    df.loc[0, 'theta37_0'] = 2.5
    df.loc[0, 'Sigma_mV'] = 2.5
    df.loc[1, 'params37_%d' % iu] = 0.9
    df.loc[1, 'theta37_%d' % iu] = float(np.log(0.9))
    df.to_csv(sets, index=False, float_format='%.17g')
    camp1, v1 = _campaign(lc, sets, 'campaign_replay_a', 4000)
    camp2, v2 = _campaign(lc, sets, 'campaign_replay_b', 4000)
    yield dict(d=d, lc=lc, reg=reg, sets=sets, df=df, camp1=camp1, camp2=camp2, v1=v1, v2=v2)
    shutil.rmtree(d, ignore_errors=True)


def test_verify_all_ok_and_exact(e2e):
    v = e2e['v1']
    assert v.returncode == 0, v.stdout[-2000:]
    assert v.stdout.strip().splitlines()[-1].startswith('[replay] verify:')
    idx = pd.read_csv(os.path.join(e2e['camp1'], 'replay_index.csv'))
    assert (idx.status == 'ok').all() and len(idx) == 4
    plan = json.load(open(os.path.join(e2e['camp1'], 'replay_plan.json')))
    df = e2e['df']
    for vec in plan['vectors']:
        row = df[df.set_id == vec['set_ids'][0]].iloc[0]
        want = np.array([row['params37_%d' % j] for j in range(37)] + [e2e['reg']['nominal'][37]])
        for s in (0, 1):
            side = json.load(open(os.path.join(e2e['camp1'], vec['sweep_dir'], 'topo_00000',
                                               'iter_%05d.json' % s)))
            np.testing.assert_array_equal(np.array(side['params'], dtype=np.float64), want)  # exact
            assert side['conn_prob'] == row['conn_prob_1']
        seeds = idx[idx.vector_idx == vec['vector_idx']].seed_run.tolist()
        assert len(set(seeds)) == 2
    for f in glob.glob(os.path.join(e2e['camp1'], 'sweep_*', 'topo_00000', 'iter_*.npz')):
        z = np.load(f)
        assert z['spk_N_t'].dtype == np.float32 and z['spk_N_i'].dtype == np.int32
        assert np.all(np.isfinite(z['spk_N_t'])) and z['spk_N_t'].max(initial=0) < 2.0 + 1e-6


def test_same_seed_reproducible(e2e):
    assert e2e['v2'].returncode == 0
    a = sorted(glob.glob(os.path.join(e2e['camp1'], 'sweep_*', 'topo_00000', 'iter_*.npz')))
    b = sorted(glob.glob(os.path.join(e2e['camp2'], 'sweep_*', 'topo_00000', 'iter_*.npz')))
    assert len(a) == len(b) == 4
    for x, y in zip(a, b):
        zx, zy = np.load(x), np.load(y)
        np.testing.assert_array_equal(zx['spk_N_t'], zy['spk_N_t'])
        np.testing.assert_array_equal(zx['spk_N_i'], zy['spk_N_i'])
    ia = pd.read_csv(os.path.join(e2e['camp1'], 'replay_index.csv'))
    ib = pd.read_csv(os.path.join(e2e['camp2'], 'replay_index.csv'))
    assert ia.seed_run.tolist() == ib.seed_run.tolist()


def _fake_mea_and_recordings(e2e):
    camp = e2e['camp1']
    mea = os.path.join(e2e['d'], 'mea', os.path.basename(camp))
    idx = pd.read_csv(os.path.join(camp, 'replay_index.csv'))
    for _, r in idx.drop_duplicates(['vector_idx', 'iter_idx']).iterrows():
        z = np.load(os.path.join(camp, r.npz_relpath))
        t, i = z['spk_N_t'], z['spk_N_i']
        keep = (i % 3) == 0
        p = os.path.join(mea, r.sweep_dir, 'topo_00000', 'mea_iter_%05d.npz' % r.iter_idx)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        np.savez(p, det_t=t[keep].astype(np.float32), det_ch=(i[keep] % 9).astype(np.int32),
                 electrode_centers=np.zeros((9, 2)), seed_run=np.int64(r.seed_run),
                 simtime=np.float64(np.ceil(t.max(initial=0))))
    rec = os.path.join(e2e['d'], 'rec')
    os.makedirs(rec, exist_ok=True)
    rng = np.random.default_rng(0)
    rows = []
    w = int(idx.well.iloc[0])
    cond = idx.condition.iloc[0]
    for sub in range(4):
        for win in range(5):
            f = 'w%d_s%d_%d.npz' % (w, sub, win)
            t = np.sort(rng.uniform(0, 2.0, 50))
            np.savez(os.path.join(rec, f), det_t=t, det_ch=rng.integers(0, 9, 50),
                     duration_s=np.float64(2.0), n_electrodes=np.int64(9))
            rows.append((w, cond, sub, win, f))
    pd.DataFrame(rows, columns=['well', 'condition', 'subregion', 'window_idx', 'file']).to_csv(
        os.path.join(rec, 'recorded_windows_index.csv'), index=False)
    return mea, rec


def test_make_replay_figures(e2e):
    mea, rec = _fake_mea_and_recordings(e2e)
    out = os.path.join(e2e['d'], 'figs')
    r = run([sys.executable, os.path.join(RC, 'make_replay_figures.py'), '--campaign', e2e['camp1'],
             '--out', out, '--mea', mea, '--recordings', rec, '--zoom_start', '0.5', '--zoom_len', '1'],
            cwd=RC, timeout=900)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    assert r.stdout.strip().splitlines()[-1].startswith('[figures] wrote')
    figs = sorted(os.listdir(out))
    assert sum(f.startswith('figA_') for f in figs) == 4          # 2 set_ids x (full, zoom)
    assert sum(f.startswith('figB_') for f in figs) == 1
    st = pd.read_csv(os.path.join(out, 'replay_ifr_stats.csv'))
    assert (st.source == 'recording').sum() == 20
    assert (st.source == 'J').sum() == 2 and (st.source == 'S').sum() == 2
    num = st[['mean_hz', 'q05_hz', 'q50_hz', 'q95_hz', 'max_hz']].to_numpy()
    assert np.all(np.isfinite(num)) and np.all(num >= 0)
    assert np.all(num[:, 1] <= num[:, 2]) and np.all(num[:, 2] <= num[:, 3]) and np.all(num[:, 3] <= num[:, 4])
    # the simulated mean rate equals M / (n_e T) of the fake MEA file ('reflect' conserves the total)
    idx = pd.read_csv(os.path.join(e2e['camp1'], 'replay_index.csv'))
    for _, row in st[st.source != 'recording'].iterrows():
        sweep, it = row['unit'].split('/iter_')
        z = np.load(os.path.join(mea, sweep, 'topo_00000', 'mea_iter_%05d.npz' % int(it)))
        M = int(np.sum(z['det_t'] < 2.0))
        np.testing.assert_allclose(row['mean_hz'], M / (9 * 2.0), rtol=1e-12)


def test_campaign_inspect_on_replay(e2e):
    """Block 14 on the replay campaign: its classes equal Block 15's activity_class."""
    lc, camp = e2e['lc'], e2e['camp1']
    root = os.path.dirname(lc)
    r = run([sys.executable, os.path.join(root, 'aggregate_sweep.py'), camp, '--write-index'], cwd=root,
            timeout=600)
    assert r.returncode == 0, r.stderr[-1500:]
    out = os.path.join(e2e['d'], 'inspect')
    r = run([sys.executable, os.path.join(ROOT, 'campaign_inspect.py'), camp, '--out', out], cwd=ROOT)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    s = json.load(open(os.path.join(out, 'inspect_summary.json')))
    idx = pd.read_csv(os.path.join(camp, 'replay_index.csv')).drop_duplicates(['vector_idx', 'iter_idx'])
    assert s['runs_classified'] == 4
    for name in ('silent', 'active', 'high', 'saturated'):
        assert s['classes'][name]['n'] == int((idx.activity_class == name).sum()), name
