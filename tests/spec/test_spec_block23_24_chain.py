"""End to end, Blocks 23 and 24 with their neighbours (4, 15, 16, 18, 19):

raw rasters -> SBI's wt_bank.py -> SBI's look_hier.py on a campaign of the n02
type -> launch_window_replays.sh -> submit_replay.sh (range jobs), then
submit_windows_post.sh -> launch_window_figures.sh -> submit_window_figures.sh,
twice with the same seeds. Compiled runs of 2 s on 120 um. About 12 min on two
cores; needs the two clones, Brian2 and a C++ compiler.

    python3 -m pytest -q -p no:cacheprovider -m slow test_spec_block23_24_chain.py
"""
import csv
import json
import math
import os
import sys

import numpy as np
import pytest

import spec_world as SW
from test_spec_block24_region_export import WELLS, build, sbi_bank

pytestmark = pytest.mark.slow

SBI_LOOK = r'''
import glob, json, os, sys
pipe, shard, camp, old, root = sys.argv[1:6]
sys.path.insert(0, os.path.join(pipe, 'tests'))
import numpy as np
import test_smoke_look_hier as TH          # SBI's own fixture of an L1 / L4 output, on our windows and axes
man = [json.load(open(os.path.join(c, 'sweep_n02', 'manifest.json'))) for c in (camp, old)]
idx = man[0]['active_indices']
names = [man[0]['param_names'][i] for i in idx]
lo = [min(m['param_bounds_theta'][i][0] for m in man) for i in idx]
hi = [max(m['param_bounds_theta'][i][1] for m in man) for i in idx]
TH.AXES, TH.P = names + ['conn_prob'], len(names) + 1
TH.BOUNDS = np.array(list(zip(lo, hi)) + [[0.01, 0.4]])
z = np.load(shard)
wells = sorted(set(z['well'].tolist()))
TH.GROUPS = {g: (int(z['cls'][z['well'] == w][0]), (w,)) for g, w in enumerate(wells)}
TH.LEVELS = [{'name': 'region', 'by': ['well', 'subregion']}, {'name': 'well', 'by': ['well']}, {'name': 'group', 'by': ['well']}]
kU = TH.AXES.index('U_0_sr')

def bank(rng, contam):
    n = z['well'].size
    b = {k: z[k].astype(np.int64) for k in ('well', 'cls', 'subregion', 'window_idx')}
    b.update(rows=np.arange(n), rep_group=np.array([wells.index(w) for w in z['well']]), batch=np.zeros(n, np.int64),
             donor=b['well'].copy(), contaminated=np.zeros(n, bool),
             draws=rng.uniform(0.1, 0.9, (n, TH.N_POST, TH.P)).astype(np.float32),
             logq_draws=rng.normal(-5.0, 2.0, (n, TH.N_POST)).astype(np.float32))
    b['draws'][3, :, kU] = 0.97            # above n02's box: 0.01 * 100 ** 0.97 = 0.87
    return b, n
TH._bank = bank
flag = tuple((int(z['well'][i]), int(z['subregion'][i]), int(z['window_idx'][i])) for i in (1,))
w = TH.build_world(root, {'contam': (), 'flag': flag})
for g, well in enumerate(wells):           # the top level's labels name the well
    p = TH.LC.hier_terms_paths(w['cfg'], g)[1]
    d = json.load(open(p)); d['label'] = 'well=%d' % well; json.dump(d, open(p, 'w'))
look = json.load(open(w['look']))
look['ann'].update(campaign_root=camp, pooled_roots=[old])
look['hier']['replay_levels'] = ['window', 'well']
json.dump(look, open(w['look'], 'w'))
TH.LH.run(w['look'], w['eval'], None)
print('HIER ' + os.path.dirname(w['paths']['sets']))
'''


def n02_campaign(root, lib):
    """Two iterations of a sweep of the n02 type, and a campaign with n01's
    narrower boxes and 37 axes beside it, in the files SBI reads."""
    out = root / 'camp_n02' / 'sweep_n02'
    freeze = 'Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa,EC50_nmda,alpha_syn,O_G,Omega_G'
    args = [sys.executable, lib / 'HPC_main_sweep.py', '--out_dir', out, '--lib_dir', lib, '--scratch_root', root / 'scratch',
            '--n_workers', 2, '--n_topologies', 1, '--n_params_per_worker', 1, '--conn_prob_lo', 0.01, '--conn_prob_hi', 0.4,
            '--conn_rule', 'flat', '--simtime', 0.5, '--mode', 'Neuronal', '--sweep_group', 'neuron_synapse', '--freeze', freeze,
            '--Nn', 115, '--Na', 0, '--density', 1300, '--density_astro', 0, '--c_max', 120, '--seed_master', 4711]
    out.mkdir(parents=True)
    r = SW.run(args, cwd=lib, timeout=1800)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    r = SW.run([sys.executable, lib / 'HPC_main_sweep.py', '--rebuild_manifest_only', '--out_dir', out], cwd=lib)
    assert r.returncode == 0, r.stderr[-800:]
    old = root / 'camp_n01' / 'sweep_n02'
    (old / 'topo_00000').mkdir(parents=True)
    m = json.loads((out / 'manifest.json').read_text())
    box = {'Sigma': (3.0, 15.0), 'tauA': (10.0, 2000.0), 'Omega_d': (0.1, 4.5), 'g_nmda': (0.01, 10.0), 'delta_gA': (0.005, 10.0),
           'U_0_sr': (0.1, 1.0)}
    for n, (a, b) in box.items():
        k = m['param_names'].index(n)
        m['param_bounds_theta'][k] = [math.log(a), math.log(b)] if k in m['log_param_indices'] else [a, b]
    for k in ('param_names', 'param_units', 'param_bounds', 'param_bounds_theta'):
        m[k] = m[k][:37]
    m.update(n_dims=37, log_param_indices=[i for i in m['log_param_indices'] if i < 37])
    (old / 'manifest.json').write_text(json.dumps(m))
    for f in sorted((out / 'topo_00000').glob('iter_*.json')):
        d = json.loads(f.read_text())
        for k in ('params', 'theta', 'param_names'):
            d[k] = d[k][:37]
        (old / 'topo_00000' / f.name).write_text(json.dumps(d))
    return root / 'camp_n02', root / 'camp_n01'


def rows_of(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh))


@pytest.fixture(scope='module')
def chain(tmp_path_factory, lib, stubs, sbi):
    root = tmp_path_factory.mktemp('chain')
    pipe, sbix = sbi
    c = build(root / 'raw', seconds=4.5)                                       # 2 windows of 2 s per region
    bank = root / 'sbi'
    bank.mkdir()
    ds = sbi_bank(c, pipe, sbix, bank)
    n02, n01 = n02_campaign(root, lib)
    r = SW.run([sys.executable, '-c', SBI_LOOK, pipe, bank / 'bank' / 'banks' / 'N' / 'linddupn_real' / 'shard_0000.npz', n02, n01,
                root / 'look'])
    assert r.returncode == 0 and 'LOOK HIER OK' in r.stdout, r.stdout[-1500:] + r.stderr[-1500:]
    hier = [x for x in r.stdout.splitlines() if x.startswith('HIER ')][0][5:]
    d = json.loads(ds.read_text())
    d['hier_windows_csv'] = os.path.join(hier, 'hier_windows.csv')
    ds.write_text(json.dumps(d))
    code = SW.scratch_clone(root / 'clone')
    folder = code / 'hpc' / 'Phenomenological_finalv1' / 'LindaColloDUP'
    (root / 'ANN').mkdir()
    log = root / 'qsub.log'
    texts = {}
    for tag in ('one', 'two'):
        # the pages are launched while the runs are queued, as APPLY_WINDOW_REPLAYS.txt W5 allows
        n = len(SW.qsub_calls(log))
        kw = SW.with_stubs(stubs, log, HIER_DIR=hier, SEED_SCAN_TREE=root / 'ANN', TAG=tag, C_MAX=120, SIMTIME=2, WELL_NCPUS=2,
                           WIN_NCPUS=2, ROUNDS=2, POST_NCPUS=2, SEED_BASE_OVERRIDE=31337)
        r = SW.run(['bash', folder / 'launch_window_replays.sh'], cwd=root, **kw)
        assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
        texts[tag] = [r.stdout]
        camp = folder / ('campaign_replay_' + tag)
        ids = [x.split('-> ')[1].strip() for x in r.stdout.splitlines() if ' -> ' in x and x.strip().startswith('wr_')]
        q = SW.run(['bash', code / 'hpc' / 'replay_compare' / 'launch_window_figures.sh'], cwd=root,
                   **SW.with_stubs(stubs, log, CAMPAIGN=camp, DATASET=ds, NCPUS=2, STUB_QUEUE=ids[-1]))
        assert q.returncode == 0, q.stdout + q.stderr
        calls = SW.qsub_calls(log)[n:]
        assert len(calls) == 4 and SW.opt(calls[3], '-W') == 'depend=afterany:' + ids[-1]
        for argv in calls:                                                      # PBS: -v split at the commas; one task after the other
            v = SW.job_vars(argv)
            tasks = range(int(SW.opt(argv, '-J').split('-')[1]) + 1) if '-J' in argv else [None]
            for i in tasks:
                e = dict(v, SKIP_CONDA=1, PBS_JOBID='1.x')
                if i is not None:
                    e['PBS_ARRAY_INDEX'] = i
                j = SW.run(['bash', argv[-1]], cwd=root, timeout=3000, **e)
                assert j.returncode == 0, (SW.opt(argv, '-N'), i, j.stdout[-2500:], j.stderr[-1500:])
                texts[tag].append(j.stdout)
    return dict(root=root, cohort=c, hier=hier, ds=ds, folder=folder, texts=texts, bank=bank)


def test_every_job_ends_as_the_entries_say(chain):
    n_sets = len(rows_of(os.path.join(chain['hier'], 'hier_parameter_sets.csv')))
    windows = rows_of(os.path.join(chain['hier'], 'hier_windows.csv'))
    n_win, n_well = len(windows), len({r['well'] for r in windows})
    assert n_sets == n_win + n_well
    for tag in ('one', 'two'):
        post, page = chain['texts'][tag][-2:]
        assert ('[windows] done: %d of %d planned runs ok, %d MEA files, 0 sweep folder(s) with a failed MEA run'
                % (n_sets, n_sets, n_sets)) in post.strip().splitlines()[-1]
        assert page.strip().splitlines()[-1].startswith('[pages-job] export exit 0, pages exit 0, pages in ')
        assert '[regions] wrote %d window(s) of %d well(s); 0 well(s) refused' % (n_win, n_well) in page
        assert '[pages] wrote %d page(s) of %d window(s); 0 with a missing simulation' % (n_win, n_win) in page


def test_the_runs_are_the_sets_of_sbis_file(chain):
    """The parameters simulated, bit for bit, against SBI's text; the wells first."""
    sets = rows_of(os.path.join(chain['hier'], 'hier_parameter_sets.csv'))
    win = {int(r['row']): r for r in rows_of(os.path.join(chain['hier'], 'hier_windows.csv'))}
    n_well = len({r['well'] for r in win.values()})
    assert [r['level'] for r in sets] == ['window'] * len(win) + ['well'] * n_well     # SBI writes the windows first
    assert sum(r['outside_reference_box'] != '' for r in sets) >= 1 and sum(r['n_used'] == '0' for r in sets) == 1
    camp = chain['folder'] / 'campaign_replay_one'
    index = rows_of(camp / 'replay_index.csv')
    want = [r for r in sets if r['level'] == 'well'] + [r for r in sets if r['level'] == 'window']
    assert [r['set_id'] for r in index] == [r['set_id'] for r in want]
    seeds = set()
    for k, (r, s) in enumerate(zip(index, want)):
        assert r['status'] == 'ok' and r['sweep_dir'] == 'sweep_replay_task%04d' % k and r['kind'] == s['level']
        side = json.loads((camp / r['npz_relpath'].replace('.npz', '.json')).read_text())
        assert side['params'] == [float(s['params37_%d' % j]) for j in range(38)]
        assert side['conn_prob'] == float(s['conn_prob_1']) == float(r['conn_prob'])
        meta = json.loads((camp / r['sweep_dir'] / 'topo_00000' / 'topology_meta.json').read_text())
        assert meta['simtime_s'] == 2.0
        job = json.loads((camp / r['sweep_dir'] / 'job_args.json').read_text())
        assert job['lib_dir'] == str(camp / 'lib') and job['_resolved_seed_master'] == 31337 + k
        seeds.add(int(r['seed_run']))
        assert r['condition'] == SW.PLATES[int(s['cls'])]
        if s['level'] == 'window':
            w = win[int(s['node'][4:])]
            assert (r['well'], r['source_subregion'], r['source_window_idx']) == (w['well'], w['subregion'], w['window_idx'])
            assert (r['reliability'] != '') == (w['used'] == 'False')
        else:
            assert (r['well'], r['source_subregion'], r['source_window_idx']) == (s['node'][5:], '-1', '-1')
    assert len(seeds) == len(index)
    over = [r for r in want if float(r['params37_7']) > 0.7]
    assert over and all('U_0_sr' in r['outside_reference_box'] for r in over)


def test_the_table_of_the_pages(chain):
    """Every rate recomputed from the rasters and the MEA files, the pairing from
    SBI's two files."""
    c, camp = chain['cohort'], chain['folder'] / 'campaign_replay_one'
    row = {(r['well'], r['subregion'], r['window_idx']): r['row'] for r in rows_of(os.path.join(chain['hier'], 'hier_windows.csv'))}
    members = {(int(r['well']), int(r['rank'])): [int(e) for e in r['member_ids'].split(';')]
               for r in rows_of(chain['bank'] / 'bank' / 'patches.csv')}
    sweep = {r['set_id']: r['sweep_dir'] for r in rows_of(camp / 'replay_index.csv')}
    table = rows_of(camp / 'window_pages' / 'window_pages.csv')
    assert len(table) == len(row)
    for r in table:
        w, s, j = int(r['well']), int(r['subregion']), int(r['window_idx'])
        assert r['window_set'] == 'window:row=' + row[(r['well'], r['subregion'], r['window_idx'])]
        assert r['well_set'] == 'well:well=%d' % w and r['plate'] == WELLS[w][0]
        n = sum(int(np.sum((c.planted[w][e] / c.fs >= 2.0 * j) & (c.planted[w][e] / c.fs < 2.0 * (j + 1)))) for e in members[(w, s)])
        assert float(r['recording_rate_hz']) == pytest.approx(n / 18.0, rel=1e-5)
        for kind in ('window', 'well'):
            assert r[kind + '_status'] == 'ok' and r[kind + '_sweep'] == sweep[r[kind + '_set']]
            with np.load(camp / 'mea' / r[kind + '_sweep'] / 'topo_00000' / 'mea_iter_00000.npz') as z:
                t, ch = z['det_t'], z['det_ch']
            assert float(r[kind + '_rate_hz']) == pytest.approx(np.sum(t < 2.0) / 18.0, rel=1e-5, abs=1e-12)
            assert int(r[kind + '_fired']) == len(set(ch[t < 2.0].tolist()))
        assert (camp / 'window_pages' / r['file']).stat().st_size > 20000


def test_the_statistics_table_of_block_19(chain):
    camp = chain['folder'] / 'campaign_replay_one'
    stats = rows_of(next(iter(camp.glob('replay_figures_*'))) / 'replay_ifr_stats.csv')
    index = rows_of(camp / 'replay_index.csv')
    assert [(r['source'], r['well'], r['unit']) for r in stats] == [
        (r['kind'], r['well'], '%s/iter_00000' % r['sweep_dir']) for r in index]
    assert all(np.isfinite(float(r[k])) for r in stats for k in ('mean_hz', 'q05_hz', 'q50_hz', 'q95_hz', 'max_hz'))
    assert not list(camp.glob('replay_figures_*/fig*'))


def test_the_same_seeds_give_the_same_everything(chain):
    a, b = (chain['folder'] / ('campaign_replay_' + t) for t in ('one', 'two'))
    n = 0
    for p in sorted(a.glob('sweep_*/topo_00000/iter_*.npz')) + sorted(a.glob('mea/sweep_*/topo_00000/mea_iter_*.npz')):
        x, y = np.load(p), np.load(b / p.relative_to(a))
        assert sorted(x.files) == sorted(y.files)
        for k in ('spk_N_t', 'spk_N_i') if p.name.startswith('iter') else ('det_t', 'det_ch', 'det_amp'):
            assert np.array_equal(x[k], y[k]), (p.name, k)
        n += x['spk_N_t'].size if p.name.startswith('iter') else 0
    assert n > 0
    names = ['replay_index.csv'] + [str(p.relative_to(a)) for p in a.glob('window_pages/**/*') if p.is_file()]
    for f in names:
        assert (a / f).read_bytes() == (b / f).read_bytes(), f
    plans = [json.loads((x / 'replay_plan.json').read_text()) for x in (a, b)]
    assert plans[0]['vectors'] == plans[1]['vectors'] and plans[0]['sets'] == plans[1]['sets']


def test_a_killed_run_is_made_again(chain):
    """A run without its sidecar (a job killed between the two writes), made again
    as APPLY_WINDOW_REPLAYS.txt W4 says: the others are skipped, the half-written
    folder is kept under another name, the run is the same, the post job is whole."""
    folder, camp = chain['folder'], chain['folder'] / 'campaign_replay_two'
    n = len(rows_of(camp / 'replay_index.csv'))
    npz = camp / 'sweep_replay_task0002' / 'topo_00000' / 'iter_00000.npz'
    before = {k: np.load(npz)[k] for k in ('spk_N_t', 'spk_N_i')}
    npz.with_suffix('.json').unlink()
    post = dict(REPO_DIR=folder, POST_ENV=camp / 'windows_post.env', SKIP_CONDA=1, ROADMAP_DISABLE=1)
    r = SW.run(['bash', folder / 'submit_windows_post.sh'], timeout=1800, **post)
    assert r.returncode == 1 and 'done: %d of %d planned runs ok' % (n - 1, n) in r.stdout.strip().splitlines()[-1]
    r = SW.run(['bash', folder / 'submit_replay.sh'], timeout=1800, REPO_DIR=folder, LIB_DIR=camp / 'lib', JOBS=2,
               PLAN=camp / 'replay_plan.json', REPLAY_TAG='again', RANGE_FROM=0, RANGE_TO=n, CHUNK=n, SKIP_CONDA=1, ROADMAP_DISABLE=1)
    assert r.returncode == 0, r.stdout[-1500:]
    assert r.stdout.count('done, skipped') == n - 1 and len(list(camp.glob('sweep_replay_task0002.partial-*'))) == 1
    assert all(np.array_equal(np.load(npz)[k], before[k]) for k in before)
    r = SW.run(['bash', folder / 'submit_windows_post.sh'], timeout=1800, **post)
    assert r.returncode == 0 and 'done: %d of %d planned runs ok, %d MEA files, 0 sweep' % (n, n, n) in r.stdout.strip().splitlines()[-1]
