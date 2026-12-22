"""SPEC Block 24: make_window_figures.py, submit_window_figures.sh and
launch_window_figures.sh on a campaign written here (formats of Blocks 15, 16)."""
import csv
import json
import os
import shutil
import sys
import time

import numpy as np
import pytest

import spec_world as SW
from ifr import ifr
from config import IFRConfig, ZoomConfig
from containers import SpikeWindow
from zoom import choose_zooms

PAGES = SW.COMPARE / 'make_window_figures.py'
JOB = SW.COMPARE / 'submit_window_figures.sh'
T = 180.0
# well -> (plate, name, regions -> windows)
WELLS = {2: ('plate1481', 'A3', {0: (0, 1), 2: (3,)}), 7: ('plate2013', 'B1', {1: (0, 5)}), 16: ('plate2816', 'B3', {0: (2,)})}
WINDOWS = [(w, s, j) for w, (_, _, r) in WELLS.items() for s in r for j in r[s]]


def spikes(n, channels, seed):
    rng = np.random.default_rng(seed)
    t = np.sort(np.append(rng.uniform(0.0, T - 0.01, n - n // 3), 90.0 + rng.exponential(0.2, n // 3) % 5.0))
    ch = np.resize(np.arange(channels), n)
    rng.shuffle(ch)
    return t.astype(np.float32), ch


def world(root, change=None):
    """Recorded windows and one run per set, each with its own number of spikes
    and of channels. Returns {(what, key): (t, ch)}."""
    planted = {}
    rec = root / 'recorded'
    rows = []
    for i, (w, s, j) in enumerate(WINDOWS):
        t, ch = spikes(200 + 7 * i, 9 - i % 3, i)
        planted[('recording', (w, s, j))] = (t, ch)
        (rec / ('w%d' % w)).mkdir(parents=True, exist_ok=True)
        f = 'w%d/s%d_win%d.npz' % (w, s, j)
        np.savez(rec / f, det_t=t.astype(np.float64), det_ch=ch.astype(np.int16), duration_s=T, n_electrodes=9,
                 electrodes=np.arange(9), t0_s=T * j)
        rows.append([w, WELLS[w][0], s, j, f, i, WELLS[w][0], WELLS[w][1], '/raw/' + WELLS[w][1], repr(T * j), '1 2', t.size,
                     len(set(ch)), repr(t.size / (9 * T)), repr(1e-7)])
    SW.Cohort._csv(rec / 'recorded_windows_index.csv',
                   ['well', 'condition', 'subregion', 'window_idx', 'file', 'row', 'plate', 'well_name', 'raw_folder', 't0_s',
                    'electrodes', 'n_spikes', 'n_fired', 'rate_hz', 'bank_max_dev'], rows)
    runs = []
    for w in WELLS:                                               # the wells first, as the campaign
        t, ch = spikes(900 + 11 * w, 5 + w % 4, 100 + w)
        planted[('well', w)] = (t, ch)
        runs.append(dict(set_id='well:well=%d' % w, kind='well', well=w, condition=WELLS[w][0], sub=-1, win=-1, t=t, ch=ch))
    for i, (w, s, j) in reversed(list(enumerate(WINDOWS))):       # an order of their own
        t, ch = spikes(400 + 13 * i, 3 + i, 200 + i)
        planted[('window', (w, s, j))] = (t, ch)
        runs.append(dict(set_id='window:row=%d' % i, kind='window', well=w, condition=WELLS[w][0], sub=s, win=j, t=t, ch=ch))
    if change:
        runs = change(runs) or runs
    SW.write_campaign(root / 'camp', runs, T)
    (root / 'ds.json').write_text(json.dumps(dict(json.loads((SW.COMPARE / 'datasets' / 'dup15div35.json').read_text()),
                                                  label='SYNTH')))
    return planted


def pages(root, out, *more):
    r = SW.run([sys.executable, PAGES, '--campaign', root / 'camp', '--recordings', root / 'recorded', '--dataset',
                root / 'ds.json', '--out', out] + list(more))
    p = out / 'window_pages.csv'
    table = list(csv.DictReader(open(p, newline=''))) if p.exists() else None
    return r, table


@pytest.fixture(scope='module')
def done(tmp_path_factory):
    root = tmp_path_factory.mktemp('pages')
    planted = world(root)
    r, table = pages(root, root / 'out', '--workers', '2')
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    return root, planted, r.stdout, table


def test_one_page_per_window_at_its_place(done):
    root, _, text, table = done
    want = {'%s/w%02d_%s_region%d_window%d.png' % (WELLS[w][0], w, WELLS[w][1], s, j) for w, s, j in WINDOWS}
    got = {str(p.relative_to(root / 'out')) for p in (root / 'out').rglob('*.png')}
    assert got == want == {r['file'] for r in table} and len(table) == len(WINDOWS)
    assert all((root / 'out' / f).stat().st_size > 20000 for f in want)
    last = text.strip().splitlines()[-1]
    assert last == '[pages] wrote %d page(s) of %d window(s); 0 with a missing simulation; table %s' % (
        len(want), len(want), root / 'out' / 'window_pages.csv')


def test_the_right_runs_beside_each_window(done):
    """Rates and firing electrodes recomputed from what was planted: every run has
    its own number of spikes, so a wrong pairing cannot give the same table."""
    root, planted, _, table = done
    counts = [len(t) for t, _ in planted.values()]
    assert len(set(counts)) == len(counts)
    for r in table:
        key = (int(r['well']), int(r['subregion']), int(r['window_idx']))
        i = WINDOWS.index(key)
        assert (r['plate'], r['well_name'], float(r['t0_s'])) == (WELLS[key[0]][0], WELLS[key[0]][1], T * key[2])
        assert r['window_set'] == 'window:row=%d' % i and r['well_set'] == 'well:well=%d' % key[0]
        assert r['window_status'] == r['well_status'] == 'ok'
        for name, k in (('recording', key), ('window', key), ('well', key[0])):
            t, ch = planted[(name, k)]
            assert float(r[name + '_rate_hz']) == pytest.approx(t.size / (9 * T), rel=1e-5)     # '%.6g' in the table
            assert int(r[name + '_fired']) == len(set(ch.tolist()))
        # the sweep folders are those of the index
        with open(root / 'camp' / 'replay_index.csv', newline='') as fh:
            of = {x['set_id']: x['sweep_dir'] for x in csv.DictReader(fh)}
        assert r['window_sweep'] == of[r['window_set']] and r['well_sweep'] == of[r['well_set']]
        t, ch = planted[('recording', key)]
        z = choose_zooms(ifr(SpikeWindow(t.astype(float), ch, 9, T), IFRConfig()).rate_hz, 0.01, T, ZoomConfig())
        got = [float(r[k]) for k in ('zoom1_from_s', 'zoom1_to_s', 'zoom2_from_s', 'zoom2_to_s')]
        assert got == pytest.approx([*z.long, *z.short], abs=1e-6) and int(r['zoom_moved']) == z.moved


def test_workers_and_repeats_give_the_same_bytes(done, tmp_path):
    root, _, _, _ = done
    r, _ = pages(root, tmp_path / 'b')
    assert r.returncode == 0
    a = sorted(p for p in (root / 'out').rglob('*') if p.is_file())
    assert [str(p.relative_to(root / 'out')) for p in a] == sorted(
        str(p.relative_to(tmp_path / 'b')) for p in (tmp_path / 'b').rglob('*') if p.is_file())
    for p in a:
        assert p.read_bytes() == (tmp_path / 'b' / p.relative_to(root / 'out')).read_bytes(), p.name


def test_missing_simulations_are_said_and_the_page_is_drawn(tmp_path):
    def change(runs):
        of = {r['set_id']: r for r in runs}
        of['window:row=0']['status'] = 'failed'                   # its run not ok
        of['window:row=1']['mea'] = False                         # no virtual-MEA file
        of['well:well=7']['status'] = 'missing'
        return [r for r in runs if r['set_id'] != 'window:row=5']   # no set of its own
    world(tmp_path, change)
    r, table = pages(tmp_path, tmp_path / 'out')
    assert r.returncode == 1, r.stdout + r.stderr
    of = {(int(x['well']), int(x['subregion']), int(x['window_idx'])): x for x in table}
    a, b, c = of[WINDOWS[0]], of[WINDOWS[1]], of[WINDOWS[5]]
    assert a['window_status'] == 'failed' and a['well_status'] == 'ok' and a['window_rate_hz'] == ''
    assert b['window_status'] not in ('ok', 'failed') and c['window_status'] not in ('ok', 'failed') and c['window_set'] == ''
    n = sum(x['window_status'] != 'ok' or x['well_status'] != 'ok' for x in table)
    assert n == 5                                                 # windows 0, 1, 5 and the two of well 7
    assert '; 5 with a missing simulation;' in r.stdout.strip().splitlines()[-1]
    assert len(list((tmp_path / 'out').rglob('*.png'))) == len(WINDOWS)


@pytest.mark.parametrize('what', ['two runs of a window', 'two runs of a well', 'another plate', 'first look', 'no index',
                                  'no recordings', 'another exporter'])
def test_refused_starts(tmp_path, what):
    def change(runs):
        if what.startswith('two runs'):
            kind = what.split()[-1]
            k = [r for r in runs if r['kind'] == kind][0]
            return runs + [dict(k, set_id=k['set_id'] + 'b')]
        if what == 'another plate':
            runs[0]['condition'] = 'plate2816'
        if what == 'first look':
            return [dict(r, kind='J') for r in runs]
    world(tmp_path, change)
    if what == 'no index':
        (tmp_path / 'camp' / 'replay_index.csv').unlink()
    if what == 'no recordings':
        (tmp_path / 'recorded' / 'recorded_windows_index.csv').unlink()
    if what == 'another exporter':
        p = tmp_path / 'recorded' / 'recorded_windows_index.csv'
        rows = list(csv.reader(open(p, newline='')))
        SW.Cohort._csv(p, rows[0][:5], [r[:5] for r in rows[1:]])
    r, table = pages(tmp_path, tmp_path / 'out')
    assert r.returncode == 2 and table is None and 'Traceback' not in r.stderr, r.stdout + r.stderr[-800:]
    assert not list(tmp_path.glob('out/**/*.png'))


def test_only(done, tmp_path):
    root, _, _, _ = done
    r, table = pages(root, tmp_path / 'o', '--only', 'plate2013')
    assert r.returncode == 0 and table is None                    # the full table's name is not used
    assert {p.parent.name for p in (tmp_path / 'o').rglob('*.png')} == {'plate2013'}


@pytest.mark.parametrize('what', ['truncated MEA file', 'a run of another length'])
def test_one_unreadable_run_and_the_exit_status(tmp_path, what):
    """One run that cannot be used (its MEA file cut short by a killed job; a run
    of 60 s): exit 1 is 'a simulation is missing, every page and the table are
    there', and the last line is the entry's."""
    world(tmp_path)
    sweep = [r['sweep_dir'] for r in csv.DictReader(open(tmp_path / 'camp' / 'replay_index.csv', newline=''))
             if r['set_id'] == 'window:row=2'][0]
    if what.startswith('truncated'):
        f = tmp_path / 'camp' / 'mea' / sweep / 'topo_00000' / 'mea_iter_00000.npz'
        f.write_bytes(f.read_bytes()[:700])
    else:
        f = tmp_path / 'camp' / sweep / 'topo_00000' / 'topology_meta.json'
        f.write_text(json.dumps({'Nn': 5, 'simtime_s': 60.0}))
    r, table = pages(tmp_path, tmp_path / 'out')
    said = bool(r.stdout.strip()) and r.stdout.strip().splitlines()[-1].startswith('[pages] wrote')
    if r.returncode in (0, 1) and (table is None or not said):
        pytest.xfail('finding F2: exit %d with %d of %d pages, no table and no last line'
                     % (r.returncode, len(list((tmp_path / 'out').rglob('*.png'))), len(WINDOWS)))


# ------------------------------------------------------------------- the job ---

@pytest.fixture()
def fake_repo(tmp_path):
    """REPO_DIR with programs that note their arguments and exit as told."""
    repo = tmp_path / 'repo'
    repo.mkdir()
    code = ('import json, os, sys\nopen(os.environ["STUB_RUNS"], "a").write(json.dumps([%r] + sys.argv[1:]) + "\\n")\n'
            'rc = int(os.environ.get(%r, "0"))\n'
            'if %r == "export" and rc < 2:\n    o = sys.argv[sys.argv.index("--out") + 1]\n    os.makedirs(o, exist_ok=True)\n'
            '    open(os.path.join(o, "recorded_windows_index.csv"), "w").write("well\\n")\nsys.exit(rc)\n')
    (repo / 'export_region_windows.py').write_text(code % ('export', 'RC_EXPORT', 'export'))
    (repo / 'make_window_figures.py').write_text(code % ('pages', 'RC_PAGES', 'pages'))
    (tmp_path / 'camp').mkdir()
    (tmp_path / 'camp' / 'replay_index.csv').write_text('set_id\n')
    (tmp_path / 'ds.json').write_text('{}')

    def go(**over):
        log = tmp_path / 'runs.txt'
        if log.exists():
            log.unlink()
        kw = dict(REPO_DIR=repo, CAMPAIGN=tmp_path / 'camp', DATASET=tmp_path / 'ds.json', SKIP_CONDA=1, STUB_RUNS=log, WORKERS=3)
        kw.update(over)
        r = SW.run(['bash', JOB], **{k: v for k, v in kw.items() if v is not None})
        return r, [json.loads(x) for x in log.read_text().splitlines()] if log.exists() else []
    return go, tmp_path


def test_the_job_exports_then_draws(fake_repo):
    go, root = fake_repo
    camp = root / 'camp'
    r, calls = go()
    assert r.returncode == 0 and [c[0] for c in calls] == ['export', 'pages'], r.stderr
    e, p = calls
    assert SW.opt(e, '--dataset') == SW.opt(p, '--dataset') == str(root / 'ds.json')
    assert SW.opt(e, '--out') == SW.opt(p, '--recordings') == str(camp / 'recorded_windows')
    assert SW.opt(p, '--campaign') == str(camp) and SW.opt(p, '--out') == str(camp / 'window_pages')
    assert SW.opt(e, '--workers') == SW.opt(p, '--workers') == '3'
    assert r.stdout.strip().splitlines()[-1] == '[pages-job] export exit 0, pages exit 0, pages in %s' % (camp / 'window_pages')
    r, calls = go()                                               # RECORDINGS holds an index now
    assert r.returncode == 0 and [c[0] for c in calls] == ['pages']
    r, calls = go(OUT=root / 'elsewhere', RECORDINGS=root / 'other')
    assert SW.opt(calls[0], '--out') == str(root / 'other') and SW.opt(calls[1], '--out') == str(root / 'elsewhere')


@pytest.mark.parametrize('a,b,drawn', [(0, 0, True), (1, 0, True), (0, 1, True), (2, None, False), (0, 2, True)])
def test_the_job_reports_both_exits(fake_repo, a, b, drawn):
    go, _ = fake_repo
    r, calls = go(RC_EXPORT=a, RC_PAGES=b)
    assert (len(calls) == 2) == drawn
    last = r.stdout.strip().splitlines()[-1]
    assert last.startswith('[pages-job] export exit %d, pages exit %s' % (a, '' if b is None else b))
    assert (r.returncode == 0) == (a == 0 and b == 0)


def test_dry_run_and_refused_starts_of_the_job(fake_repo):
    go, root = fake_repo
    r, calls = go(DRYRUN=1)
    assert r.returncode == 0 and calls == []
    for kw in (dict(CAMPAIGN=None), dict(REPO_DIR=None), dict(DATASET=root / 'none.json'), dict(WORKERS='x'), dict(CAMPAIGN=root)):
        r, calls = go(**kw)
        assert r.returncode == 2 and calls == [], kw


def test_the_activation_cannot_change_the_job(fake_repo, tmp_path):
    """Block 14's check: an environment whose activation overwrites the job's
    variables leaves it as it was; python comes from CONDA_PREFIX."""
    go, root = fake_repo
    base = tmp_path / 'conda'
    (base / 'etc' / 'profile.d').mkdir(parents=True)
    (base / 'envs' / 'bin').mkdir(parents=True)
    os.symlink(sys.executable, base / 'envs' / 'bin' / 'python')
    (base / 'etc' / 'profile.d' / 'conda.sh').write_text(
        'conda() { if [ "$1" = activate ]; then export CONDA_PREFIX=%s/envs CAMPAIGN=/x REPO_DIR=/x OUT=/x RECORDINGS=/x '
        'WORKERS=0 DATASET=/x BUILD=1 HOST=h; else echo %s; fi; }\n' % (base, base))
    b = tmp_path / 'bin'
    b.mkdir()
    for name, text in (('conda', '#!/bin/bash\necho %s\n' % base), ('python3', '#!/bin/bash\necho wrong python >&2; exit 9\n')):
        (b / name).write_text(text)
        (b / name).chmod(0o755)
    env = {'PATH': '%s:%s' % (b, os.environ['PATH']), 'SKIP_CONDA': '0', 'BASH_FUNC_module%%': '() { :; }'}
    r, calls = go(**env)
    assert r.returncode == 0, r.stdout + r.stderr
    assert [c[0] for c in calls] == ['export', 'pages'] and SW.opt(calls[1], '--campaign') == str(root / 'camp')


def test_a_second_run_after_a_refused_well(tmp_path):
    """A well refused by the export is missing from the pages for good: what does
    the job say when it is run again (the way to redraw the pages)?"""
    from test_spec_block24_region_export import build, each
    c = build(tmp_path / 'c')
    p = tmp_path / 'c' / 'regions' / 'windows.csv'
    rows = list(csv.DictReader(open(p, newline='')))
    each({'well': 2, 'window_idx': 0}, mbar=lambda x: repr(float(x) * 1.01))(rows)
    SW.Cohort._csv(p, list(rows[0]), [list(r.values()) for r in rows])
    runs = [dict(set_id='well:well=%d' % w, kind='well', well=w, condition=c.wells[w][0], sub=-1, win=-1, t=[0.5, 1.0], ch=[0, 3])
            for w in (1, 2, 3)]
    runs += [dict(set_id='window:row=%d' % i, kind='window', well=w, condition=c.wells[w][0], sub=s, win=j, t=[0.5], ch=[1])
             for i, (w, s, j) in enumerate(c.kept)]
    SW.write_campaign(tmp_path / 'camp', runs, 2.0)
    kw = dict(REPO_DIR=SW.COMPARE, CAMPAIGN=tmp_path / 'camp', DATASET=c.dataset(), SKIP_CONDA=1, WORKERS=2)
    first = SW.run(['bash', JOB], **kw)
    assert first.returncode == 1 and 'export exit 1, pages exit 0' in first.stdout.strip().splitlines()[-1], first.stdout[-800:]
    n = len(list((tmp_path / 'camp' / 'window_pages').rglob('*.png')))
    assert n == sum(w != 2 for w, _, _ in c.kept) < len(c.kept)
    again = SW.run(['bash', JOB], **kw)
    if again.returncode == 0 and 'refused' not in again.stdout.lower():
        pytest.xfail('finding F1: second run: exit 0, "%s" with %d of %d windows drawn'
                     % (again.stdout.strip().splitlines()[-1][:49], n, len(c.kept)))
    assert again.returncode != 0 or 'refused' in again.stdout.lower()


def test_the_job_after_an_interrupted_export(tmp_path):
    """An export killed by the walltime leaves well folders and no index: "exports
    the windows when RECORDINGS holds no index, then draws"."""
    from test_spec_block24_region_export import build
    c = build(tmp_path / 'c')
    SW.write_campaign(tmp_path / 'camp', [dict(set_id='well:well=1', kind='well', well=1, condition='plate1481', sub=-1, win=-1,
                                               t=[0.5], ch=[0])], 2.0)
    (tmp_path / 'camp' / 'recorded_windows' / 'w1').mkdir(parents=True)
    r = SW.run(['bash', JOB], REPO_DIR=SW.COMPARE, CAMPAIGN=tmp_path / 'camp', DATASET=c.dataset(), SKIP_CONDA=1, WORKERS=2)
    if r.returncode == 2 and 'not empty' in r.stdout:
        pytest.xfail('finding F8: exit 2, "%s"' % [x for x in r.stdout.splitlines() if 'not empty' in x][0][-60:])
    assert len(list((tmp_path / 'camp' / 'window_pages').rglob('*.png'))) == len(c.kept)


def test_every_well_refused(tmp_path):
    """No window written: nothing is drawn, so the job does not end as a success."""
    from test_spec_block24_region_export import build
    c = build(tmp_path / 'c')
    shutil.rmtree(c.raw_root)
    c.raw_root.mkdir()
    SW.write_campaign(tmp_path / 'camp', [dict(set_id='well:well=1', kind='well', well=1, condition='plate1481', sub=-1, win=-1,
                                               t=[0.5], ch=[0])], 2.0)
    kw = dict(REPO_DIR=SW.COMPARE, CAMPAIGN=tmp_path / 'camp', DATASET=c.dataset(), SKIP_CONDA=1, WORKERS=2)
    first, again = (SW.run(['bash', JOB], **kw) for _ in range(2))
    assert first.returncode != 0
    if again.returncode == 0:
        pytest.xfail('finding F1: every well refused, second run: exit 0, "%s"' % again.stdout.strip().splitlines()[-1][:49])


# --------------------------------------------------------------- the launcher ---

@pytest.fixture()
def pending(tmp_path, stubs):
    """A campaign as launch_window_replays.sh leaves it: a PROVENANCE file, no index."""
    camp = tmp_path / 'camp'
    camp.mkdir()
    old, new = camp / 'PROVENANCE_20261222T100000Z-aa.txt', camp / 'PROVENANCE_20261222T090000Z-bb.txt'
    old.write_text('jobs           : 1.pbsserver 2[].pbsserver 3.pbsserver\n')
    new.write_text('tag            : x\njobs           : 11.pbsserver 12[].pbsserver 13.pbsserver\nwells range    : 0:3\n')
    now = time.time()
    os.utime(old, (now - 900, now - 900))                          # the newest file, not the last name
    log = tmp_path / 'qsub.log'

    def go(**over):
        kw = SW.with_stubs(stubs, log, CAMPAIGN=camp)
        kw.update(over)
        return SW.run(['bash', SW.COMPARE / 'launch_window_figures.sh'], cwd=tmp_path, **kw), SW.qsub_calls(log)
    return go, camp, tmp_path


def test_it_waits_for_the_last_job_of_the_newest_provenance(pending):
    go, camp, _ = pending
    r, calls = go(STUB_QUEUE='3.pbsserver 13.pbsserver')
    assert r.returncode == 0 and len(calls) == 1, r.stderr
    c = calls[0]
    assert SW.opt(c, '-W') == 'depend=afterany:13.pbsserver' and SW.opt(c, '-N') == 'window_pages'
    v = SW.job_vars(c)
    assert v['CAMPAIGN'] == str(camp) and v['REPO_DIR'] == str(SW.COMPARE)
    assert v['DATASET'] == str(SW.COMPARE / 'datasets' / 'dup15div35.json')
    assert v['RECORDINGS'] == str(camp / 'recorded_windows') and v['OUT'] == str(camp / 'window_pages')
    assert SW.opt(c, '-l').startswith('select=1:ncpus=%s:' % v['WORKERS']) and c[-1] == str(JOB)


def test_it_does_not_wait_when_the_runs_are_read_back(pending):
    go, camp, _ = pending
    (camp / 'replay_index.csv').write_text('set_id\n')
    r, calls = go()
    assert r.returncode == 0 and '-W' not in calls[0]


def test_nothing_to_wait_for_and_no_index(pending):
    go, _, _ = pending
    r, calls = go()
    assert r.returncode != 0 and calls == []


def test_settings_of_the_launcher(pending):
    go, camp, root = pending
    r, calls = go(AFTER='99.pbsserver', QUEUE='cpu', NCPUS=8)
    assert r.returncode == 0 and SW.opt(calls[0], '-W') == 'depend=afterany:99.pbsserver' and SW.opt(calls[0], '-q') == 'cpu'
    n = len(calls)
    r, calls = go(DRYRUN=1, AFTER='99.pbsserver')
    assert r.returncode == 0 and len(calls) == n and 'depend=afterany:99.pbsserver' in r.stdout
    for kw, rc in ((dict(CAMPAIGN=root / 'none'), 2), (dict(DATASET=root / 'none.json'), 2), (dict(OUT='/a,b', AFTER='9'), 4),
                   (dict(OUT='/a b', AFTER='9'), 4), (dict(NCPUS=0, AFTER='9'), 4), (dict(AFTER='9', STUB_FAIL_CALLS=n + 1), 4)):
        r, _ = go(**kw)
        assert r.returncode == rc, (kw, r.stdout, r.stderr)


def test_bytes():
    names = ['ifr.py', 'containers.py', 'config.py', 'zoom.py', 'dataset.py', 'export_region_windows.py', 'page_plotting.py',
             'make_window_figures.py', 'submit_window_figures.sh', 'launch_window_figures.sh', 'smoke_runner.py',
             'smoke_test_region_export.py', 'smoke_test_window_pages.py', 'datasets/dup15div35.json']
    for f in names:
        b = (SW.COMPARE / f).read_bytes()
        assert b'\r' not in b and max(b) < 128, f
        if f.endswith('.sh'):
            assert SW.run(['bash', '-n', SW.COMPARE / f]).returncode == 0
