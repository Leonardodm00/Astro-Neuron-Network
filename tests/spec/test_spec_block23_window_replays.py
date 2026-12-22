"""SPEC Block 23: the range job of submit_replay.sh and launch_window_replays.sh,
under a stub of PBS that keeps every submission and refuses what PBS refuses."""
import hashlib
import json
import math
import re
import shutil
import sys

import numpy as np
import pytest

import spec_world as SW

JOB = SW.LCD / 'submit_replay.sh'
MEA = '--n_side 3 --pitch 60 --edge 25 --fs 10110.09'           # the DUP15HD preset (Block 19)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ------------------------------------------------------------------ the job ---

@pytest.fixture()
def fake_job(tmp_path):
    """REPO_DIR with a driver that only notes its arguments."""
    repo = tmp_path / 'repo'
    repo.mkdir()
    (repo / 'replay_sets.py').write_text(
        'import json, os, sys\n'
        'open(os.environ["STUB_RUNS"], "a").write(json.dumps(sys.argv[1:]) + "\\n")\n'
        'sys.exit(int(os.environ.get("STUB_RC_" + sys.argv[1].upper(), "0")))\n')
    lib = tmp_path / 'lib'
    lib.mkdir()
    (lib / 'HPC_main_sweep.py').write_text('def _apply_freeze(x):\n    pass\n')
    (tmp_path / 'plan.json').write_text('{}')

    def go(**over):
        log = tmp_path / 'runs.txt'
        if log.exists():
            log.unlink()
        kw = dict(REPO_DIR=repo, LIB_DIR=lib, PLAN=tmp_path / 'plan.json', JOBS=2, SKIP_CONDA=1, STUB_RUNS=log)
        kw.update(over)
        r = SW.run(['bash', JOB], **{k: v for k, v in kw.items() if v is not None})
        calls = [json.loads(x) for x in log.read_text().splitlines()] if log.exists() else []
        return r, calls
    return go


def test_chunks_cover_the_range_once():
    """Hand arithmetic of the entry, for every size: n vectors in ceil(n / p)
    tasks of ceil(n / tasks): never an empty task (checked before the script)."""
    for n in range(1, 400):
        for p in (1, 2, 3, 7, 16, 48, 96):
            tasks = -(-n // p)
            c = -(-n // tasks)
            parts = [range(i * c, min((i + 1) * c, n)) for i in range(tasks)]
            assert sum(map(len, parts)) == n and all(parts) and c <= p
    assert (-(-276 // 48), -(-276 // 6)) == (6, 46)


@pytest.mark.parametrize('lo,hi,chunk', [(16, 292, 46), (0, 16, 16), (3, 10, 3), (0, 1, 1), (5, 105, 34)])
def test_tasks_of_the_job(fake_job, lo, hi, chunk):
    seen = []
    n = -(-(hi - lo) // chunk)
    for i in range(n):
        r, calls = fake_job(RANGE_FROM=lo, RANGE_TO=hi, CHUNK=chunk, PBS_ARRAY_INDEX=i)
        assert r.returncode == 0, r.stderr
        assert len(calls) == 1 and calls[0][0] == 'run' and '--all' not in calls[0]        # no verify
        a, b = map(int, SW.opt(calls[0], '--range').split(':'))
        seen += list(range(a, b))
        assert SW.opt(calls[0], '--jobs') == '2'
    assert seen == list(range(lo, hi))
    r, calls = fake_job(RANGE_FROM=lo, RANGE_TO=hi, CHUNK=chunk, PBS_ARRAY_INDEX=n)         # one task too many
    assert r.returncode != 0 and calls == []


def test_task_zero_when_the_index_is_unset(fake_job):
    r, calls = fake_job(RANGE_FROM=4, RANGE_TO=9, CHUNK=5)
    assert r.returncode == 0 and SW.opt(calls[0], '--range') == '4:9'


@pytest.mark.parametrize('rc', [0, 1, 7])
def test_exit_status_of_a_range_job_is_the_runs(fake_job, rc):
    r, calls = fake_job(RANGE_FROM=0, RANGE_TO=4, CHUNK=4, STUB_RC_RUN=rc, STUB_RC_VERIFY=5)
    assert r.returncode == rc and [c[0] for c in calls] == ['run']


def test_without_a_range_it_is_as_before(fake_job):
    r, calls = fake_job(STUB_RC_RUN=1, STUB_RC_VERIFY=5)
    assert [c[0] for c in calls] == ['run', 'verify'] and '--all' in calls[0] and r.returncode == 5


@pytest.mark.parametrize('kw', [dict(RANGE_FROM=0), dict(RANGE_TO=4), dict(CHUNK=2), dict(RANGE_FROM=0, RANGE_TO=4),
                                dict(RANGE_TO=4, CHUNK=2), dict(RANGE_FROM=0, RANGE_TO=4, CHUNK=0),
                                dict(RANGE_FROM=4, RANGE_TO=4, CHUNK=2), dict(RANGE_FROM=0, RANGE_TO=4, CHUNK='x'),
                                dict(RANGE_FROM=-1, RANGE_TO=4, CHUNK=2)])
def test_all_three_or_none(fake_job, kw):
    r, calls = fake_job(**kw)
    assert r.returncode != 0 and calls == [], (kw, r.stdout)


# ------------------------------------------------------------- the launcher ---

class Launch:
    def __init__(self, clone, stubs, tmp, registry, windows=None):
        self.dir = clone / 'hpc' / 'Phenomenological_finalv1' / 'LindaColloDUP'
        self.root, self.stubs, self.tmp = self.dir.parent, stubs, tmp
        self.log = tmp / 'qsub.log'
        win = SW.grid_of_windows() if windows is None else windows
        self.hier = SW.Hierarchy(registry, win, outside=set(range(3, 3 + 9 * 29, 9)) if windows is None else ())
        self.hier.write(tmp / 'hier')
        self.tree = tmp / 'ANN'
        self.tree.mkdir()
        self.camp = self.dir / 'campaign_replay_dup15div35_hier'

    def __call__(self, **over):
        kw = SW.with_stubs(self.stubs, self.log, HIER_DIR=self.tmp / 'hier', SEED_SCAN_TREE=self.tree)
        kw.update(over)
        return SW.run(['bash', self.dir / 'launch_window_replays.sh'], cwd=self.tmp, **kw)

    def calls(self):
        return SW.qsub_calls(self.log)

    def ledger(self):
        p = self.dir / 'artifacts' / 'seed_ledger.tsv'
        return [x for x in p.read_text().splitlines() if x and not x.startswith('#')] if p.exists() else []

    def files(self):
        return {str(p.relative_to(self.root)): sha(p) for p in self.root.rglob('*')
                if p.is_file() and 'campaign_replay_' not in str(p) and 'artifacts' not in p.parts}


@pytest.fixture()
def launch(clone, stubs, tmp_path, registry):
    return Launch(clone, stubs, tmp_path, registry)


def test_dry_run(launch):
    own = launch.dir / 'HPC_main_sweep.py'
    own.write_text('raise SystemExit("the folder\'s own copy was read")\n')      # neither read nor changed
    before = launch.files()
    r = launch(DRYRUN=1)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert launch.calls() == [] and not launch.camp.exists()
    assert launch.files() == before
    assert not list(launch.dir.glob('.window_replays*'))
    assert len([x for x in r.stdout.splitlines() if '[dry run] qsub' in x]) == 3
    # what APPLY_WINDOW_REPLAYS.txt W1 tells the author to expect
    for line in ("code            : campaign n02's (4 of 4 sha256 equal)", '(292 rows; sha256 ',
                 '[replay] runs           : 292 vectors x 1 seeds = 292 (one topology per vector)',
                 "[replay] outside the reference campaign's own box, run as given: 29 set(s) U_0_sr 29",
                 '[replay] range well=0:16', '[replay] range window=16:292', '276 sets in 6 task(s) of up to 46;'):
        assert line in r.stdout, line
    led = launch.ledger()
    assert len([x for x in led if 'DRYRUN-not-submitted' in x]) == 1
    assert re.search(r'\t292\t', led[-1]), led[-1]


def test_launch(launch, lib):
    r = launch()
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    first, rest, post = launch.calls()
    vf, vr, vp = map(SW.job_vars, (first, rest, post))

    # the order, the names, the resources (the entry's defaults)
    assert [SW.opt(c, '-N') for c in (first, rest, post)] == ['wr_wells', 'wr_windows', 'wr_post']
    assert all(SW.opt(c, '-q') == 'intel' for c in (first, rest, post))
    for c, n, m, t in ((first, 16, '64gb', '04:00:00'), (rest, 48, '180gb', '04:00:00'), (post, 24, '96gb', '02:00:00')):
        assert SW.opt(c, '-l') == 'select=1:ncpus=%d:mem=%s,walltime=%s' % (n, m, t)
    assert '-J' not in first and '-J' not in post and SW.opt(rest, '-J') == '0-5'

    # the dependencies: windows after the start of the wells' job, post after the end of both
    assert '-W' not in first
    assert SW.opt(rest, '-W') == 'depend=after:7001.pbsserver'
    assert SW.opt(post, '-W') == 'depend=afterany:7001.pbsserver:7002[].pbsserver'

    # the ranges
    assert (vf['RANGE_FROM'], vf['RANGE_TO'], vf['CHUNK'], vf['JOBS']) == ('0', '16', '16', '16')
    assert (vr['RANGE_FROM'], vr['RANGE_TO'], vr['CHUNK'], vr['JOBS']) == ('16', '292', '46', '48')
    assert first[-1].endswith('submit_replay.sh') and rest[-1] == first[-1] and post[-1].endswith('submit_windows_post.sh')
    assert all(v['ROADMAP_DISABLE'] == '1' for v in (vf, vr, vp))

    # the code copy: n02's four files, and what the patchers give by hand
    copy = launch.camp / 'lib'
    assert {f: sha(copy / f) for f in SW.N02_SHA} == SW.N02_SHA
    assert all(sha(copy / f) == sha(lib / f) for f in SW.PIPELINE)
    assert vf['LIB_DIR'] == vr['LIB_DIR'] == str(copy)

    # the plan the jobs read
    plan = json.loads((launch.camp / 'replay_plan.json').read_text())
    assert vf['PLAN'] == vr['PLAN'] == str(launch.camp / 'replay_plan.json')
    assert plan['lib_dir'] == str(copy) and len(plan['vectors']) == 292
    assert plan['config']['simtime'] == 180.0 and plan['config']['c_max'] == 350.0
    assert (plan['config']['mode'], plan['config']['density'], plan['config']['n_topologies']) == ('Neuronal', 1300.0, 1)
    base = plan['seed_base']
    assert [v['seed_master'] for v in plan['vectors']] == list(range(base, base + 292))
    led = launch.ledger()
    assert len(led) == 1 and '\t%d\t292\t' % base in led[0] and 'DRYRUN' not in led[0]

    # Block 19's settings file: its eight keys, each once
    text = (launch.camp / 'windows_post.env').read_text().splitlines()
    keys = dict(x.split('=', 1) for x in text)
    assert sorted(keys) == sorted(['PLAN', 'CAMPAIGN', 'CONDA_ENV', 'POST_NCPUS', 'RECORDINGS', 'MEA_ARGS', 'FIG_ARGS',
                                   'MEA_DIR']) and len(text) == 8
    assert keys['MEA_ARGS'] == MEA and keys['FIG_ARGS'] == '--no_fig_a --no_fig_b' and keys['POST_NCPUS'] == '24'
    assert keys['MEA_DIR'] == str(launch.camp / 'mea') and vp['POST_ENV'] == str(launch.camp / 'windows_post.env')

    # the provenance: the code copy, the scripts, the two input files; one line to stop all
    prov = list(launch.camp.glob('PROVENANCE_*.txt'))
    assert len(prov) == 1
    text = prov[0].read_text()
    want = ([copy / f for f in SW.PIPELINE] + [launch.tmp / 'hier' / f for f in ('hier_parameter_sets.csv', 'hier_windows.csv')]
            + [launch.dir / f for f in ('launch_window_replays.sh', 'replay_sets.py', 'submit_replay.sh',
                                        'submit_windows_post.sh')])
    assert all(sha(p) in text for p in want)
    assert 'stop all: qdel 7001.pbsserver 7002[].pbsserver 7003.pbsserver' in r.stdout.splitlines()[-1]
    assert not list(launch.dir.glob('.window_replays*'))

    # the same tag again: refused, nothing submitted, nothing changed
    kept = sha(launch.camp / 'replay_plan.json')
    r = launch()
    assert r.returncode == 4 and len(launch.calls()) == 3 and sha(launch.camp / 'replay_plan.json') == kept


def test_qsub_refuses_the_dependency(launch):
    r = launch(STUB_REFUSE_AFTER=1)
    assert r.returncode == 0, r.stderr
    c = launch.calls()
    assert [SW.opt(x, '-N') for x in c] == ['wr_wells', 'wr_windows', 'wr_windows', 'wr_post']
    assert '-W' not in c[2] and SW.opt(c[2], '-J') == '0-5' and SW.job_vars(c[1]) == SW.job_vars(c[2])
    assert SW.opt(c[3], '-W') == 'depend=afterany:7001.pbsserver:7003[].pbsserver'
    assert 'WARNING' in r.stderr


@pytest.mark.parametrize('fail,n', [('1', 1), ('2,3', 3), ('3', 3)])
def test_a_failed_submission_is_exit_4(launch, fail, n):
    r = launch(STUB_FAIL_CALLS=fail)
    assert r.returncode == 4 and len(launch.calls()) == n, r.stderr
    if n > 1:                                                         # what is queued already is named
        assert '7001.pbsserver' in r.stdout + r.stderr


def test_the_provenance_of_a_launch_whose_last_submission_failed(launch):
    """wr_post refused by qsub: the two jobs of the runs are queued and go on."""
    r = launch(STUB_FAIL_CALLS='3')
    assert r.returncode == 4 and (launch.camp / 'replay_plan.json').exists()
    if not list(launch.camp.glob('PROVENANCE_*.txt')):
        pytest.xfail('finding F10: the runs are queued and the campaign has no PROVENANCE file')


def test_another_code_refuses(launch):
    p = launch.root / 'ASD_fun_BD_cpp.py'
    p.write_text(p.read_text() + '\n')
    r = launch()
    assert r.returncode == 4 and launch.calls() == [] and not launch.camp.exists()
    assert 'ASD_fun_BD_cpp.py' in r.stderr
    r = launch(ALLOW_OTHER_CODE=1)
    assert r.returncode == 0 and len(launch.calls()) == 3
    prov = next(iter(launch.camp.glob('PROVENANCE_*.txt'))).read_text()
    assert 'NOT' in prov and sha(launch.camp / 'lib' / 'ASD_fun_BD_cpp.py') == sha(p)


def test_sizes(clone, stubs, tmp_path, registry):
    """ceil(N / (WIN_NCPUS ROUNDS)) tasks; one task: no array (PBS wants X < Y)."""
    win = [(w, s, j, 0, True) for w in (1, 2) for s in (0, 1) for j in range(3)]          # 12 windows, 2 wells
    launch = Launch(clone, stubs, tmp_path, registry, win)
    for k, (kw, tasks, chunk) in enumerate([(dict(WIN_NCPUS=5), 3, 4), (dict(WIN_NCPUS=5, ROUNDS=2), 2, 6),
                                            (dict(WIN_NCPUS=12), 1, 12), (dict(WIN_NCPUS=1), 12, 1)]):
        n = len(launch.calls())
        r = launch(TAG='s%d' % k, WELL_NCPUS=2, **kw)
        assert r.returncode == 0, r.stderr
        c = launch.calls()[n + 1]
        v = SW.job_vars(c)
        assert (v['RANGE_FROM'], v['RANGE_TO'], v['CHUNK']) == ('2', '14', str(chunk)), kw
        if tasks == 1:
            assert '-J' not in c
        else:
            assert SW.opt(c, '-J') == '0-%d' % (tasks - 1)
    bases = [json.loads((launch.dir / ('campaign_replay_s%d' % k) / 'replay_plan.json').read_text())['seed_base']
             for k in range(4)]
    spans = sorted(bases)
    assert all(b - a >= 14 for a, b in zip(spans, spans[1:]))                              # Block 7: disjoint


def test_refused_starts(launch, tmp_path):
    def code(**kw):
        n = len(launch.calls())
        r = launch(**kw)
        assert len(launch.calls()) == n and not launch.camp.exists(), kw
        assert not list(launch.dir.glob('.window_replays*'))
        return r.returncode
    assert code(HIER_DIR=tmp_path / 'nowhere') == 2                                        # a missing file
    assert code(WIN_NCPUS=0) == 4 and code(TAG='a b') == 4 and code(LEVELS='well') == 4
    assert code(LEVELS='well,plate') == 4                                                  # the plan refuses
    assert code(SEED_SCAN_TREE=tmp_path / 'no_tree') == 5                                  # the seed guard
    # no usable python: a python3 that cannot import brian2
    bad = tmp_path / 'badpy'
    bad.mkdir()
    (bad / 'python3').write_text('#!/bin/sh\nexit 1\n')
    (bad / 'python3').chmod(0o755)
    assert code(PATH='%s:%s' % (bad, launch.stubs) + ':/usr/bin:/bin') == 2
    shutil.rmtree(launch.dir / 'artifacts', ignore_errors=True)
    (launch.root / 'synapse_pdist.csv').unlink()
    assert code() == 2


def test_bytes():
    for f in ('launch_window_replays.sh', 'submit_replay.sh', 'replay_sets.py', 'smoke_test_window_replays.py',
              'APPLY_WINDOW_REPLAYS.txt'):
        b = (SW.LCD / f).read_bytes()
        assert b'\r' not in b and max(b) < 128, f
    for f in ('launch_window_replays.sh', 'submit_replay.sh'):
        assert SW.run(['bash', '-n', SW.LCD / f]).returncode == 0
