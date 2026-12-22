"""SPEC Block 23 and Block 15 amendment 5: the points settled by amendment 1
(2026-12-22) and what they touch. The rows of the sets file (F3), the provenance
of a launch whose last submission is refused (F10), more than one run seed per
set (step 0 and the number of tasks), and the hand-over of the provenance file to
launch_window_figures.sh (Block 24, S3). Written from the amended text.

New file rather than an edit of test_spec_block23_window_replays.py: the tests of
the earlier run stay byte for byte. One of them, test_dry_run, expects the count
of the text before amendment 1; test_the_dry_run_counts_the_file below replaces it.
Pure ASCII, LF line endings.
"""
import hashlib
import json
import re
import sys

import pytest

import spec_world as SW
from test_spec_block15_hier_sets import look_file
from test_spec_block23_window_replays import Launch, launch  # noqa: F401  (a fixture)

DRIVER = SW.LCD / 'replay_sets.py'
PAGES = SW.COMPARE / 'launch_window_figures.sh'
# 2 wells x 2 regions x 3 windows; one window not used: 12 + 4 + 2 = 18 rows
WIN = [(w, s, j, 0 if w == 1 else 1, (w, s, j) != (1, 0, 2)) for w in (1, 3) for s in (0, 1) for j in range(3)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def plan(sets, lib, out, *more):
    r = SW.run([sys.executable, '-W', 'ignore', DRIVER, 'plan', '--sets', sets, '--lib_dir', lib, '--out', out,
                '--tag', 't', '--seed_base', '100'] + list(more))
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    return json.loads((out / 'replay_plan.json').read_text()), r.stdout


# ------------------------------------------------- F3: rows, vectors, ranges ---

@pytest.mark.parametrize('levels,ranges', [
    (None, [('window', 0, 12), ('region', 12, 16), ('well', 16, 18)]),         # SBI's file order
    ('well', [('well', 0, 2)]),
    ('window', [('window', 0, 12)]),
    ('well,window', [('well', 0, 2), ('window', 2, 14)]),
    ('region,well,window', [('region', 0, 4), ('well', 4, 6), ('window', 6, 18)]),
])
def test_rows_of_the_file_and_vectors_of_the_plan(registry, lib, tmp_path, levels, ranges):
    """n_rows_file and the summary's rows are the file's whatever --levels keeps; the
    vectors are said "one per set"; one range line per level, in the plan's order."""
    sets = SW.Hierarchy(registry, WIN, seed=11).write(tmp_path / 'h')
    n_file = len(sets.read_text().splitlines()) - 1
    assert n_file == 18
    p, text = plan(sets, lib, tmp_path / 'c', *([] if levels is None else ['--levels', levels]))
    n = ranges[-1][2]
    assert p['n_rows_file'] == n_file and len(p['vectors']) == len(p['sets']) == n
    lines = text.splitlines()
    head = [x for x in lines if x.startswith('[replay] sets file')]
    assert len(head) == 1 and head[0].endswith('(%d rows; sha256 %s)' % (n_file, sha(sets)[:12]))
    said = [x for x in lines if re.match(r'^\[replay\] (distinct )?vectors\s*:', x)]
    assert len(said) == 1 and re.match(r'^\[replay\] vectors\s*: %d \(one per set\)$' % n, said[0]), said
    assert [x for x in lines if x.startswith('[replay] range ')] == ['[replay] range %s=%d:%d' % r for r in ranges]
    assert p['level_ranges'] == {k: [a, b] for k, a, b in ranges}
    for k, a, b in ranges:                                                    # the interval holds that level's sets, no other
        assert {s['kind'] for s in p['sets'] if a <= s['vector_idx'] < b} == {k}


def test_a_first_look_plan_says_distinct_vectors(registry, lib, tmp_path):
    sets = look_file(tmp_path / 'look.csv', registry)                          # 6 rows, two of them one vector
    p, text = plan(sets, lib, tmp_path / 'c')
    assert p['n_rows_file'] == 6 and len(p['vectors']) == 5
    assert re.search(r'^\[replay\] distinct vectors: 5$', text, re.M) and 'one per set' not in text


def test_levels_interleaved_in_the_file(registry, lib, tmp_path):
    """The entry orders by level, then by file order; SBI writes level after level,
    but nothing in the contract says so. Rows are dealt out one level after another."""
    h = SW.Hierarchy(registry, WIN, seed=12)
    by = {k: [s for s in h.sets if s['level'] == k] for k in ('well', 'window', 'region')}
    order = []
    while any(by.values()):
        for k in ('well', 'window', 'region'):
            if by[k]:
                order.append(by[k].pop(0))
    h.sets = order
    p, _ = plan(h.write(tmp_path / 'h'), lib, tmp_path / 'c')
    want = [s['set_id'] for k in ('well', 'window', 'region') for s in order if s['level'] == k]
    assert [v['set_ids'][0] for v in p['vectors']] == want
    assert p['level_ranges'] == {'well': [0, 2], 'window': [2, 14], 'region': [14, 18]} and p['n_rows_file'] == 18
    of = {s['set_id']: s for s in order}
    assert all(v['params'] == [float(x) for x in of[v['set_ids'][0]]['params']] for v in p['vectors'])


@pytest.mark.parametrize('regions,rows', [(False, 292), (True, 338)])
def test_the_dry_run_counts_the_file(launch, regions, rows):                   # noqa: F811
    """APPLY_WINDOW_REPLAYS.txt W1 announces "(292 rows; sha256 ...)" for the real file,
    which holds the 276 windows and the 16 wells. With 46 region rows beside them the
    file has 338 rows [amendment 1, F3] and the same 292 vectors are planned."""
    launch.hier.write(launch.tmp / 'hier', edit=None if regions else
                      lambda h, r: (h, [x for x in r if x[1] != 'region']))
    assert len((launch.tmp / 'hier' / 'hier_parameter_sets.csv').read_text().splitlines()) - 1 == rows
    r = launch(DRYRUN=1)
    assert r.returncode == 0 and launch.calls() == [] and not launch.camp.exists(), r.stdout[-1500:] + r.stderr[-800:]
    assert '(%d rows; sha256 ' % rows in r.stdout
    for line in ('[replay] runs           : 292 vectors x 1 seeds = 292 (one topology per vector)',
                 '[replay] range well=0:16', '[replay] range window=16:292', '276 sets in 6 task(s) of up to 46;'):
        assert line in r.stdout, line


# ---------------------------------------- the provenance and who reads it (F10) ---

def provenance(launch):                                                         # noqa: F811
    """(the ids of the jobs line, {name: sha256}) of the one PROVENANCE file."""
    f = list(launch.camp.glob('PROVENANCE_*.txt'))
    assert len(f) == 1, f
    text = f[0].read_text().splitlines()
    jobs = [x.split(':', 1)[1].split() for x in text if x.startswith('jobs ')]
    assert len(jobs) == 1
    return jobs[0], {m.group(2): m.group(1) for m in (re.match(r'^([0-9a-f]{64})\s+(\S.*)$', x) for x in text) if m}


def check_digests(launch, got):                                                 # noqa: F811
    """Each digest against hashlib on the file of that name: the code copy, the
    scripts, the two input files (the entry, step 4)."""
    want = {f: launch.camp / 'lib' / f for f in SW.PIPELINE}
    want.update({f: launch.dir / f for f in ('launch_window_replays.sh', 'replay_sets.py', 'submit_replay.sh',
                                             'submit_windows_post.sh')})
    want.update({str(launch.tmp / 'hier' / f): launch.tmp / 'hier' / f for f in ('hier_parameter_sets.csv', 'hier_windows.csv')})
    for name, path in want.items():
        assert got[name] == sha(path), name


@pytest.fixture()
def small(clone, stubs, tmp_path, registry):
    return Launch(clone, stubs, tmp_path, registry, WIN)


def pages(launch, **over):                                                      # noqa: F811
    """launch_window_figures.sh on that campaign; (result, its submission or None)."""
    n = len(launch.calls())
    kw = SW.with_stubs(launch.stubs, launch.log, CAMPAIGN=launch.camp)
    kw.update(over)
    r = SW.run(['bash', PAGES], cwd=launch.tmp, **kw)
    new = launch.calls()[n:]
    assert len(new) <= 1
    return r, (new[0] if new else None)


@pytest.mark.parametrize('kw,ids', [(dict(STUB_FAIL_CALLS='3'), ['7001.pbsserver', '7002[].pbsserver']),
                                    (dict(STUB_FAIL_CALLS='4', STUB_REFUSE_AFTER=1), ['7001.pbsserver', '7003[].pbsserver'])])
def test_the_last_submission_refused(small, kw, ids):
    """The runs go on: exit 4, and the provenance is whole with 'none' as third id,
    also when the windows went in without their dependency."""
    r = small(WIN_NCPUS=4, **kw)
    assert r.returncode == 4
    jobs, digests = provenance(small)
    assert jobs == ids + ['none']
    check_digests(small, digests)
    assert all(i in r.stdout + r.stderr for i in ids)
    # Block 24's launcher: 'none' is no job to wait for and nothing was read back: refused
    q, call = pages(small, STUB_QUEUE=' '.join(ids))
    assert q.returncode == 4 and call is None, q.stdout
    # the post job submitted by hand is named with AFTER
    q, call = pages(small, AFTER='55.pbsserver')
    assert q.returncode == 0 and SW.opt(call, '-W') == 'depend=afterany:55.pbsserver'


def test_the_pages_wait_for_the_last_job_while_qstat_knows_it(small):
    """[S3] The index is written before the virtual MEA, so its presence does not end
    the wait: only the queue does. AFTER, when given, comes first."""
    r = small(WIN_NCPUS=4)
    assert r.returncode == 0, r.stderr
    jobs, digests = provenance(small)
    assert jobs == ['7001.pbsserver', '7002[].pbsserver', '7003.pbsserver']
    check_digests(small, digests)
    assert r.stdout.strip().splitlines()[-1] == 'stop all: qdel ' + ' '.join(jobs)
    index = small.camp / 'replay_index.csv'
    for there in (False, True):
        if there:
            index.write_text('set_id\n')
        q, call = pages(small, STUB_QUEUE=jobs[2])
        assert q.returncode == 0 and SW.opt(call, '-W') == 'depend=afterany:' + jobs[2], (there, q.stdout, q.stderr)
        q, call = pages(small, STUB_QUEUE=jobs[2], AFTER='99.pbsserver')
        assert q.returncode == 0 and SW.opt(call, '-W') == 'depend=afterany:99.pbsserver'
        q, call = pages(small, STUB_QUEUE=jobs[0])                              # the last job has left the queue
        if there:
            assert q.returncode == 0 and '-W' not in call
        else:
            assert q.returncode == 4 and call is None


# ------------------------------------------ step 0: more than one seed per set ---

def test_two_run_seeds_per_set(small):
    """n_seeds 2 in the file: a job runs floor(ncpus / 2) sets at once and the windows
    take ceil(N / (floor(WIN_NCPUS / 2) ROUNDS)) tasks, without -J when that is one."""
    for s in small.hier.sets:
        s['n_seeds'] = 2
    small.hier.write(small.tmp / 'hier')
    for k, (ncpus, rounds) in enumerate([(5, 1), (5, 2), (4, 3), (24, 1), (7, 1)]):
        cap = (ncpus // 2) * rounds
        tasks = -(-12 // cap)
        n = len(small.calls())
        r = small(TAG='s%d' % k, WELL_NCPUS=3, WIN_NCPUS=ncpus, ROUNDS=rounds)
        assert r.returncode == 0, r.stderr
        first, rest, _ = small.calls()[n:]
        f, v = SW.job_vars(first), SW.job_vars(rest)
        assert (f['RANGE_FROM'], f['RANGE_TO'], f['JOBS']) == ('0', '2', '1')            # floor(3 / 2)
        assert v['JOBS'] == str(ncpus // 2) and (v['RANGE_FROM'], v['RANGE_TO']) == ('2', '14')
        assert ('-J' in rest) == (tasks > 1) and (tasks == 1 or SW.opt(rest, '-J') == '0-%d' % (tasks - 1))
        c = int(v['CHUNK'])
        parts = [range(2 + i * c, min(2 + (i + 1) * c, 14)) for i in range(tasks)]
        assert [x for p in parts for x in p] == list(range(2, 14)) and all(parts) and c <= cap
        p = json.loads((small.dir / ('campaign_replay_s%d' % k) / 'replay_plan.json').read_text())
        assert p['n_seeds'] == 2 and '14 vectors x 2 seeds = 28' in r.stdout
    n = len(small.calls())
    r = small(TAG='few', WIN_NCPUS=1)                                           # fewer cores than run seeds
    assert r.returncode == 4 and len(small.calls()) == n and not (small.dir / 'campaign_replay_few').exists()


# --------------------------------------------- the order the entry asks for ---

def test_the_wells_job_is_never_an_array_and_goes_first(small):
    """The author's order: the wells first. One job for the first level even when it
    holds more sets than the job has cores."""
    r = small(WELL_NCPUS=1, WIN_NCPUS=3)
    assert r.returncode == 0, r.stderr
    first, rest, post = small.calls()
    assert '-J' not in first and '-W' not in first and SW.job_vars(first)['CHUNK'] == '2'
    assert SW.opt(rest, '-W') == 'depend=after:7001.pbsserver' and SW.opt(rest, '-J') == '0-3'
    assert SW.opt(post, '-W') == 'depend=afterany:7001.pbsserver:7002[].pbsserver'
    p = json.loads((small.camp / 'replay_plan.json').read_text())
    assert [s['kind'] for s in p['sets'][:2]] == ['well', 'well'] and p['config']['n_topologies'] == 1


def test_the_dry_run_prints_what_a_launch_submits(small):
    """DRYRUN=1 "stops after printing the qsub lines": the three lines, with the ids put
    in, are the three calls of the launch, word for word; the same for the pages' job."""
    kw = dict(WIN_NCPUS=5, ROUNDS=2, WELL_NCPUS=2, QUEUE='cpu', POST_WALLTIME='01:00:00', SIMTIME=20)
    dry = small(DRYRUN=1, **kw)
    assert dry.returncode == 0 and small.calls() == []
    said = [x.split('[dry run] qsub ', 1)[1].replace('"', '') for x in dry.stdout.splitlines() if '[dry run] qsub ' in x]
    assert small(**kw).returncode == 0
    ids = {'<wr_wells>': '7001.pbsserver', '<wr_windows>': '7002[].pbsserver'}
    for k, v in ids.items():
        said = [x.replace(k, v) for x in said]
    assert said == [' '.join(c) for c in small.calls()] and len(said) == 3
    q, call = pages(small, DRYRUN=1, AFTER='9.x', ONLY='w01')
    assert q.returncode == 0 and call is None
    line = [x.split('[dry run] qsub ', 1)[1].replace('"', '') for x in q.stdout.splitlines() if '[dry run] qsub ' in x]
    q, call = pages(small, AFTER='9.x', ONLY='w01')
    assert line == [' '.join(call)] and SW.job_vars(call)['ONLY'] == 'w01'
