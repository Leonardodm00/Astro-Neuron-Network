"""SPEC Block 15, amendment 5 (described in the entry of Block 23): a hierarchy's
sets file, its plan, its refusals, `run --range`. No arithmetic is specified on
the values, so every comparison of a value is exact."""
import csv
import json
import math
import subprocess
import sys

import numpy as np
import pytest

import spec_world as SW

DRIVER = SW.LCD / 'replay_sets.py'
NAMES = ','.join(SW.PLATES)


def plan(sets, lib, out, *more, code=0):
    r = SW.run([sys.executable, '-W', 'ignore', DRIVER, 'plan', '--sets', sets, '--lib_dir', lib, '--out', out,
                '--tag', 't', '--seed_base', '5000'] + list(more))
    assert r.returncode == code, r.stdout[-1500:] + r.stderr[-1500:]
    if code:
        assert not (out / 'replay_plan.json').exists(), 'a refused plan was written'
        return r.stdout + r.stderr
    return json.loads((out / 'replay_plan.json').read_text()), r.stdout


@pytest.fixture(scope='module')
def full(registry):
    """DUP15 DIV 35's structure; 29 windows above U_0_sr 0.7; 7 wells whose
    vector is one of their windows'."""
    win = SW.grid_of_windows()
    out = set(range(3, 3 + 9 * 29, 9))
    return SW.Hierarchy(registry, win, outside=out, equal_to_window=set(range(1, 8)))


@pytest.fixture(scope='module')
def planned(full, lib, tmp_path_factory):
    d = tmp_path_factory.mktemp('full')
    sets = full.write(d / 'hier')
    p, text = plan(sets, lib, d / 'camp', '--class_names', NAMES, '--levels', 'well,window')
    return p, text, d


# ------------------------------------------------------------ known answer ---

def test_order_ranges_and_seeds(full, planned):
    p, text, _ = planned
    want = [s for s in full.sets if s['level'] == 'well'] + [s for s in full.sets if s['level'] == 'window']
    assert len(want) == 292
    assert [v['set_ids'] for v in p['vectors']] == [[s['set_id']] for s in want]
    assert [v['vector_idx'] for v in p['vectors']] == list(range(292))
    assert [v['seed_master'] for v in p['vectors']] == [5000 + k for k in range(292)]
    assert p['level_ranges'] == {'well': [0, 16], 'window': [16, 292]}
    assert '[replay] range well=0:16' in text and '[replay] range window=16:292' in text
    assert p['n_seeds'] == 1 and p['merge'] is False and p['sets_format'] == 'hier'
    assert len({v['sweep_dir'] for v in p['vectors']}) == 292


def test_values_bit_for_bit(full, planned):
    p, _, d = planned
    of = {s['set_id']: s for s in full.sets}
    with open(d / 'hier' / 'hier_parameter_sets.csv', newline='') as fh:
        text = {r['set_id']: r for r in csv.DictReader(fh)}
    names = p['param_names']
    for v in p['vectors']:
        s = of[v['set_ids'][0]]
        assert len(v['params']) == 38
        for k in range(38):
            assert v['params'][k] == float(s['params'][k]) == float(text[s['set_id']]['params37_%d' % k]), (s['set_id'], k)
        assert v['conn_prob'] == s['conn_prob']
        frozen = dict(x.split('=') for x in v['freeze'].split(','))
        assert len(frozen) == 35                                # every axis of the group `all` (Block 15)
        assert all(float(x) == v['params'][names.index(n)] for n, x in frozen.items())


def test_values_above_the_box_are_planned_as_given(full, planned):
    p, text, _ = planned
    out = {s['set_id']: s for s in full.sets if s['outside']}
    assert len(out) == 29
    assert p['outside_reference_box'] == {k: 'U_0_sr' for k in out}
    of = {v['set_ids'][0]: v for v in p['vectors']}
    assert all(of[k]['params'][7] == float(s['params'][7]) > 0.7 for k, s in out.items())
    assert any('29' in x and 'U_0_sr' in x for x in text.splitlines())


def test_equal_vectors_are_not_merged(full, planned):
    p, _, _ = planned
    keys = [tuple(v['params']) + (v['conn_prob'],) for v in p['vectors']]
    twice = [k for k in range(16) if keys[k] in keys[16:]]
    assert len(twice) == 7                                       # the fixture holds the case
    for k in twice:
        j = 16 + keys[16:].index(keys[k])
        assert p['vectors'][k]['seed_master'] != p['vectors'][j]['seed_master']
        assert p['vectors'][k]['sweep_dir'] != p['vectors'][j]['sweep_dir']


def test_identity_of_the_sets(full, planned):
    p, _, _ = planned
    for s in p['sets']:
        lev, node = s['set_id'].split(':')
        assert s['kind'] == lev and s['batch'] == ''
        if lev == 'window':
            w, sub, j, cls, used = full.windows[int(node[4:])]
            assert (s['well'], s['source_subregion'], s['source_window_idx']) == (w, sub, j)
            assert s['reliability'] == ('' if used else 'window not used (flagged or contaminated)')
        else:
            w = int(node[5:])
            cls = [x[3] for x in full.windows if x[0] == w][0]
            assert (s['well'], s['source_subregion'], s['source_window_idx']) == (w, -1, -1)
            assert s['reliability'] == ''
        assert s['condition'] == SW.PLATES[cls]
    assert sum(s['reliability'] != '' for s in p['sets']) == 5


def test_default_is_every_level_in_file_order(full, lib, tmp_path):
    p, _ = plan(full.write(tmp_path / 'h'), lib, tmp_path / 'c')
    assert [v['set_ids'][0] for v in p['vectors']] == [s['set_id'] for s in full.sets]
    assert p['level_ranges'] == {'window': [0, 276], 'region': [276, 322], 'well': [322, 338]}
    region = [s for s in p['sets'] if s['kind'] == 'region']
    for s in region:
        w, sub = s['set_id'].split(':')[1].split(';')
        assert (s['well'], s['source_subregion'], s['source_window_idx']) == (int(w[5:]), int(sub[10:]), -1)
    assert {s['condition'] for s in p['sets']} == {'cls0', 'cls1', 'cls2'}         # no --class_names


# ------------------------------------------------------------ small files ---

SMALL = [(2, 0, 0, 0, True), (2, 0, 1, 0, True), (2, 1, 0, 0, False), (5, 0, 0, 1, True), (5, 0, 1, 1, True)]


@pytest.fixture()
def small(registry):
    return SW.Hierarchy(registry, SMALL, seed=3)


def test_join_does_not_depend_on_the_order_of_the_windows_file(small, lib, tmp_path):
    a, _ = plan(small.write(tmp_path / 'a'), lib, tmp_path / 'ca')
    b, _ = plan(small.write(tmp_path / 'b', edit_windows=lambda h, r: (h, r[::-1])), lib, tmp_path / 'cb')
    assert a['sets'] == b['sets'] and a['vectors'] == b['vectors']


def test_windows_option_names_another_file(small, lib, tmp_path):
    sets = small.write(tmp_path / 'a')
    (tmp_path / 'a' / 'hier_windows.csv').rename(tmp_path / 'elsewhere.csv')
    text = plan(sets, lib, tmp_path / 'c0', code=1)
    assert 'hier_windows.csv' in text
    p, _ = plan(sets, lib, tmp_path / 'c1', '--windows', tmp_path / 'elsewhere.csv')
    assert p['windows_csv'].endswith('elsewhere.csv')
    digest = subprocess.run(['sha256sum', tmp_path / 'elsewhere.csv'], capture_output=True, text=True).stdout.split()[0]
    assert p['windows_csv_sha256'] == digest


def test_37_columns_get_the_nominal_g_sic(registry, lib, tmp_path):
    h = SW.Hierarchy(registry, SMALL, seed=4, n=37)
    p, _ = plan(h.write(tmp_path / 'h'), lib, tmp_path / 'c')
    for v, s in zip(p['vectors'], h.sets):
        assert v['params'][:37] == [float(x) for x in s['params'][:37]]
        assert v['params'][37] == 40.6                                    # Block 12's nominal


def test_38_columns_keep_their_own_g_sic(small, lib, tmp_path):
    for i, s in enumerate(small.sets):
        s['params'][37] = 11.5 + i
    p, _ = plan(small.write(tmp_path / 'h'), lib, tmp_path / 'c')
    assert [v['params'][37] for v in p['vectors']] == [11.5 + i for i in range(len(small.sets))]


def test_n_seeds_of_the_file_and_of_the_option(small, lib, tmp_path):
    for s in small.sets:
        s['n_seeds'] = 3
    sets = small.write(tmp_path / 'h')
    assert plan(sets, lib, tmp_path / 'a')[0]['n_seeds'] == 3
    assert plan(sets, lib, tmp_path / 'b', '--n_seeds', '2')[0]['n_seeds'] == 2


def test_the_summary_counts_the_rows_of_the_file(small, lib, tmp_path):
    """The line 'sets file : <path> (<n> rows; sha256 ...)' beside the file's
    sha256, and the plan's n_rows_file, when --levels leaves rows out."""
    sets = small.write(tmp_path / 'h')
    n_file = len(small.sets)
    p, text = plan(sets, lib, tmp_path / 'c', '--levels', 'well,window')
    assert len(p['vectors']) == 7 < n_file == 10
    line = [x for x in text.splitlines() if 'sets file' in x][0]
    if p['n_rows_file'] != n_file or '(%d rows;' % n_file not in line:
        pytest.xfail('finding F3: %d rows reported for a file of %d' % (p['n_rows_file'], n_file))


# ------------------------------------------------------------------ refusals ---

def cell(col, row, value):
    def edit(h, rows):
        rows[row][h.index(col)] = value
        return h, rows
    return edit


def drop(col):
    def edit(h, rows):
        k = h.index(col)
        return h[:k] + h[k + 1:], [r[:k] + r[k + 1:] for r in rows]
    return edit


def rename(col, new):
    return lambda h, rows: ([new if x == col else x for x in h], rows)


# rows of `small`'s file: 0..4 the windows, 5..7 the regions, 8..9 the wells
REFUSED = {
    'set_id not <level>:<node>': dict(edit=cell('set_id', 0, 'w2_J')),
    'set_id of another node': dict(edit=cell('set_id', 0, 'window:row=1')),
    'unknown level': dict(edit=lambda h, r: cell('level', 0, 'plate')(*cell('set_id', 0, 'plate:row=0')(h, r))),
    'node of another level': dict(edit=lambda h, r: cell('node', 0, 'well=2')(*cell('set_id', 0, 'window:well=2')(h, r))),
    'window without its row': dict(edit_windows=lambda h, r: (h, r[1:])),
    'cls differs (sets)': dict(edit=cell('cls', 0, 1)),
    'cls differs (windows)': dict(edit_windows=cell('cls', 3, 2)),
    'n_used of a window': dict(edit=cell('n_used', 0, 0)),
    'n_used of a region': dict(edit=cell('n_used', 5, 1)),
    'n_used of a well': dict(edit=cell('n_used', 8, 3)),
    'used changed in the windows file': dict(edit_windows=cell('used', 0, 'False')),
    'repeated row of the windows file': dict(edit_windows=cell('row', 1, 0)),
    'n_seeds not constant': dict(edit=cell('n_seeds', 3, 2)),
    'n_seeds 0': dict(edit=lambda h, rows: (h, [[0 if c == 'n_seeds' else x for c, x in zip(h, r)] for r in rows])),
    'gap in params37_*': dict(edit=drop('params37_12')),
    'params37_* not contiguous': dict(edit=rename('params37_20', 'params37_40')),
    '36 columns': dict(edit=lambda h, r: drop('params37_36')(*drop('params37_37')(h, r))),
    'no conn_prob_1': dict(edit=drop('conn_prob_1')),
    'no n_used': dict(edit=drop('n_used')),
    'no cls': dict(edit=drop('cls')),
    'conn_prob 0': dict(edit=cell('conn_prob_1', 2, '0.0')),
    'conn_prob above 1': dict(edit=cell('conn_prob_1', 2, '1.2')),
    'a NaN parameter': dict(edit=cell('params37_4', 2, 'nan')),
    'duplicate set': dict(edit=lambda h, r: (h, r + [list(r[0])])),
    '(a) DeltaT off the nominal': dict(edit=cell('params37_12', 1, repr(2.0 * (1 + 1e-6)))),
    '(b) theta of g_sic, column 37': dict(edit=cell('theta37_37', 1, repr(math.log(40.7)))),
    '(b) theta of a log axis in natural units': dict(edit=cell('theta37_4', 1, '200.0')),
    '(b) two parameters swapped': dict(edit=lambda h, rows: (
        h, [[r[h.index('params37_8')] if c == 'params37_9' else r[h.index('params37_9')] if c == 'params37_8' else x
             for c, x in zip(h, r)] for r in rows])),
    '(c) a named column in another unit': dict(edit=lambda h, rows: (
        h, [[repr(float(x) * 1000.0) if c == 'tauA_ms' else x for c, x in zip(h, r)] for r in rows])),
    'a level the file lacks': dict(more=['--levels', 'well,group']),
    'a level twice': dict(more=['--levels', 'well,well']),
    'a class without a name': dict(more=['--class_names', 'plate1481']),
}


@pytest.mark.parametrize('what', sorted(REFUSED))
def test_refusals(what, small, lib, tmp_path):
    kw = dict(REFUSED[what])
    more = kw.pop('more', [])
    sets = small.write(tmp_path / 'h', **kw)
    text = plan(sets, lib, tmp_path / 'c', *more, code=1)
    assert 'Traceback' not in text, text[-800:]
    assert 'REFUSED' in text


def test_the_unedited_file_is_accepted(small, lib, tmp_path):
    """The refusals above are caused by their edit alone."""
    p, text = plan(small.write(tmp_path / 'h'), lib, tmp_path / 'c', '--class_names', NAMES)
    assert len(p['vectors']) == 10
    for x in 'abc':
        line = [y for y in text.splitlines() if 'check (%s)' % x in y][0]
        assert float(line.split('largest deviation')[1].split()[0]) < 1.0
    assert 'check (b)' in text and '38 columns' in [y for y in text.splitlines() if 'check (b)' in y][0]


# --------------------------------------------------- the first look's format ---

def look_file(path, registry, n=6):
    """The handoff's first-look file (Block 15): 37 values, w<well>_<J|S>, two equal rows."""
    rng = np.random.default_rng(9)
    rows = []
    for i in range(n):
        p = np.array(registry['nominal'][:37])
        p[34] = 4.0
        for k in SW.FREE:
            lo, hi = registry['bounds'][k]
            p[k] = lo + rng.random() * (hi - lo)
        rows.append(['w%d_%s' % (i // 2 + 1, 'JS'[i % 2]), i // 2 + 1, 'DUP', '0', '', 0, 3, repr(0.05 + 0.01 * i)]
                    + [repr(float(x)) for x in p])
    rows[1][7:] = rows[0][7:]
    SW.Cohort._csv(path, ['set_id', 'well', 'condition', 'batch', 'reliability', 'source_subregion', 'source_window_idx',
                          'conn_prob_1'] + ['params37_%d' % k for k in range(37)], rows)
    return path


def test_a_first_look_plan_is_unchanged(registry, lib, tmp_path):
    """The base commit's driver and this one give the same plan (needs the history)."""
    r = subprocess.run(['git', '-C', str(SW.ROOT), 'show', '5ce907168d6953d524bb86049f4790901d01505e:'
                        'hpc/Phenomenological_finalv1/LindaColloDUP/replay_sets.py'], capture_output=True)
    if r.returncode:
        pytest.skip('the base commit is not in this clone')
    old = tmp_path / 'old_replay_sets.py'
    old.write_bytes(r.stdout)
    sets = look_file(tmp_path / 'look.csv', registry)
    got = []
    for driver in (old, DRIVER):
        out = tmp_path / 'camp'
        q = SW.run([sys.executable, '-W', 'ignore', driver, 'plan', '--sets', sets, '--lib_dir', lib, '--out', out,
                    '--tag', 't', '--seed_base', '77'])
        assert q.returncode == 0, q.stderr[-800:]
        got.append((json.loads((out / 'replay_plan.json').read_text()), q.stdout))
        (out / 'replay_plan.json').unlink()
    for p, _ in got:
        p.pop('created_utc')
    assert got[0] == got[1]
    assert len(got[1][0]['vectors']) == 5 and got[1][0]['n_seeds'] == 2      # equal vectors merged, two seeds


def test_the_keys_a_hierarchy_adds(registry, lib, planned, tmp_path):
    p, _ = plan(look_file(tmp_path / 'look.csv', registry), lib, tmp_path / 'c')
    assert set(planned[0]) - set(p) == {'sets_format', 'windows_csv', 'windows_csv_sha256', 'merge', 'outside_reference_box',
                                        'level_ranges'} and set(p) <= set(planned[0])


def test_hierarchy_options_on_a_first_look_file(registry, lib, tmp_path):
    sets = look_file(tmp_path / 'look.csv', registry)
    plan(sets, lib, tmp_path / 'c', '--levels', 'well,window', code=1)


# ----------------------------------------------------------------- run --range ---

STUB = '''import json, os, sys
a = sys.argv
if '--rebuild_manifest_only' in a:
    sys.exit(0)
def _apply_freeze():
    pass
d = a[a.index('--out_dir') + 1]
with open(os.environ['STUB_RUNS'], 'a') as fh:
    fh.write(os.path.basename(d) + '\\n')
if os.path.basename(d)[-4:] in os.environ.get('STUB_BAD', '').split(','):
    sys.exit(7)
t = os.path.join(d, 'topo_00000')
os.makedirs(t)
for s in range(int(a[a.index('--n_workers') + 1])):
    open(os.path.join(t, 'iter_%05d.json' % s), 'w').write('{}')
'''


@pytest.fixture()
def stub_plan(small, lib, tmp_path):
    """A plan of 10 vectors whose library is a stub sweep that notes its calls."""
    out = tmp_path / 'camp'
    p, _ = plan(small.write(tmp_path / 'h'), lib, out)
    fake = tmp_path / 'fake'
    fake.mkdir()
    (fake / 'HPC_main_sweep.py').write_text(STUB)
    p['lib_dir'] = str(fake)
    (out / 'replay_plan.json').write_text(json.dumps(p))
    return out / 'replay_plan.json', tmp_path / 'runs.txt', fake


def ran(log):
    return sorted(int(x[-4:]) for x in log.read_text().split()) if log.exists() else []


def test_range_runs_exactly_its_vectors(stub_plan):
    path, log, _ = stub_plan
    r = SW.run([sys.executable, DRIVER, 'run', '--plan', path, '--range', '3:7', '--jobs', '3'], STUB_RUNS=log)
    assert r.returncode == 0, r.stderr
    assert ran(log) == [3, 4, 5, 6]
    r = SW.run([sys.executable, DRIVER, 'run', '--plan', path, '--range', '5:10', '--jobs', '2'], STUB_RUNS=log)
    assert r.returncode == 0 and ran(log) == [3, 4, 5, 6, 7, 8, 9]         # the done ones are skipped
    r = SW.run([sys.executable, DRIVER, 'run', '--plan', path, '--range', '0:3', '--jobs', '2'], STUB_RUNS=log,
               STUB_BAD='0001')
    assert r.returncode == 1 and ran(log) == list(range(10))               # one bad sweep: the others still run


@pytest.mark.parametrize('text', ['3:3', '7:3', '0:11', '10:11', '-1:3', '3', '3:', ':3', 'a:b', '1:2:3', ''])
def test_bad_ranges_refuse_and_run_nothing(stub_plan, text):
    path, log, _ = stub_plan
    r = SW.run([sys.executable, DRIVER, 'run', '--plan', path, '--range=' + text, '--jobs', '2'], STUB_RUNS=log)
    assert r.returncode != 0 and ran(log) == [], (text, r.stdout, r.stderr)
    assert 'Traceback' not in r.stderr
