"""SPEC Block 24, the recorded windows: export_region_windows.py on raw wells of
planted spikes. The tables and the bank come from spec_world.Cohort (written
from the definitions of the entry) and, when the clones are there, from SBI's
own wt_bank.py."""
import csv
import json
import os
import shutil
import sys

import numpy as np
import pytest

import spec_world as SW
from loading import load_recorded_window, read_recorded_index

EXPORT = SW.COMPARE / 'export_region_windows.py'
WELLS = [('plate1481', 'Batch2/1481/ptrain_A2'), ('plate1481', 'Batch2/1481/ptrain_A3'),
         ('plate2013', 'Batch3/2013/ptrain_A1'), ('plate2816', 'Batch3/2816/ptrain_B1')]
GRID = [48 * r + c + 1 for r in range(10, 15) for c in range(20, 26)]       # 30 electrodes of the 48-wide grid


def build(root, fs=SW.FS, seconds=6.5, edges=(), n=None, seed=1):
    """Four wells; well 0 has rasters but no region. 3 windows of 2 s and a tail.
    edges: sample indices planted on every region electrode's raster."""
    c = SW.Cohort(root, WELLS, int(seconds * fs) if n is None else n, fs=fs, seed=seed)
    rng = np.random.default_rng(seed)
    regions = {}
    for w in range(4):
        c.planted.append(c.plant(GRID, rng.uniform(1.0, 9.0, len(GRID))))
        if w:
            e = rng.permutation(GRID)
            regions[w] = [[int(x) for x in e[9 * k:9 * k + 9]] for k in range(1 if w == 2 else 2)]
            for k, i in enumerate(edges):
                x = regions[w][0][k % 9]
                c.planted[w][x] = np.unique(np.append(c.planted[w][x], i))
    # one region silent in its last window: the bank drops it (kept = 0)
    for x in regions[3][1]:
        c.planted[3][x] = c.planted[3][x][c.planted[3][x] / fs < 4.0]
    # one electrode of a region silent in window 1: n_fired 8
    x = regions[1][0][4]
    t = c.planted[1][x] / fs
    c.planted[1][x] = c.planted[1][x][(t < 2.0) | (t >= 4.0)]
    c.write_rasters()
    c.write_map_and_manifest()
    c.kept = c.region_tables(regions)
    c.hier_windows(c.kept)
    return c


@pytest.fixture(scope='module')
def cohort(tmp_path_factory):
    # samples around the window edges 2 s and 4 s, the first and the last sample
    k = [int(np.floor(x * SW.FS)) for x in (2.0, 4.0)]
    n = int(6.5 * SW.FS)
    return build(tmp_path_factory.mktemp('cohort'), edges=(0, k[0], k[0] + 1, k[1], k[1] + 1, n - 1))


@pytest.fixture()
def copy(cohort, tmp_path):
    """The same data set in a folder of its own, to be damaged."""
    dst = tmp_path / 'c'
    shutil.copytree(cohort.root, dst)
    text = (dst / 'extracted_dup15div35_p3' / 'cohort_manifest.json')

    class C:
        root = dst
        manifest = json.loads(text.read_text())

        def save_manifest(self):
            text.write_text(json.dumps(self.manifest))

        def table(self, name, edit):
            p = dst / 'regions' / name
            with open(p, newline='') as fh:
                rows = list(csv.DictReader(fh))
            head = list(rows[0])
            rows = edit(rows) or rows
            SW.Cohort._csv(p, head, [[r[h] for h in head] for r in rows])

        def bank(self, edit):
            p = dst / 'regions' / 'shard_0000.npz'
            z = dict(np.load(p))
            edit(z)
            np.savez(p, **z)

        def dataset(self):
            d = json.loads(cohort.dataset().read_text().replace(str(cohort.root), str(dst)))
            (dst / 'dataset.json').write_text(json.dumps(d))
            return dst / 'dataset.json'
    return C()


def export(dataset, out, *more):
    return SW.run([sys.executable, EXPORT, '--dataset', dataset, '--out', out] + list(more))


@pytest.fixture(scope='module')
def exported(cohort, tmp_path_factory):
    out = tmp_path_factory.mktemp('out') / 'rec'
    r = export(cohort.dataset(), out)
    assert r.returncode == 0, r.stdout + r.stderr
    return out, r.stdout


def index_of(out):
    with open(out / 'recorded_windows_index.csv', newline='') as fh:
        return list(csv.DictReader(fh))


# ------------------------------------------------------------ known answer ---

def planted_windows(c, w, rank, j):
    """{(slot, sample)} of the spikes with j W w <= i / fs < (j + 1) W w."""
    out = set()
    for slot, e in enumerate(c.regions[w][rank]):
        for i in c.planted[w][e]:
            if j * c.W * SW.W_S <= i / c.fs < (j + 1) * c.W * SW.W_S:
                out.add((slot, int(i)))
    return out


def check_known_answer(c, out):
    rows = index_of(out)
    assert sorted((int(r['well']), int(r['subregion']), int(r['window_idx'])) for r in rows) == sorted(c.kept)
    n = 0
    for r in rows:
        w, s, j = int(r['well']), int(r['subregion']), int(r['window_idx'])
        with np.load(out / r['file']) as z:
            t, ch = z['det_t'].astype(np.float64), z['det_ch'].astype(int)
            t0 = j * c.t_win
            assert float(z['t0_s']) == t0 and list(z['electrodes']) == c.regions[w][s]
            assert float(z['duration_s']) == c.t_win and int(z['n_electrodes']) == 9
        got = {(int(k), int(round((x + t0) * c.fs))) for x, k in zip(t, ch)}
        assert got == planted_windows(c, w, s, j) and len(got) == t.size, (w, s, j)
        # a time is its sample's: a tenth of a sample is far above float64's spacing at 6 s
        i = np.round((t + t0) * c.fs)
        assert np.max(np.abs(t + t0 - i / c.fs), initial=0.0) < 1e-9
        assert np.all(np.diff(t) >= 0) and np.all((t >= 0) & (t < c.t_win))
        n += t.size
    return n


def test_every_planted_spike_once_and_nothing_else(cohort, exported):
    assert check_known_answer(cohort, exported[0]) > 1000
    # the planted edge samples are really there: the last before and the first after 2 s
    k = int(np.floor(2.0 * SW.FS))
    a, b = planted_windows(cohort, 1, 0, 0), planted_windows(cohort, 1, 0, 1)
    assert k in {i for _, i in a} and k + 1 in {i for _, i in b}


def test_index_columns(cohort, exported):
    out, text = exported
    row_of = {k: i for i, k in enumerate(cohort.kept)}
    names = {1: 'A3', 2: 'A1', 3: 'B1'}
    for r in index_of(out):
        w, s, j = int(r['well']), int(r['subregion']), int(r['window_idx'])
        spikes = planted_windows(cohort, w, s, j)
        assert int(r['row']) == row_of[(w, s, j)]
        assert r['condition'] == r['plate'] == WELLS[w][0] and r['well_name'] == names[w]
        assert r['raw_folder'] == os.path.join(str(cohort.raw_root), WELLS[w][1])
        assert float(r['t0_s']) == 2.0 * j and [int(x) for x in r['electrodes'].split()] == cohort.regions[w][s]
        assert int(r['n_spikes']) == len(spikes) and int(r['n_fired']) == len({k for k, _ in spikes})
        assert float(r['rate_hz']) == pytest.approx(len(spikes) / (9 * 2.0), rel=1e-12)
        assert float(r['bank_max_dev']) < 1e-4
    assert any(int(r['n_fired']) == 8 for r in index_of(out))
    last = text.strip().splitlines()[-1]
    assert last == '[regions] wrote %d window(s) of 3 well(s); 0 well(s) refused' % len(cohort.kept)
    # the report answers which raw folder each well is
    report = (out / 'export_report.txt').read_text()
    for w in (1, 2, 3):
        line = [x for x in report.splitlines() if x.startswith('well %d ' % w)]
        assert len(line) == 1 and str(cohort.raw_root / WELLS[w][1]) in line[0] and WELLS[w][0] in line[0]


def test_block16_reads_every_window(cohort, exported):
    out, _ = exported
    df = read_recorded_index(str(out))
    assert len(df) == len(cohort.kept)
    for r in df.to_dict('records'):
        w = load_recorded_window(r, str(out)).spikes
        assert w.n_channels == 9 and w.duration_s == 2.0 and w.t.size == r['n_spikes']
        assert w.t.dtype == np.float64 and w.ch.dtype == np.int64


def test_workers_and_repeats_give_the_same_bytes(cohort, exported, tmp_path):
    r = export(cohort.dataset(), tmp_path / 'b', '--workers', '2')
    assert r.returncode == 0, r.stderr
    a, b = exported[0], tmp_path / 'b'
    names = sorted(str(p.relative_to(a)) for p in a.rglob('*') if p.is_file())
    assert names == sorted(str(p.relative_to(b)) for p in b.rglob('*') if p.is_file())
    for n in names:
        if n.endswith('.npz'):
            x, y = np.load(a / n), np.load(b / n)
            assert sorted(x.files) == sorted(y.files) and all(np.array_equal(x[k], y[k]) for k in x.files)
        else:
            assert (a / n).read_bytes() == (b / n).read_bytes(), n


# ------------------------------------------------------------------ refusals ---

def refused(c, tmp_path, wells, check, n_kept=None):
    """Exactly `wells` are refused, at `check`; no file of theirs; the others written."""
    out = tmp_path / 'o'
    r = export(c.dataset(), out)
    assert r.returncode == 1, (r.returncode, r.stdout[-1500:], r.stderr[-1500:])
    rows = index_of(out)
    assert {int(x['well']) for x in rows} == {1, 2, 3} - set(wells)
    report = (out / 'export_report.txt').read_text()
    for w in wells:
        line = [x for x in report.splitlines() if x.startswith('well %d ' % w)][0]
        assert 'REFUSED' in line and check in line, line
        assert not (out / ('w%d' % w)).exists()
    assert sorted(p.name for p in out.iterdir()) == sorted(
        ['export_report.txt', 'recorded_windows_index.csv'] + ['w%d' % w for w in (1, 2, 3) if w not in wells])
    assert r.stdout.strip().splitlines()[-1].endswith('; %d well(s) refused' % len(wells))


def each(cond, **change):
    def edit(rows):
        hit = 0
        for r in rows:
            if all(int(r[k]) == v for k, v in cond.items()):
                r.update({k: f(r[k]) for k, f in change.items()})
                hit += 1
        assert hit
    return edit


def test_x1_class(copy, tmp_path):
    copy.table('patches.csv', each({'well': 2}, cls=lambda _: '0'))
    copy.table('hier_windows.csv', each({'well': 2}, cls=lambda _: '0'))
    refused(copy, tmp_path, [2], 'x1')


@pytest.mark.parametrize('table', ['patches.csv', 'hier_windows.csv'])
def test_x1_class_of_one_table(copy, tmp_path, table):
    copy.table(table, each({'well': 2}, cls=lambda _: '0'))
    refused(copy, tmp_path, [2], 'x1')


def test_x1_rasters_of_unequal_length(copy, cohort, tmp_path):
    c = cohort
    e = c.regions[1][1][3]
    keep = c.raw_root
    try:
        c.raw_root = copy.root / 'Dup15 Div35'
        c.write_raster(1, e, n=c.n + 300)
    finally:
        c.raw_root = keep
    refused(copy, tmp_path, [1], 'x1')


@pytest.mark.parametrize('dT,bad', [(0.0099, False), (-0.0099, False), (0.0101, True), (-0.0101, True)])
def test_x1_duration_of_the_manifest(copy, tmp_path, dT, bad):
    copy.manifest['wells'][3]['T_rec'] += dT                      # |n / fs - T_rec| <= w = 0.01 s
    copy.save_manifest()
    if bad:
        refused(copy, tmp_path, [3], 'x1')
    else:
        assert export(copy.dataset(), tmp_path / 'o').returncode == 0


def test_x1_a_manifest_without_the_duration(copy, tmp_path):
    copy.manifest['wells'][3]['T_rec'] = None
    copy.save_manifest()
    assert export(copy.dataset(), tmp_path / 'o').returncode == 0


def scale(k, by):
    """The k-th of a ';' list multiplied."""
    def f(text):
        v = [float(x) for x in text.split(';')]
        v[k] *= by
        return ';'.join(repr(x) for x in v)
    return f


@pytest.mark.parametrize('by,bad', [(1 + 1e-8, True), (1 - 1e-8, True), (1 + 1e-10, False)])
def test_x2_member_rate(copy, tmp_path, by, bad):
    copy.table('patches.csv', each({'well': 1, 'rank': 1}, member_mfrs=scale(8, by)))
    if bad:
        refused(copy, tmp_path, [1], 'x2')
    else:
        assert export(copy.dataset(), tmp_path / 'o').returncode == 0


def test_x2_two_raw_folders_swapped(copy, tmp_path):
    a, b = (copy.root / 'Dup15 Div35' / WELLS[w][1] for w in (1, 2))
    a.rename(a.with_name('x'))
    b.rename(a)
    a.with_name('x').rename(b)
    refused(copy, tmp_path, [1, 2], 'x2')


@pytest.mark.parametrize('column,f', [('mbar', lambda x: repr(float(x) * (1 + 1e-8))), ('n_fired', lambda x: str(int(x) - 1))])
def test_x3(copy, tmp_path, column, f):
    copy.table('windows.csv', each({'well': 3, 'rank': 0, 'window_idx': 2}, **{column: f}))
    refused(copy, tmp_path, [3], 'x3')


def not_a_number(k):
    def f(text):
        v = text.split(';')
        v[k] = 'nan'
        return ';'.join(v)
    return f


@pytest.mark.parametrize('what', ['member_mfrs', 'mbar', 'T_rec'])
def test_a_table_value_that_is_not_a_number(copy, tmp_path, what):
    """x1 to x3 compare with a value of the tables; NaN equals nothing."""
    if what == 'member_mfrs':
        copy.table('patches.csv', each({'well': 2, 'rank': 0}, member_mfrs=not_a_number(3)))
    elif what == 'mbar':
        copy.table('windows.csv', each({'well': 2, 'rank': 0, 'window_idx': 1}, mbar=lambda _: 'nan'))
    else:
        copy.manifest['wells'][2]['T_rec'] = float('nan')
        copy.save_manifest()
    r = export(copy.dataset(), tmp_path / 'o')
    if r.returncode == 0:
        pytest.xfail('finding F4: %s = nan passes its check, exit 0' % what)
    assert r.returncode == 1 and 'well 2' in r.stdout and 'REFUSED' in r.stdout


@pytest.mark.parametrize('dev,bad', [(1.3e-4, True), (0.7e-4, False)])
def test_x4_one_sample_of_the_bank(copy, tmp_path, dev, bad):
    def edit(z):
        i = int(np.flatnonzero((z['well'] == 2) & (z['subregion'] == 0) & (z['window_idx'] == 1))[0])
        k = 100 if int(np.argmax(z['x'][i])) != 100 else 101
        z['x'][i, k] += dev * z['x'][i].max()                     # tolerance 1e-4 max(x) + 1e-6
    copy.bank(edit)
    if bad:
        refused(copy, tmp_path, [2], 'x4')
    else:
        assert export(copy.dataset(), tmp_path / 'o').returncode == 0


def test_x4_two_windows_of_the_bank_exchanged(copy, tmp_path):
    def edit(z):
        i = np.flatnonzero((z['well'] == 1) & (z['subregion'] == 1))
        z['window_idx'][i[[0, 1]]] = z['window_idx'][i[[1, 0]]]
    copy.bank(edit)
    refused(copy, tmp_path, [1], 'x4')


def test_a_shifted_raster_is_refused(copy, cohort, tmp_path):
    """The same number of spikes one bin later: x2 cannot see it, x3 or x4 must."""
    c = cohort
    e = c.regions[2][0][2]
    keep = c.raw_root
    i = c.planted[2][e]
    try:
        c.raw_root = copy.root / 'Dup15 Div35'
        c.write_raster(2, e, idx=np.minimum(i + 101, c.n - 1 - np.arange(i.size)[::-1]))
    finally:
        c.raw_root = keep
    refused(copy, tmp_path, [2], 'x')


def test_a_missing_or_broken_raster_refuses_its_well_only(copy, cohort, tmp_path):
    f = copy.root / 'Dup15 Div35' / WELLS[1][1]
    (f / ('ptrain_%d.mat' % cohort.regions[1][0][0])).unlink()
    g = copy.root / 'Dup15 Div35' / WELLS[3][1] / ('ptrain_%d.mat' % cohort.regions[3][0][0])
    g.write_bytes(g.read_bytes()[:400])
    refused(copy, tmp_path, [1, 3], '')


def test_another_culture_name_is_a_warning(copy, tmp_path):
    copy.manifest['wells'][2]['culture'] = 'Batch3_2013__ptrain_A9'
    copy.save_manifest()
    r = export(copy.dataset(), tmp_path / 'o')
    assert r.returncode == 0 and 'WARNING' in (tmp_path / 'o' / 'export_report.txt').read_text()


def other_window(rows):
    k = [i for i, r in enumerate(rows) if int(r['kept']) == 0]
    assert k                                                      # the silent window is there
    rows[k[0]]['kept'] = '1'


@pytest.mark.parametrize('table,edit', [('hier_windows.csv', lambda rows: rows[:-1]), ('windows.csv', other_window),
                                        ('windows.csv', lambda rows: rows[1:])])
def test_other_windows_are_a_refused_start(copy, tmp_path, table, edit):
    copy.table(table, edit)
    r = export(copy.dataset(), tmp_path / 'o')
    assert r.returncode == 2 and not (tmp_path / 'o').exists(), r.stdout


@pytest.mark.parametrize('what', ['full folder', 'no manifest', 'no bank', 'no raw root', 'bad key'])
def test_refused_starts(copy, tmp_path, what):
    out, ds = tmp_path / 'o', copy.dataset()
    if what == 'full folder':
        out.mkdir()
        (out / 'x').write_text('kept')
    elif what == 'bad key':
        ds.write_text(json.dumps(dict(json.loads(ds.read_text()), t_window=3)))
    else:
        d = json.loads(ds.read_text())
        key = {'no manifest': 'cohort_manifest', 'no bank': 'bank_shard', 'no raw root': 'raw_root'}[what]
        ds.write_text(json.dumps(dict(d, **{key: '/nowhere/x'})))
    r = export(ds, out)
    assert r.returncode == 2 and 'Traceback' not in r.stderr, r.stdout + r.stderr
    assert not (out / 'recorded_windows_index.csv').exists()


# ----------------------------------------------------------------- bin edges ---

def test_spikes_on_bin_edges(tmp_path):
    """fs 10000 Hz: sample 100 k is the edge k w exactly; a third of the spikes of
    a region are put there. x5 allows them; every one is exported in its window."""
    c = build(tmp_path / 'c', fs=10000.0, seconds=6.5, edges=tuple(100 * k for k in range(0, 640, 7)))
    r = export(c.dataset(), tmp_path / 'o')
    assert r.returncode == 0, r.stdout[-1500:]
    check_known_answer(c, tmp_path / 'o')


def test_a_recording_at_its_real_length(tmp_path):
    """1200 s at 10110.09 Hz (12,132,108 samples), windows of 180 s: W = 18,000,
    six windows. Only the samples 1011009 m, t = 100 m s, can lie on a bin edge
    there, and 9099081, t = 900 s, is also the edge between two windows: spikes
    are planted on all of them."""
    c = SW.Cohort(tmp_path / 'c', [('plate2013', 'Batch3/2013/ptrain_A1')], 12132108, t_win=180.0)
    assert (c.W, c.K, c.n_win) == (18000, 120000, 6) and 1011009 * 9 == 9099081
    d = c.plant(GRID[:9], np.linspace(0.3, 2.5, 9))
    for m in range(12):
        for e in (GRID[m % 9], GRID[(m + 4) % 9]):
            d[e] = np.unique(np.append(d[e], 1011009 * m))
    c.planted = [d]
    c.write_rasters()
    c.write_map_and_manifest()
    c.kept = c.region_tables({0: [GRID[:9]]})
    c.hier_windows(c.kept)
    r = export(c.dataset(), tmp_path / 'o')
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-800:]
    assert len(c.kept) == 6 and check_known_answer(c, tmp_path / 'o') > 10000
    w = [load_recorded_window(x, str(tmp_path / 'o')).spikes for x in read_recorded_index(str(tmp_path / 'o')).to_dict('records')]
    assert all(x.duration_s == 180.0 for x in w)


def test_a_spike_on_the_last_edge_of_the_recording(tmp_path):
    """A recording of three whole windows and one sample, with a spike on that
    sample, t = K w = 6 s: numpy.histogram's closed last bin counts it in the
    bank, the export's half-open window leaves it out. It lies on a bin edge, so
    x5 ("differ only for spikes within 1e-9 s of a bin edge") lets it pass."""
    c = build(tmp_path / 'c', fs=10000.0, n=60001)
    assert c.K == 600 and c.T_rec == 6.0001
    x = c.regions[1][0][0]
    for e in c.regions[1][0]:                                     # no other spike of the region on an edge
        c.planted[1][e] = c.planted[1][e][c.planted[1][e] % 100 != 0]
    c.planted[1][x] = np.append(c.planted[1][x], 60000)
    for e in c.regions[1][0]:
        c.write_raster(1, e)
    # the bank's counts: the closed last bin, as SBI's numpy.histogram on explicit edges
    keep = SW.bin_of
    try:
        SW.bin_of = lambda t, K: np.minimum(keep(t, K), np.where(np.asarray(t) <= K * SW.W_S, K - 1, K))
        c.region_tables(c.regions)
    finally:
        SW.bin_of = keep
    r = export(c.dataset(), tmp_path / 'o')
    if r.returncode == 1 and 'x5' in r.stdout:
        pytest.xfail('finding F5: ' + [x for x in r.stdout.splitlines() if 'x5' in x][0][-110:])
    assert r.returncode == 0, r.stdout[-800:]


# ------------------------------------------------------------------ reference ---

def test_reference_bank_of_sbi(cohort, sbi, tmp_path):
    """patches.csv, windows.csv and the shard written by SBI's wt_bank.py from the
    same rasters, its own regions (near_similar, reach 3)."""
    pipe, sbix = sbi
    ds = sbi_bank(cohort, pipe, sbix, tmp_path)
    r = export(ds, tmp_path / 'o')
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-800:]
    rows = index_of(tmp_path / 'o')
    assert len(rows) >= 9 and max(float(x['bank_max_dev']) for x in rows) < 1e-5
    with open(tmp_path / 'bank' / 'patches.csv', newline='') as fh:
        reg = {}
        for x in csv.DictReader(fh):
            reg.setdefault(int(x['well']), []).append([int(e) for e in x['member_ids'].split(';')])
    keep = cohort.regions, cohort.kept
    try:
        cohort.regions = reg
        cohort.kept = [(int(x['well']), int(x['subregion']), int(x['window_idx'])) for x in rows]
        check_known_answer(cohort, tmp_path / 'o')
    finally:
        cohort.regions, cohort.kept = keep


SBI_BANK = r'''
import csv, json, os, sys
pipe, sbix, root, out, t_win = sys.argv[1:6]
wt = os.path.join(pipe, 'projects', 'linddup', 'window_test')
sys.path.insert(0, wt)
os.environ['WT_SBIX_DIR'] = sbix
os.environ['SBI_HPC_DIR'] = os.path.dirname(pipe)
import wt_common as WC, wt_bank as WB
WC.use_extractor(sbix); WC.use_sbi()
import cohort_manifest as CM
import numpy as np
ex = os.path.join(root, 'extracted_dup15div35_p3')
doc = json.load(open(os.path.join(ex, 'cohort_manifest.json')))
ex2 = os.path.join(out, 'extract'); os.makedirs(ex2)
CM.write_manifest(doc, os.path.join(ex2, 'cohort_manifest.json'))
os.makedirs(os.path.join(out, 'banks', 'linddupn_sim'))
base = {'dataset': 'linddupn', 'paths': {'sbix_dir': sbix, 'banks_root': os.path.join(out, 'banks'), 'work_root': out},
        'envs': {'extract': 'e'}, 'real': {'extract_root': ex2, 'cohort_map': None},
        'bank': {'t_win_s': float(t_win), 'n_e': 9, 'floor_hz': 0.1}}
json.dump(base, open(os.path.join(out, 'base.json'), 'w'))
json.dump({'ensemble': 'A1:A1', 'out_root': 'x', 'n_shards': 1, 'jobs': {'queue': 'q'}}, open(os.path.join(out, 'look.json'), 'w'))
cfg = json.load(open(os.path.join(pipe, 'projects', 'dup15div35', 'dup15div35_regions.json')))
cfg.update(base_pipeline_config=os.path.join(out, 'base.json'), base_look_config=os.path.join(out, 'look.json'),
           raw_root=os.path.join(root, 'Dup15 Div35'), recordings_map=os.path.join(root, 'recordings_map.csv'),
           out_root=os.path.join(out, 'bank'))
json.dump(cfg, open(os.path.join(out, 'wt.json'), 'w'))
sys.exit(WB.main(['--wt-config', os.path.join(out, 'wt.json')]))
'''


def sbi_bank(c, pipe, sbix, out):
    """Run wt_bank.py on the rasters of c; returns a dataset file on its output,
    with hier_windows.csv written from its bank rows."""
    r = SW.run([sys.executable, '-c', SBI_BANK, pipe, sbix, c.root, out, c.t_win])
    assert r.returncode == 0 and 'WT BANK OK' in r.stdout, r.stdout[-1500:] + r.stderr[-1500:]
    shard = out / 'bank' / 'banks' / 'N' / 'linddupn_real' / 'shard_0000.npz'
    with np.load(shard) as z:
        ids = list(zip(z['well'].tolist(), z['subregion'].tolist(), z['window_idx'].tolist(), z['cls'].tolist()))
    SW.Cohort._csv(out / 'bank' / 'hier_windows.csv',
                   ('row', 'cls', 'well', 'subregion', 'rep_group', 'window_idx', 'contaminated', 'used'),
                   [(i, k, w, s, w, j, False, True) for i, (w, s, j, k) in enumerate(ids)])
    return c.dataset('sbi.json', cohort_manifest=str(out / 'extract' / 'cohort_manifest.json'),
                     patches_csv=str(out / 'bank' / 'patches.csv'), windows_csv=str(out / 'bank' / 'windows.csv'),
                     bank_shard=str(shard), hier_windows_csv=str(out / 'bank' / 'hier_windows.csv'))


def test_the_data_set_file_names_sbis_paths(sbi):
    """datasets/dup15div35.json against SBI's own configuration of the data set."""
    pipe, _ = sbi
    d = json.loads((SW.COMPARE / 'datasets' / 'dup15div35.json').read_text())
    p = pipe / 'projects' / 'dup15div35'
    reg, base = json.loads((p / 'dup15div35_regions.json').read_text()), json.loads((p / 'dup15div35_base.json').read_text())
    look = json.loads((p / 'dup15div35_look.json').read_text())
    assert d['raw_root'] == reg['raw_root'] and d['recordings_map_root'] == reg['recordings_map_root']
    assert d['patches_csv'] == reg['out_root'] + '/patches.csv' and d['windows_csv'] == reg['out_root'] + '/windows.csv'
    assert d['bank_shard'] == '%s/banks/N/%s_real/shard_0000.npz' % (reg['out_root'], reg['dataset_tag'])
    assert d['hier_windows_csv'] == look['out_root'] + '/hier/hier_windows.csv'
    assert d['cohort_manifest'] == base['real']['extract_root'] + '/cohort_manifest.json'
    assert d['recordings_map'].endswith('/hpc/pipeline/projects/dup15div35/dup15div35_recordings_map.csv')
    assert (d['t_win_s'], d['n_electrodes']) == (base['bank']['t_win_s'], base['bank']['n_e'])
    cohort_cfg = json.loads((pipe.parent / 'dsn' / 'hpc' / 'Config' / 'config_dup15div35_cohort.davinci.json').read_text())
    assert d['class_names'] == cohort_cfg['cohort']['class_names']
