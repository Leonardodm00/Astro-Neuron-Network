"""SPEC Block 24, the page, the entry point, the job and its launcher: the points
settled by amendment 1 (2026-12-22) and what they touch. The refusals of a kept
export (F1), an unusable simulation or recording (F2), the limit of the rate rows
(F6), the notes from the settings in use (F7), the shaded spans (F9), the rule of
waiting (S3), the reliability of a window (S8). Written from the amended text; the
campaign is the one of test_spec_block24_window_figures.py, whose runs each hold
their own number of spikes. The entry point is run in this process with its own
drawing function wrapped, so that what stands on each page can be read back. A
finding that is still there shows as XFAIL with its number in the report of this run.
Pure ASCII, LF line endings.
"""
import csv
import dataclasses
import json
import shutil
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pytest
from numpy.testing import assert_allclose

import make_window_figures as MW
import spec_world as SW
from config import Config, IFRConfig, PageConfig
from containers import NormalisedIFR, PageData, PageRow, SpikeWindow, Zooms
from test_spec_block24_region_export import build, each
from test_spec_block24_window_figures import JOB, T, WELLS, WINDOWS, pages, world

LAUNCHER = SW.COMPARE / 'launch_window_figures.sh'
FILE = {k: '%s/w%02d_%s_region%d_window%d.png' % (WELLS[k[0]][0], k[0], WELLS[k[0]][1], k[1], k[2]) for k in WINDOWS}


def rows_of(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh))


def mea_file(root, set_id):
    sweep = [r['sweep_dir'] for r in rows_of(root / 'camp' / 'replay_index.csv') if r['set_id'] == set_id][0]
    return root / 'camp' / 'mea' / sweep / 'topo_00000' / 'mea_iter_00000.npz', root / 'camp' / sweep / 'topo_00000'


def rewrite(path, **change):
    with np.load(path) as z:
        d = {k: z[k] for k in z.files}
    d.update(change)
    np.savez(path, **d)


class Seen:
    """What a run of the entry point drew: {file: (page, texts per axis, texts of the figure)}."""

    def __init__(self, monkeypatch, capsys):
        self.pages, self.capsys = {}, capsys
        real = MW.page_plotting.window_page

        def spy(page, cfg):
            fig = real(page, cfg)
            fig.canvas.draw()
            box = fig.get_window_extent()
            self.last = dict(page=page, axes=[[t.get_text() for t in a.texts] for a in fig.axes],
                             lines=[sum(len(ln.get_xdata()) for ln in a.lines) for a in fig.axes],
                             figure=[t.get_text() for t in fig.texts],
                             outside=[t.get_text()[:60] for t in fig.texts
                                      if t.get_window_extent().x1 > box.x1 or t.get_window_extent().y0 < box.y0])
            self.pages[page.title] = self.last
            return fig
        monkeypatch.setattr(MW.page_plotting, 'window_page', spy)

    def run(self, root, out, *more):
        code = MW.main(['--campaign', str(root / 'camp'), '--recordings', str(root / 'recorded'), '--dataset', str(root / 'ds.json'),
                        '--out', str(out)] + list(more))
        text = self.capsys.readouterr().out
        name = out / ('window_pages_only.csv' if '--only' in more else 'window_pages.csv')
        return code, text, (rows_of(name) if name.exists() and name.stat().st_size > 1 else [])

    def of(self, key):
        """The page of a window: its title names the well, the region and the window."""
        hit = [p for t, p in self.pages.items() if ' well %s, region %d, window %d ' % (WELLS[key[0]][1], key[1], key[2]) in t]
        assert len(hit) == 1, (key, list(self.pages))
        return hit[0]


@pytest.fixture()
def seen(monkeypatch, capsys):
    return Seen(monkeypatch, capsys)


# ------------------------------------------- F2: a simulation that is missing ---

# one cause per window, in the order of WINDOWS; the last two are the wells' runs
CAUSES = ('not in the index', 'not ok', 'no virtual-MEA file', 'MEA file cut', 'four electrodes', 'another length')


def damaged(root):
    def change(runs):
        of = {r['set_id']: r for r in runs}
        of['window:row=1']['status'] = 'failed'
        of['window:row=2']['mea'] = False
        return [r for r in runs if r['set_id'] != 'window:row=0']
    planted = world(root, change)
    f, _ = mea_file(root, 'window:row=3')
    f.write_bytes(f.read_bytes()[:700])
    f, _ = mea_file(root, 'window:row=4')
    rewrite(f, electrode_centers=np.zeros((4, 2), dtype=np.float32), det_t=np.float32([1.0, 2.0]), det_ch=np.int32([0, 3]))
    _, topo = mea_file(root, 'window:row=5')
    (topo / 'topology_meta.json').write_text(json.dumps({'Nn': 5, 'simtime_s': 60.0}))
    return planted


def test_every_cause_of_a_missing_simulation(seen, tmp_path):
    """Each cause leaves the page drawn with the recording and the well's run; the three
    rows of that simulation and the table say why; q counts it; exit 1."""
    planted = damaged(tmp_path)
    code, text, table = seen.run(tmp_path, tmp_path / 'out')
    assert code == 1 and len(table) == len(WINDOWS) == len(seen.pages) == 6
    assert text.strip().splitlines()[-1] == '[pages] wrote 6 page(s) of 6 window(s); 6 with a missing simulation; table %s' % (
        tmp_path / 'out' / 'window_pages.csv')
    said = []
    for r, key, cause in zip(table, WINDOWS, CAUSES):
        assert (int(r['well']), int(r['subregion']), int(r['window_idx'])) == key and r['file'] == FILE[key]
        assert (tmp_path / 'out' / r['file']).stat().st_size > 20000
        assert r['window_status'] not in ('ok', '') and r['well_status'] == 'ok' and r['window_rate_hz'] == '', cause
        assert float(r['recording_rate_hz']) == pytest.approx(planted[('recording', key)][0].size / (9 * T), rel=1e-5)
        assert float(r['well_rate_hz']) == pytest.approx(planted[('well', key[0])][0].size / (9 * T), rel=1e-5)
        p = seen.of(key)
        for b in range(3):
            why = p['axes'][4 * b + 1]
            assert any(x.startswith('no simulation') for x in why) and p['lines'][4 * b + 1] == 0, (cause, why)
        assert p['lines'][0] == planted[('recording', key)][0].size and p['lines'][2] == planted[('well', key[0])][0].size
        said.append([x for x in p['axes'][1] if x.startswith('no simulation')][0])
    status = [r['window_status'] for r in table]                               # the last two are one clause of the entry
    assert len(set(status[:5])) == 5 and status[4] == status[5] and len(set(said)) == 6
    assert '4 electrodes' in said[4] and '60 s' in said[5]
    assert table[0]['window_set'] == '' and table[3]['window_set'] == 'window:row=3'


def test_a_wells_run_that_cannot_be_read(seen, tmp_path):
    """It is missing on each page of its well, and only there."""
    world(tmp_path)
    _, topo = mea_file(tmp_path, 'well:well=7')
    (topo / 'iter_00000.npz').write_bytes(b'PK')
    code, text, table = seen.run(tmp_path, tmp_path / 'out')
    assert code == 1 and '; 2 with a missing simulation;' in text.strip().splitlines()[-1]
    for r, key in zip(table, WINDOWS):
        assert (r['well_status'] == 'ok') == (key[0] != 7) and r['window_status'] == 'ok'
        assert any(x.startswith('no simulation') for x in seen.of(key)['axes'][2]) == (key[0] == 7)


def test_the_reason_of_an_unusable_run_can_be_found(seen, tmp_path):
    """The rows and the table "say why". A virtual-MEA file of another run (another
    seed_run) is readable; Block 16 refuses it with a message that names the file and the
    two seeds. Is it on the page, in the table or in the output?"""
    world(tmp_path)
    f, _ = mea_file(tmp_path, 'window:row=2')
    rewrite(f, seed_run=np.int64(424242))
    code, text, table = seen.run(tmp_path, tmp_path / 'out')
    assert code == 1 and table[2]['window_status'] != 'ok'
    said = ' '.join(seen.of(WINDOWS[2])['axes'][1]) + ' '.join(table[2].values()) + text
    if 'seed' not in said and str(f) not in said:
        pytest.xfail('finding F15: "%s", status %r; the seeds and the file are named nowhere'
                     % ([x for x in seen.of(WINDOWS[2])['axes'][1] if x.startswith('no simulation')][0], table[2]['window_status']))
    assert 'cannot be read' not in said


def cut(path):
    path.write_bytes(path.read_bytes()[:300])


@pytest.mark.parametrize('lost', [(0,), (2,), (0, 5)])
def test_a_recording_that_cannot_be_read(seen, tmp_path, lost):
    """No page, one line with the page's name and the reason, an empty `file` in the
    table; the others are drawn; exit 1. The first window of the index is no exception."""
    world(tmp_path)
    where = tmp_path / 'recorded'
    for n, i in enumerate(lost):
        w, s, j = WINDOWS[i]
        f = where / ('w%d' % w) / ('s%d_win%d.npz' % (s, j))
        f.unlink() if n else cut(f)
    code, text, table = seen.run(tmp_path, tmp_path / 'out')
    lines = text.strip().splitlines()
    assert code == 1 and lines[-1].startswith('[pages] wrote %d page(s) of 6 window(s); 0 with a missing simulation; ' % (6 - len(lost)))
    no = [x for x in lines if x.startswith('[pages] no page for ')]
    assert len(no) == len(lost)
    for x, i in zip(no, lost):
        head = '[pages] no page for %s: ' % FILE[WINDOWS[i]]
        assert x.startswith(head) and len(x) > len(head)
    assert len(table) == 6 and [r['file'] for r in table] == ['' if i in lost else FILE[k] for i, k in enumerate(WINDOWS)]
    assert {str(p.relative_to(tmp_path / 'out')) for p in (tmp_path / 'out').rglob('*.png')} == {
        FILE[k] for i, k in enumerate(WINDOWS) if i not in lost}
    # the table keeps the columns and their values for the drawn pages
    full = [r for i, r in enumerate(table) if i not in lost]
    assert all(r['window_status'] == r['well_status'] == 'ok' and float(r['zoom1_to_s']) - float(r['zoom1_from_s']) == 20.0 for r in full)


def test_a_page_that_can_no_longer_be_drawn(tmp_path):
    """"A window whose recorded file cannot be read has no page", also where an earlier
    run drew one: APPLY_WINDOW_REPLAYS.txt W6 counts the files of the folder."""
    world(tmp_path)
    out, key = tmp_path / 'out', WINDOWS[3]
    assert pages(tmp_path, out)[0].returncode == 0
    cut(tmp_path / 'recorded' / ('w%d' % key[0]) / ('s%d_win%d.npz' % key[1:]))
    r, table = pages(tmp_path, out)
    assert r.returncode == 1 and table[3]['file'] == '' and '[pages] no page for %s: ' % FILE[key] in r.stdout
    if (out / FILE[key]).exists():
        pytest.xfail('finding F18: "no page for %s" and the page of the earlier run is still there (%d files, 5 written)'
                     % (FILE[key], len(list(out.rglob('*.png')))))


def test_workers_and_repeats_with_damaged_inputs(tmp_path):
    damaged(tmp_path)
    cut(tmp_path / 'recorded' / 'w16' / 's0_win2.npz')
    out = [tmp_path / x for x in 'abc']
    res = [pages(tmp_path, o, *more) for o, more in zip(out, ([], ['--workers', '2'], []))]
    assert [r.returncode for r, _ in res] == [1, 1, 1] and all('Traceback' not in r.stderr for r, _ in res)
    names = sorted(str(p.relative_to(out[0])) for p in out[0].rglob('*') if p.is_file())
    assert len(names) == 6                                                    # five pages and the table
    for o in out[1:]:
        assert names == sorted(str(p.relative_to(o)) for p in o.rglob('*') if p.is_file())
        assert all((o / n).read_bytes() == (out[0] / n).read_bytes() for n in names)


def test_a_refused_start_draws_nothing(tmp_path):
    """An index without a window; a campaign with two run seeds per set: exit 2."""
    world(tmp_path / 'a')
    p = tmp_path / 'a' / 'recorded' / 'recorded_windows_index.csv'
    p.write_text(p.read_text().splitlines()[0] + '\n')
    world(tmp_path / 'b')
    p = tmp_path / 'b' / 'camp' / 'replay_index.csv'
    rows = rows_of(p)
    SW.Cohort._csv(p, list(rows[0]), [list(dict(r, iter_idx=s, seed_run=int(r['seed_run']) + 500 * s).values()) for r in rows for s in (0, 1)])
    for x in 'ab':
        r, table = pages(tmp_path / x, tmp_path / x / 'out')
        assert r.returncode == 2 and table is None and 'Traceback' not in r.stderr, r.stdout + r.stderr[-500:]
        assert 'ERROR' in r.stdout and not list((tmp_path / x).glob('out/**/*.png'))


def test_only_draws_and_lists_its_pages(tmp_path):
    """--only TEXT: the pages whose path holds TEXT, their own table; the full table and
    the other pages of an earlier run stay as they were."""
    world(tmp_path)
    out = tmp_path / 'out'
    assert pages(tmp_path, out)[0].returncode == 0
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in out.rglob('*') if p.is_file()}
    r, table = pages(tmp_path, out, '--only', 'plate2013/w07', 'w16_B3')
    want = [FILE[k] for k in WINDOWS if k[0] in (7, 16)]
    assert r.returncode == 0 and [x['file'] for x in rows_of(out / 'window_pages_only.csv')] == want
    for p, (b, t) in before.items():
        assert p.read_bytes() == b                                            # redrawn or not, the same bytes
        if str(p.relative_to(out)) not in want:
            assert p.stat().st_mtime_ns == t
    assert '[pages] wrote 3 page(s) of 6 window(s); 0 with a missing simulation;' in r.stdout


# --------------------------------------------------- the job: its exit status ---

def job(root, **over):
    kw = dict(REPO_DIR=SW.COMPARE, CAMPAIGN=root / 'camp', DATASET=root / 'ds.json', RECORDINGS=root / 'recorded', SKIP_CONDA=1, WORKERS=2)
    kw.update(over)
    r = SW.run(['bash', JOB], **kw)
    return r, r.stdout.strip().splitlines()[-1]


@pytest.mark.parametrize('what,want', [('every page', 0), ('a missing simulation', 1), ('a recording lost', 1), ('ONLY one page', 0)])
def test_exit_status_of_the_job(tmp_path, what, want):
    world(tmp_path)
    if what == 'a missing simulation':
        mea_file(tmp_path, 'well:well=2')[0].unlink()
    if what == 'a recording lost':
        cut(tmp_path / 'recorded' / 'w7' / 's1_win0.npz')
    r, last = job(tmp_path, ONLY='w16_B3_region0' if what == 'ONLY one page' else '')
    assert r.returncode == want, r.stdout[-600:]
    assert last == '[pages-job] export exit 0, pages exit %d, pages in %s' % (want, tmp_path / 'camp' / 'window_pages')


@pytest.mark.parametrize('what', ['ONLY names no page', 'no recording can be read', 'the folder of the pages cannot be made',
                                  'an index without a window'])
def test_no_page_is_exit_3(tmp_path, what):
    """"exit 0, 1 (...), 2 (a refused start), 3 (no page)"."""
    world(tmp_path)
    if what == 'no recording can be read':
        for f in (tmp_path / 'recorded').rglob('*.npz'):
            cut(f)
    if what == 'an index without a window':
        p = tmp_path / 'recorded' / 'recorded_windows_index.csv'
        p.write_text(p.read_text().splitlines()[0] + '\n')
    out = tmp_path / 'camp' / 'window_pages'
    if what.startswith('the folder'):
        out.write_text('a file')
    r, last = job(tmp_path, OUT=out, ONLY='plate2031' if what.startswith('ONLY') else '')        # a slip for plate2013
    assert not list((tmp_path / 'camp').rglob('*.png'))
    if r.returncode in (0, 1):
        pytest.xfail('finding F12: %s: no page is drawn and the job exits %d, "%s"' % (what, r.returncode, last[:49]))
    assert r.returncode == 3


# ------------------------------------------- F1: the refusals of a kept export ---

def test_a_kept_export_repeats_its_refusals(tmp_path):
    """Two of three wells refused: the second run skips the export, prints the two lines
    of the report again, says "export exit 1" and exits 1; so does a run with ONLY on
    the good well. After the tables are mended and the folder removed: exit 0."""
    c = build(tmp_path / 'c')
    p = tmp_path / 'c' / 'regions' / 'windows.csv'
    good = p.read_bytes()
    rows = rows_of(p)
    each({'well': 2, 'window_idx': 0}, mbar=lambda x: repr(float(x) * 1.01))(rows)
    each({'well': 3, 'window_idx': 1}, n_fired=lambda x: str(int(x) - 1))(rows)
    SW.Cohort._csv(p, list(rows[0]), [list(r.values()) for r in rows])
    runs = [dict(set_id='well:well=%d' % w, kind='well', well=w, condition=c.wells[w][0], sub=-1, win=-1, t=[0.5, 1.0], ch=[0, 3])
            for w in (1, 2, 3)]
    runs += [dict(set_id='window:row=%d' % i, kind='window', well=w, condition=c.wells[w][0], sub=s, win=j, t=[0.5], ch=[1])
             for i, (w, s, j) in enumerate(c.kept)]
    SW.write_campaign(tmp_path / 'camp', runs, 2.0)
    kw = dict(DATASET=c.dataset(), RECORDINGS='')
    first, last = job(tmp_path, **kw)
    said = [x for x in first.stdout.splitlines() if 'REFUSED' in x]
    assert first.returncode == 1 and len(said) == 2 and last.startswith('[pages-job] export exit 1, pages exit 0, ')
    for more in ({}, dict(ONLY='w01')):
        again, last = job(tmp_path, **kw, **more)
        assert again.returncode == 1 and last.startswith('[pages-job] export exit 1, pages exit 0, ')
        assert [x for x in again.stdout.splitlines() if 'REFUSED' in x] == said and 'export skipped' in again.stdout
    p.write_bytes(good)
    shutil.rmtree(tmp_path / 'camp' / 'recorded_windows')
    for _ in range(2):
        r, last = job(tmp_path, **kw)
        assert r.returncode == 0 and last.startswith('[pages-job] export exit 0, pages exit 0, ') and 'REFUSED' not in r.stdout
    assert len(list((tmp_path / 'camp' / 'window_pages').rglob('*.png'))) == len(c.kept)


# ------------------------------------------------- S3: what the launcher waits for ---

@pytest.mark.parametrize('third,queued,index,after,want', [
    ('13.x', True, False, '', '13.x'), ('13.x', True, True, '', '13.x'),       # known to qstat: waits, index or not
    ('13.x', False, True, '', None), ('13.x', False, False, '', 'refused'),
    ('none', False, True, '', None), ('none', False, False, '', 'refused'),     # wr_post was refused (Block 23, F10)
    ('13.x', True, True, '77.x', '77.x'), ('none', False, False, '77.x', '77.x'),
    (None, False, True, '', None), (None, False, False, '', 'refused')])        # no PROVENANCE file at all
def test_the_rule_of_waiting(stubs, tmp_path, third, queued, index, after, want):
    camp, log = tmp_path / 'camp', tmp_path / 'qsub.log'
    camp.mkdir()
    if third:
        (camp / 'PROVENANCE_20261222T100000Z-aa.txt').write_text('tag            : t\njobs           : 11.x 12[].x %s\nsha256         :\n' % third)
    if index:
        (camp / 'replay_index.csv').write_text('set_id\n')
    r = SW.run(['bash', LAUNCHER], cwd=tmp_path, **SW.with_stubs(stubs, log, CAMPAIGN=camp, AFTER=after, STUB_QUEUE='11.x 13.x' if queued else '11.x'))
    calls = SW.qsub_calls(log)
    if want == 'refused':
        assert r.returncode == 4 and calls == []
        return
    assert r.returncode == 0 and len(calls) == 1, r.stderr
    assert (SW.opt(calls[0], '-W') if '-W' in calls[0] else None) == (None if want is None else 'depend=afterany:' + want)


# ---------------------------------------------------- the page: F6, F7, F9, S8 ---

def trace(*peaks, base=1.0, width=1):
    """x = base with peaks (bin, height, width in bins)."""
    x = np.full(18000, base)
    for k, h, n in peaks:
        x[k:k + n] = h
    return NormalisedIFR((np.arange(18000) + 0.5) * 0.01, x, 9, 0.01)


def drawn(rec, win, well, foot='', zooms=Zooms((60.0, 80.0), (69.0, 71.0), False)):
    s = SpikeWindow(np.array([0.5, 65.0, 70.0]), np.array([0, 4, 8]), 9, T)
    row = [PageRow(s, x, 'n') for x in (rec, win, well)]
    return MW.page_plotting.window_page(PageData('t', *row, zooms, T, foot), PageConfig())


@pytest.mark.parametrize('rec,win,well', [
    (trace(), trace(), trace()),                                               # flat: 1.05 < 2
    (trace((100, 1.9, 400)), trace(), trace()),                                # 1.05 x 1.9 = 1.995 < 2
    (trace((100, 1.92, 400)), trace(), trace()),                               # 2.016: just above 2
    (trace((100, 6.0, 400)), trace((5, 7.5, 200)), trace()),                   # broad bursts: the largest value rules
    (trace(), trace((5, 7.5, 200)), trace()),                                  # the largest quantile is the window's set's
    (trace(), trace(), trace((5, 7.5, 200), (9000, 40.0, 3))),                 # and here the well's set's, with a cut peak
    (trace((100, 6.0, 400)), trace(), trace((9000, 40.0, 3))),                 # a narrow peak of the well's set: cut
    (trace((100, 1.5, 400)), trace((50, 9.0, 1)), trace()),                    # cut, limit 1.05 x 1.5 x 1.5 = 2.36
    (trace((100, 1.2, 400)), trace((50, 9.0, 1)), trace()),                    # cut, and the limit is 2
    (trace((100, 5.0, 30)), trace((50, 7.2, 5)), trace()),                     # 7.2 < 1.5 x 5: nothing cut
])
def test_the_limit_of_the_rate_rows(rec, win, well):
    """max(1.05 y, 2), y = min(largest value, 1.5 x the largest 0.999 quantile); what is cut
    is said with the largest value, once; nothing is said otherwise."""
    x = [t.x for t in (rec, win, well)]
    top = max(v.max() for v in x)
    want = max(1.05 * min(top, 1.5 * max(np.quantile(v, 0.999) for v in x)), 2.0)
    fig = drawn(rec, win, well)
    try:
        for b in range(3):
            assert_allclose(fig.axes[4 * b + 3].get_ylim(), (0.0, want), rtol=1e-12)
        said = [t.get_text() for a in fig.axes for t in a.texts if 'cut' in t.get_text()]
        assert (len(said) == 1 and '%.0f' % top in said[0]) if top > want else said == []
    finally:
        plt.close(fig)


def test_each_zooms_span_is_shaded_and_joined():
    """In each row of a block the span of the next zoom is shaded over the row's whole
    height, in the colour of the wedge that leads to the block below; the last block has
    no shaded span."""
    z = Zooms((40.0, 60.0), (57.3, 59.3), True)
    fig = drawn(trace(), trace(), trace(), zooms=z)
    try:
        wedges = [a for a in fig.artists if isinstance(a, matplotlib.patches.Polygon)]
        assert len(wedges) == 2
        for b, span in enumerate((z.long, z.short)):
            colour = mcolors.to_hex(wedges[b].get_facecolor())
            for a in fig.axes[4 * b:4 * b + 4]:
                assert len(a.patches) == 1
                q = a.patches[0].get_extents().transformed(a.transData.inverted())
                assert_allclose(sorted((q.x0, q.x1)), span, atol=1e-6)
                pix = a.patches[0].get_window_extent()
                assert_allclose((pix.y0, pix.y1), (a.get_window_extent().y0, a.get_window_extent().y1), atol=0.51)
                assert mcolors.to_hex(a.patches[0].get_facecolor()) == colour
        assert all(len(a.patches) == 0 for a in fig.axes[8:12])
    finally:
        plt.close(fig)


NOT_USED = 'window not used (flagged or contaminated)'


def flag(root, set_id, text=NOT_USED):
    """The reliability of a set, as Block 15 writes it into replay_index.csv."""
    p = root / 'camp' / 'replay_index.csv'
    rows = rows_of(p)
    for r in rows:
        r['reliability'] = text if r['set_id'] == set_id else ''
    SW.Cohort._csv(p, list(rows[0]), [list(r.values()) for r in rows])


def test_the_notes_of_a_page(seen, tmp_path):
    """The foot says what a row and the pooled rate are with the settings in use, names
    the two sets and their folders, and the reliability of the one window that has one;
    the table has it too. Nothing leaves the page."""
    world(tmp_path)
    flag(tmp_path, 'window:row=3')
    code, _, table = seen.run(tmp_path, tmp_path / 'out')
    assert code == 0 and [r['reliability'] for r in table] == ['', '', '', NOT_USED, '', '']
    sweep = {r['set_id']: r['sweep_dir'] for r in rows_of(tmp_path / 'camp' / 'replay_index.csv')}
    for i, key in enumerate(WINDOWS):
        p = seen.of(key)
        foot = [t for t in p['figure'] if 'Rows of a raster' in t]
        assert len(foot) == 1 and p['outside'] == []
        assert 'the nine electrodes' in foot[0] and '10 ms bins, 20 ms Gaussian' in foot[0]
        for s in ('window:row=%d' % i, 'well:well=%d' % key[0]):
            assert s in foot[0] and sweep[s] in foot[0]
        assert (NOT_USED in foot[0]) == (i == 3) and 'nan' not in foot[0].lower().split()


def test_the_notes_follow_the_settings(seen, monkeypatch, tmp_path):
    """Another bin and Gaussian width in IFRConfig, another number of electrodes in the
    data: the page is drawn with them and its notes say them."""
    world(tmp_path)
    monkeypatch.setattr(MW, 'Config', lambda: dataclasses.replace(Config(), ifr=IFRConfig(bin_s=0.05, sigma_bins=3.0)))
    for r in rows_of(tmp_path / 'camp' / 'replay_index.csv'):
        rewrite(mea_file(tmp_path, r['set_id'])[0], electrode_centers=np.zeros((12, 2), dtype=np.float32))
    for f in (tmp_path / 'recorded').rglob('*.npz'):
        rewrite(f, n_electrodes=12)
    code, _, table = seen.run(tmp_path, tmp_path / 'out')
    assert code == 0 and len(table) == 6
    for p in seen.pages.values():
        foot = [t for t in p['figure'] if 'Rows of a raster' in t][0]
        assert 'the 12 electrodes' in foot and '50 ms bins, 150 ms Gaussian' in foot
        assert p['page'].recording.trace.x.size == 3600 and any('of 12 fired' in x for x in p['axes'][0])


def test_another_image_format(seen, monkeypatch, tmp_path):
    """Swappability: the format and the resolution are settings of PageConfig alone."""
    world(tmp_path)
    monkeypatch.setattr(MW, 'Config', lambda: dataclasses.replace(Config(), page=PageConfig(image_format='pdf', dpi=60)))
    code, text, table = seen.run(tmp_path, tmp_path / 'out')
    want = [f[:-3] + 'pdf' for f in FILE.values()]
    assert code == 0 and [r['file'] for r in table] == want and '[pages] wrote 6 page(s)' in text
    assert all((tmp_path / 'out' / f).read_bytes()[:5] == b'%PDF-' for f in want)


def test_the_longest_foot_stays_on_the_page(seen, tmp_path):
    """The names of the real campaign at their longest (window:row=275, folder 0291, a
    three-digit well) beside the reliability."""
    world(tmp_path)
    p = tmp_path / 'camp' / 'replay_index.csv'
    text = p.read_text().replace('window:row=3', 'window:row=275').replace('well:well=7', 'well:well=107')
    p.write_text(text)
    flag(tmp_path, 'window:row=275')
    code, _, _ = seen.run(tmp_path, tmp_path / 'out')
    q = seen.of(WINDOWS[3])
    foot = [t for t in q['figure'] if 'Rows of a raster' in t][0]
    assert code == 0 and 'window:row=275' in foot and 'well:well=107' in foot and NOT_USED in foot and q['outside'] == []


# ------------------------------------------------------- Block 17 beside it ---

def test_figure_b_refuses_a_hierarchys_campaign(tmp_path):
    """Block 16, 2026-12-22: Figure B takes the kinds J and S only and refuses 'window'
    and 'well'; with the launcher's FIG_ARGS the statistics table is written."""
    world(tmp_path)
    prog = SW.COMPARE / 'make_replay_figures.py'
    base = [sys.executable, prog, '--campaign', tmp_path / 'camp', '--mea', tmp_path / 'camp' / 'mea', '--no_fig_a']
    r = SW.run(base + ['--out', tmp_path / 'b'])
    assert r.returncode != 0 and 'ValueError' in r.stderr and not list((tmp_path / 'b').glob('figB*'))
    r = SW.run(base + ['--no_fig_b', '--out', tmp_path / 's'])
    assert r.returncode == 0, r.stderr[-500:]
    stats = rows_of(tmp_path / 's' / 'replay_ifr_stats.csv')
    assert sorted({x['source'] for x in stats}) == ['well', 'window'] and len(stats) == len(WINDOWS) + len(WELLS)
