"""SPEC Block 24, the recorded windows: the points settled by amendment 1
(2026-12-22) and what they touch. A table value that is not a number (F4), a spike
on the closing edge of the recording (F5), the export written in <out>.part and
renamed when complete (F8). Written from the amended text; the fixtures are those of
test_spec_block24_region_export.py. A finding that is still there shows as XFAIL
with its number in the report of this run (F11 and following).
Pure ASCII, LF line endings.
"""
import json
import sys
import time

import numpy as np
import pytest

import spec_world as SW
from loading import load_recorded_window, read_recorded_index
from test_spec_block24_region_export import (build, cohort, copy, each, export, index_of,  # noqa: F401
                                             planted_windows, refused)

JOB = SW.COMPARE / 'submit_window_figures.sh'


# ------------------------------------------- F4: a value that is not a number ---

def member(k, text):
    """The k-th of a ';' list replaced."""
    def f(cell):
        v = cell.split(';')
        v[k] = text
        return ';'.join(v)
    return f


def set_T_rec(c, text):
    c.manifest['wells'][2]['T_rec'] = float('nan') if text == 'nan' else text
    c.save_manifest()


# where the value stands -> (the check it enters, how to put it there for well 2)
VALUES = {
    'cls in patches.csv': ('x1', lambda c, t: c.table('patches.csv', each({'well': 2}, cls=lambda _: t))),
    'cls in hier_windows.csv': ('x1', lambda c, t: c.table('hier_windows.csv', each({'well': 2}, cls=lambda _: t))),
    'T_rec in the manifest': ('x1', set_T_rec),
    'member_mfrs in patches.csv': ('x2', lambda c, t: c.table('patches.csv', each({'well': 2, 'rank': 0}, member_mfrs=member(3, t)))),
    'mbar in windows.csv': ('x3', lambda c, t: c.table('windows.csv', each({'well': 2, 'rank': 0, 'window_idx': 1}, mbar=lambda _: t))),
    'n_fired in windows.csv': ('x3', lambda c, t: c.table('windows.csv', each({'well': 2, 'rank': 0, 'window_idx': 1}, n_fired=lambda _: t))),
}


@pytest.mark.parametrize('text', ['nan', '', 'abc'])
@pytest.mark.parametrize('where', sorted(VALUES))
def test_a_value_that_is_not_a_number_fails_its_check(copy, tmp_path, where, text):     # noqa: F811
    """"A value of the tables that is not a number fails the check it enters (x1 to
    x3)", and "a well that fails one is refused [...], the others go on"."""
    check, put = VALUES[where]
    put(copy, text)
    r = export(copy.dataset(), tmp_path / 'try')
    assert r.returncode != 0 and 'Traceback' not in r.stderr, 'accepted, or a crash: ' + r.stdout[-300:]
    if r.returncode == 2:
        said = [x for x in r.stdout.splitlines() if x.startswith('ERROR')][0]
        assert not (tmp_path / 'try').exists()
        pytest.xfail('finding F11: %s = %r stops the whole export, exit 2: "%s"' % (where, text, said[:80]))
    # a text of the manifest is refused with the reader's own message, without the check's name
    refused(copy, tmp_path, [2], check if (where, text) not in (('T_rec in the manifest', 'abc'), ('T_rec in the manifest', '')) else '')


# --------------------------------------------------- F5: the closing edge ---

def closed_last_bin(c, regions):
    """The tables and the bank as SBI's numpy.histogram on the edges k w, k = 0 .. K:
    a spike at t = K w is in the last bin."""
    keep = SW.bin_of
    try:
        SW.bin_of = lambda t, K: np.minimum(keep(t, K), np.where(np.asarray(t) <= K * SW.W_S, K - 1, K))
        return c.region_tables(regions)
    finally:
        SW.bin_of = keep


def test_the_closing_edge_of_the_recording(tmp_path):
    """fs 10000 Hz, 60,001 samples: K w = 6 s is sample 60,000 and the third window
    ends there. Two electrodes of region 0 spike on it, and nothing else of that region
    lies on an edge in that window (x5 then has only the closing edge to allow for).
    The well is accepted; the spike is in no window, since t = T is outside [0, T);
    every other planted spike, those of region 1 on the edges 2 s and 4 s included, is
    exported once, in the window it opens."""
    c = build(tmp_path / 'c', fs=10000.0, n=60001)
    assert (c.K, c.W, c.n_win) == (600, 200, 3)
    r0, r1 = c.regions[1]
    for e in r0:
        i = c.planted[1][e]
        i = i[(i < 40000) | (i % 100 != 0)]
        c.planted[1][e] = np.append(i, 60000) if e in (r0[0], r0[5]) else i
        c.write_raster(1, e)
    for e in (r1[1], r1[7]):
        c.planted[1][e] = np.unique(np.concatenate([c.planted[1][e], [20000, 40000]]))
        c.write_raster(1, e)
    kept = closed_last_bin(c, c.regions)
    c.hier_windows(kept)
    r = export(c.dataset(), tmp_path / 'o')
    assert r.returncode == 0, r.stdout[-900:]
    seen = {0: [], 1: []}
    for row in read_recorded_index(str(tmp_path / 'o')).to_dict('records'):
        w, s, j = row['well'], row['subregion'], row['window_idx']
        x = load_recorded_window(row, str(tmp_path / 'o')).spikes
        got = {(int(k), int(round((t + 2.0 * j) * c.fs))) for t, k in zip(x.t, x.ch)}
        assert got == planted_windows(c, w, s, j) and x.t.size == len(got) == row['n_spikes'], (w, s, j)
        assert row['rate_hz'] == pytest.approx(x.t.size / 18.0, rel=1e-12)
        if w == 1:
            seen[s] += [i for _, i in got]
    assert 60000 not in seen[0] + seen[1] and seen[1].count(20000) >= 2 and seen[1].count(40000) >= 2


def test_x5_still_refuses_what_lies_off_the_edges(copy, tmp_path):                   # noqa: F811
    """The slack given to the two ends must not open x3 or x4: a bank and tables in
    which one spike of the last bin is missing are refused."""
    def edit(z):
        i = int(np.flatnonzero((z['well'] == 2) & (z['window_idx'] == 2))[0])
        z['x'][i, -1] *= 0.5
    copy.bank(edit)
    refused(copy, tmp_path, [2], 'x4')


# --------------------------------- F8: written beside, renamed when complete ---

# Runs the export's main() with a hook before the n-th well: what a kill by the
# walltime, or a second job, meets. The module itself is not changed.
DRIVE = r'''
import os, signal, subprocess, sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
import export_region_windows as E
real, count = E.export_well, [0]
def hook(t, out):
    count[0] += 1
    if count[0] == int(os.environ['HOOK_AT']):
        exec(os.environ['HOOK'])
    return real(t, out)
E.export_well = hook
sys.exit(E.main(sys.argv[2:]))
'''


def driven(at, hook, dataset, out):
    return SW.run([sys.executable, '-c', DRIVE, SW.COMPARE, '--dataset', dataset, '--out', out], HOOK_AT=at, HOOK=hook,
                  timeout=120)


def files(folder):
    return sorted(str(p.relative_to(folder)) for p in folder.rglob('*') if p.is_file())


def test_an_export_killed_between_two_wells(cohort, tmp_path):                       # noqa: F811
    """Nothing is under <out> before the end; what the killed run left is replaced, and
    the next export is the one an undisturbed run gives."""
    ds, out = cohort.dataset(), tmp_path / 'rec'
    seen = tmp_path / 'seen.txt'
    r = driven(2, 'open(%r, "w").write(str(os.path.exists(%r))); os.kill(os.getpid(), signal.SIGKILL)' % (str(seen), str(out)), ds, out)
    assert r.returncode == -9 and seen.read_text() == 'False'
    part = tmp_path / 'rec.part'
    assert not out.exists() and (part / 'w1').is_dir() and not (part / 'recorded_windows_index.csv').exists()
    (part / 'w99').mkdir()                                                    # a well that is no longer in the tables
    (part / 'w99' / 's0_win0.npz').write_text('left')
    assert export(ds, out).returncode == 0 and not part.exists()
    assert export(ds, tmp_path / 'clean').returncode == 0
    assert files(out) == files(tmp_path / 'clean') and not (out / 'w99').exists()
    assert (out / 'recorded_windows_index.csv').read_bytes() == (tmp_path / 'clean' / 'recorded_windows_index.csv').read_bytes()


def test_the_job_goes_on_by_itself_after_a_killed_export(cohort, tmp_path):          # noqa: F811
    ds, camp = cohort.dataset(), tmp_path / 'camp'
    runs = [dict(set_id='well:well=%d' % w, kind='well', well=w, condition=cohort.wells[w][0], sub=-1, win=-1, t=[0.5, 1.0],
                 ch=[0, 3]) for w in (1, 2, 3)]
    runs += [dict(set_id='window:row=%d' % i, kind='window', well=w, condition=cohort.wells[w][0], sub=s, win=j, t=[0.5], ch=[1])
             for i, (w, s, j) in enumerate(cohort.kept)]
    SW.write_campaign(camp, runs, 2.0)
    r = driven(3, 'os.kill(os.getpid(), signal.SIGKILL)', ds, camp / 'recorded_windows')
    assert r.returncode == -9 and (camp / 'recorded_windows.part' / 'w2').is_dir()
    r = SW.run(['bash', JOB], REPO_DIR=SW.COMPARE, CAMPAIGN=camp, DATASET=ds, SKIP_CONDA=1, WORKERS=2)
    assert r.returncode == 0, r.stdout[-900:] + r.stderr[-500:]
    assert r.stdout.strip().splitlines()[-1].startswith('[pages-job] export exit 0, pages exit 0, pages in ')
    assert len(list((camp / 'window_pages').rglob('*.png'))) == len(cohort.kept) and not (camp / 'recorded_windows.part').exists()


def test_a_folder_that_holds_something_is_left_alone(cohort, tmp_path):              # noqa: F811
    out = tmp_path / 'rec'
    out.mkdir()
    (out / 'notes.txt').write_text('mine')
    r = export(cohort.dataset(), out)
    assert r.returncode == 2 and 'Traceback' not in r.stderr and str(out) in r.stdout
    assert files(out) == ['notes.txt'] and not (tmp_path / 'rec.part').exists()


@pytest.mark.parametrize('what', ['an empty folder', 'a link to an empty folder', 'a trailing slash'])
def test_absent_or_empty(cohort, tmp_path, what):                                    # noqa: F811
    """"--out must be absent or empty": these are, however the path is written."""
    out = tmp_path / 'rec'
    if what == 'an empty folder':
        out.mkdir()
    if what == 'a link to an empty folder':                                   # recorded_windows on a scratch disk
        (tmp_path / 'scratch').mkdir()
        out.symlink_to(tmp_path / 'scratch')
    r = export(cohort.dataset(), str(out) + '/' if what == 'a trailing slash' else out)
    if what == 'a link to an empty folder' and r.returncode == 1 and 'NotADirectoryError' in r.stderr:
        pytest.xfail('finding F13: every well is exported, then the rename fails with a traceback, exit 1, no index '
                     '(34226e4: exit 0)')
    assert r.returncode == 0, r.stdout[-500:] + r.stderr[-500:]
    assert len(index_of(out)) == len(cohort.kept) and not (tmp_path / 'rec.part').exists()


def test_an_existing_file_is_neither(cohort, tmp_path):                              # noqa: F811
    out = tmp_path / 'rec'
    out.write_text('mine')
    r = export(cohort.dataset(), out)
    assert r.returncode != 0 and out.read_text() == 'mine'
    if r.returncode == 1 and 'NotADirectoryError' in r.stderr:
        pytest.xfail('finding F13: a path that is a file is not refused at the start (exit 2) but after the whole '
                     'export, with a traceback')
    assert r.returncode == 2 and 'Traceback' not in r.stderr


def test_two_exports_at_once(cohort, tmp_path):                                      # noqa: F811
    """The pages' job submitted twice while the runs are queued: both copies wait for
    wr_post and start together. Here the second starts when the first is at its second
    well, and is still at its first when the first ends. "A folder with an index is a
    finished export": every file the index names must be there."""
    ds, out = cohort.dataset(), tmp_path / 'rec'
    go, log = tmp_path / 'go', tmp_path / 'second.log'
    # the second export, held inside its first well until the first has ended; when it is
    # refused at its start instead, the first goes on
    started = tmp_path / 'started'
    second = ('p = subprocess.Popen([sys.executable, "-c", open(%r).read(), sys.argv[1]] + sys.argv[2:], stdout=open(%r, "w"), '
              'stderr=subprocess.STDOUT, env=dict(os.environ, HOOK_AT="1", HOOK=%r))\n'
              'while not os.path.exists(%r) and p.poll() is None: time.sleep(0.02)'
              % (str(tmp_path / 'drive.py'), str(log),
                 'open(%r, "w").close()\nn = 0\nwhile not os.path.exists(%r) and n < 3000: time.sleep(0.02); n += 1'
                 % (str(started), str(go)), str(started)))
    (tmp_path / 'drive.py').write_text(DRIVE)
    first = driven(2, second, ds, out)
    listed = [r['file'] for r in index_of(out)] if (out / 'recorded_windows_index.csv').exists() else []
    lost = [f for f in listed if not (out / f).is_file()]
    go.touch()
    for _ in range(500):                                                      # let the second end before the folder goes
        if any(x in log.read_text() for x in ('[regions] wrote', 'Traceback')):
            break
        time.sleep(0.02)
    if lost:
        pytest.xfail('finding F14: the second export deleted <out>.part of the first; the first ended with exit %d, "%s", and its '
                     'index names %d of %d windows whose file is gone (34226e4 refused the second: --out is not empty)'
                     % (first.returncode, first.stdout.strip().splitlines()[-1], len(lost), len(listed)))
    assert not lost and (len(listed) == len(cohort.kept) or first.returncode != 0)


# ------------------------------------------------------------ what the report says ---

def test_a_refused_well_keeps_its_warning(copy, tmp_path):                           # noqa: F811
    """"The manifest's culture is compared with patches.csv's: a difference is a WARNING
    in the report": for a well refused by x2 (another recording) it is the best hint."""
    copy.manifest['wells'][2]['culture'] = 'Batch3_2013__ptrain_A9'
    copy.save_manifest()
    copy.table('patches.csv', each({'well': 2, 'rank': 0}, member_mfrs=lambda s: ';'.join(repr(float(x) * 1.5) for x in s.split(';'))))
    refused(copy, tmp_path, [2], 'x2')
    if 'WARNING' not in (tmp_path / 'o' / 'export_report.txt').read_text():
        pytest.xfail('finding F16: well 2 is refused at x2 and the report has no WARNING of its other culture name')


def test_a_rate_too_few_is_said(copy, tmp_path):                                     # noqa: F811
    """The reason of a refusal must name what is wrong: eight rates for nine electrodes."""
    copy.table('patches.csv', each({'well': 2, 'rank': 0}, member_mfrs=lambda s: ';'.join(s.split(';')[:8])))
    refused(copy, tmp_path, [2], 'x2')
    line = [x for x in (tmp_path / 'o' / 'export_report.txt').read_text().splitlines() if x.startswith('well 2 ')][0]
    if 'has 9 electrodes, expected 9' in line:
        pytest.xfail('finding F17: 8 values in member_mfrs are reported as "has 9 electrodes, expected 9"')
    assert '8' in line.split('REFUSED')[1]


# ----------------------------------------------- swappability: another region size ---

def test_a_data_set_with_other_regions_and_windows(tmp_path):
    """Directive 2: 4 electrodes per region and windows of 1.5 s, through the data set
    file alone."""
    c = SW.Cohort(tmp_path / 'c', [('plate1481', 'Batch2/1481/ptrain_A2'), ('plate2013', 'Batch3/2013/ptrain_A1')],
                  int(4.8 * SW.FS), t_win=1.5, seed=5)
    grid = [500 + k for k in range(8)]
    c.planted = [c.plant(grid, np.linspace(3.0, 9.0, 8)) for _ in range(2)]
    c.write_rasters()
    c.write_map_and_manifest()
    c.kept = c.region_tables({0: [grid[:4], grid[4:]], 1: [grid[2:6]]})
    c.hier_windows(c.kept)
    ds = c.dataset(n_electrodes=4)
    assert (c.W, c.n_win) == (150, 3) and len(c.kept) == 9
    r = export(ds, tmp_path / 'o', '--workers', '2')
    assert r.returncode == 0, r.stdout[-800:]
    for row in read_recorded_index(str(tmp_path / 'o')).to_dict('records'):
        x = load_recorded_window(row, str(tmp_path / 'o')).spikes
        key = (row['well'], row['subregion'], row['window_idx'])
        got = {(int(k), int(round((t + 1.5 * key[2]) * c.fs))) for t, k in zip(x.t, x.ch)}
        assert (x.n_channels, x.duration_s) == (4, 1.5) and got == planted_windows(c, *key)
        assert row['rate_hz'] == pytest.approx(x.t.size / 6.0, rel=1e-12)
    assert json.loads(ds.read_text())['n_electrodes'] == 4
