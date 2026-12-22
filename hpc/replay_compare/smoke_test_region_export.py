#!/usr/bin/env python3
"""Smoke test for export_region_windows.py (SPEC Block 24, D-023).

Raw wells of planted spikes, written as ptrain_<k>.mat rasters on an 8 x 8
grid: four wells on two plates (one with too few electrodes for a region),
8.1 s at 10110.09 Hz, windows of 2 s, one region silent in its last window.
The tables and the bank are made twice: by an implementation in this file
(plain loops, written from SPEC Block 24), and by SBI's own wt_bank.py.

Checks
    test_known_answer   every planted spike of a region's electrode inside a
                        window is exported once at its sample, and nothing else;
                        the windows, slots, times and rates of the index
    test_bank_by_sbi    the same export against the tables and the bank that
                        SBI's wt_bank.py writes from the same raw wells
    test_edges          fs 10000 Hz: every 100th sample lies on a bin edge; the
                        export passes (x5's rule), Block 16 reads the windows
    test_not_a_number   a NaN in member_mfrs, mbar or the manifest's T_rec, and a
                        NaN or a text in cls, member_mfrs, mbar or n_fired,
                        refuses its well alone and is named (final check F4, F11)
    test_closing_edge   a spike on the closing edge of the recording's last bin
                        does not refuse the well (F5)
    test_interrupted    what an interrupted export left in <out>.part is replaced;
                        <out> appears only when the export is finished (F8); a
                        <out>.part of an export that may be running is refused
                        and left alone (F14)
    test_two_exports    exports started together into one folder: one writes it,
                        whole, the others are refused (F14)
    test_out            --out a link to an empty folder, a file (F13)
    test_refusals       swapped raw folders (x2), a shifted raster (x3 or x4), a
                        changed bank row (x4), a missing raster (x2), a wrong
                        class (x1): that well refused, the others written, exit
                        1; tables that differ, a non-empty --out: exit 2;
                        another culture name: a warning only, also in the report
                        of a refused well (F16); too few rates are counted (F17)
    test_determinism    1 and 2 workers give the same index and windows
    test_dataset_file   datasets/dup15div35.json loads; its paths are those of
                        SBI's configuration (when that clone is there)
    test_bytes          pure ASCII, no CR

SBI's side needs two clones (else test_bank_by_sbi is skipped with the reason):
    SBI_PIPELINE_DIR  default /davinci-1/home/ldellamea/SBI_coarse/hpc/pipeline
    SBIX_DIR          default /davinci-1/home/ldellamea/repos/Sbi-extractor

Run
    cd hpc/replay_compare && python3 smoke_test_region_export.py     # about 20 s
Pure ASCII, LF line endings.
"""
import csv
import json
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import export_region_windows as E          # noqa: E402
import loading                             # noqa: E402
import smoke_runner                        # noqa: E402
from dataset import load_dataset           # noqa: E402

PIPE = os.environ.get('SBI_PIPELINE_DIR', '/davinci-1/home/ldellamea/SBI_coarse/hpc/pipeline')
SBIX = os.environ.get('SBIX_DIR', '/davinci-1/home/ldellamea/repos/Sbi-extractor')
GRID, W_SIZE, SIGMA, T_WIN = 8, 0.01, 0.02, 2.0
W = 200
CLASSES = ('plateA', 'plateB')
# (out_dir, raw folder, electrodes) in the manifest's order: well 0 has too few for a region
WELLS = (('plateA/Batch2_A/ptrain_A2', 'Batch2/A/ptrain_A2', 6),
         ('plateA/Batch2_A/ptrain_A3', 'Batch2/A/ptrain_A3', 64),
         ('plateB/Batch3_B/ptrain_A1', 'Batch3/B/ptrain_A1', 64),
         ('plateB/Batch3_B/ptrain_B1', 'Batch3/B/ptrain_B1', 60))
_TMP = tempfile.mkdtemp(prefix='region_export_')
_FIX = {}


# ------------------------------------------------------------- the fixture ---

def write_raw(root, fs, n, seed):
    """The rasters under root/'raw root' (a space in the name, as on davinci);
    returns {well: {electrode: sample indices}}."""
    rng = np.random.default_rng(seed)
    planted = {}
    for w, (_out, rel, n_el) in enumerate(WELLS):
        folder = os.path.join(root, 'raw root', rel)
        os.makedirs(folder)
        planted[w] = {}
        bursts = np.sort(rng.uniform(0, n / fs, 6))
        for e in range(n_el):
            rate = 3.0 + 9.0 * (e // 9) / 7.0 + rng.uniform(0, 0.4)       # neighbours alike
            t = np.concatenate([rng.uniform(0, n / fs, rng.poisson(rate * n / fs)),
                                (bursts[:, None] + rng.exponential(0.05, (6, 4))).ravel()])
            idx = np.unique(np.round(t * fs).astype(np.int64))
            idx = idx[(idx >= 0) & (idx < n)]
            if w == 2 and e < 32:                                          # silent in window 3
                idx = idx[idx < int(6.0 * fs) - 1]
            planted[w][e] = idx
            a = np.zeros((n, 1), dtype=np.uint8)
            a[idx] = 1
            sio.savemat(os.path.join(folder, 'ptrain_%d.mat' % e), {'ptrain': a}, do_compression=True)
    return planted


def manifest_doc(extract_root, fs, n):
    return {'manifest_version': 1, 'extract_root': extract_root, 'classes': list(CLASSES),
            'n_subsets_per_well': 1, 'n_wells': len(WELLS),
            'preprocessing': {'fs_raw': fs, 'index_base': 0, 'grid_width': GRID, 'n_subsets': 1,
                              'electrodes_per_subset': 9, 'mfr_threshold': 0.1, 'w_size': W_SIZE,
                              'gaussian_window': SIGMA},
            'source_format': {'ptrain_format': 'raster', 'ptrain_varname': 'ptrain', 'ptrain_name_pattern': None},
            'wells': [{'out_dir': o, 'culture': '__'.join(o.split('/')[1:]), 'T_rec': n / fs} for o, _r, _n in WELLS]}


def reference_trace(idx_list, fs, n, j):
    """x of window j of the electrodes idx_list, from SPEC Block 24's formulas
    with plain loops: whole-recording smoothing, the window's own means.
    Returns (x (W,), mean count per bin over the nine, electrodes that fired)."""
    K = int(n / fs / W_SIZE)
    s = SIGMA / W_SIZE
    g = np.exp(-0.5 * (np.arange(-8, 9) / s) ** 2)
    g /= g.sum()
    acc, n_f, total = np.zeros(W), 0, 0
    for idx in idx_list:
        c = np.zeros(K)
        for t in idx / fs:
            k = int(np.searchsorted(np.arange(K + 1) * W_SIZE, t, side='right')) - 1
            if k < K:
                c[k] += 1
        m = c[j * W:(j + 1) * W].sum() / W
        total += m
        if m == 0:
            continue
        ext = np.concatenate([c[:8][::-1], c, c[-8:][::-1]])               # (d c b a | a b c d | d c b a)
        smooth = np.convolve(ext, g, mode='valid')
        acc += smooth[j * W:(j + 1) * W] / m
        n_f += 1
    return (acc / n_f if n_f else acc), total / len(idx_list), n_f


def tables_by_hand(root, planted, fs, n, regions):
    """patches.csv, windows.csv, the bank and hier_windows.csv of `regions`
    {(well, rank): electrodes}, in the columns of wt_bank.py and look_hier.py."""
    out = os.path.join(root, 'regions')
    os.makedirs(out)
    prow, wrow, hrow, X, ids = [], [], [], [], []
    for (w, rank), members in sorted(regions.items()):
        T = n / fs
        prow.append([w, '__'.join(WELLS[w][0].split('/')[1:]), CLASSES.index(WELLS[w][0].split('/')[0]), rank, 0, 0,
                     ';'.join(map(str, members)), ';'.join(repr(planted[w][e].size / T) for e in members)])
        for j in range(int(T / W_SIZE) // W):
            x, mbar, n_f = reference_trace([planted[w][e] for e in members], fs, n, j)
            wrow.append([w, rank, j, j * W, repr(float(mbar)), n_f, int(n_f > 0)])
            if n_f:
                hrow.append([len(hrow), prow[-1][2], w, rank, w, j, False])
                X.append(x.astype(np.float32))
                ids.append((w, rank, j))
    for name, cols, rows in (('patches.csv', 'well culture cls rank r c member_ids member_mfrs', prow),
                             ('windows.csv', 'well rank window_idx start mbar n_fired kept', wrow),
                             ('hier_windows.csv', 'row cls well subregion rep_group window_idx contaminated', hrow)):
        with open(os.path.join(out, name), 'w', newline='') as fh:
            wr = csv.writer(fh, lineterminator='\n')
            wr.writerow(cols.split())
            wr.writerows(rows)
    ids = np.asarray(ids, dtype=np.int64)
    np.savez_compressed(os.path.join(out, 'shard_0000.npz'), x=np.stack(X), well=ids[:, 0], subregion=ids[:, 1],
                        window_idx=ids[:, 2])
    return out


def dataset_json(root, regions_dir, bank=None, **over):
    d = {'_comment': 'the test', 'name': 'test', 'label': 'Test set', 'class_names': list(CLASSES),
         'raw_root': os.path.join(root, 'raw root'), 'cohort_manifest': os.path.join(root, 'cohort_manifest.json'),
         'recordings_map': os.path.join(root, 'map.csv'), 'recordings_map_root': 'extracted_test',
         'patches_csv': os.path.join(regions_dir, 'patches.csv'), 'windows_csv': os.path.join(regions_dir, 'windows.csv'),
         'bank_shard': bank or os.path.join(regions_dir, 'shard_0000.npz'),
         'hier_windows_csv': os.path.join(regions_dir, 'hier_windows.csv'), 't_win_s': T_WIN, 'n_electrodes': 9}
    d.update(over)
    fd, path = tempfile.mkstemp(suffix='.json', dir=root)
    with os.fdopen(fd, 'w') as fh:
        json.dump(d, fh)
    return path


def write_common(root, fs, n):
    with open(os.path.join(root, 'cohort_manifest.json'), 'w') as fh:
        json.dump(manifest_doc(root, fs, n), fh)
    with open(os.path.join(root, 'map.csv'), 'w', newline='') as fh:
        wr = csv.writer(fh, lineterminator='\n')
        wr.writerow(('well_id', 'n_electrode_files', 'raw_path_new', 'extracted_path'))
        for i, (o, r, k) in enumerate(WELLS):
            wr.writerow((i, k, r, 'extracted_test/' + o))


def fixture():
    """The main fixture and its export, made once."""
    if not _FIX:
        root = os.path.join(_TMP, 'main')
        os.makedirs(root)
        fs, n = 10110.09, 81892
        planted = write_raw(root, fs, n, 1)
        write_common(root, fs, n)
        block = lambda r, c: [(r + i) * GRID + c + k for i in range(3) for k in range(3)]   # noqa: E731
        regions = {(1, 0): block(0, 0), (1, 1): block(4, 4), (2, 0): block(0, 0), (2, 1): block(5, 0), (3, 0): block(2, 2)}
        reg = tables_by_hand(root, planted, fs, n, regions)
        out = os.path.join(root, 'out')
        ds = dataset_json(root, reg)
        rc = E.main(['--dataset', ds, '--out', out])
        _FIX.update(root=root, fs=fs, n=n, planted=planted, regions=regions, reg=reg, out=out, ds=ds, rc=rc)
    return _FIX


def check_export(out, planted, regions, fs, expect):
    """Every planted spike of the windows, once; nothing else. expect: the set
    of (well, rank, j)."""
    idx = loading.read_recorded_index(out)
    assert {(int(r.well), int(r.subregion), int(r.window_idx)) for r in idx.itertuples()} == expect
    assert list(idx.columns) == E.INDEX_COLUMNS
    total = 0
    for r in idx.itertuples(index=False):
        members = regions[(int(r.well), int(r.subregion))]
        rec = loading.load_recorded_window(r._asdict(), out)
        t0 = r.window_idx * T_WIN
        got = sorted(zip(rec.spikes.ch.tolist(), np.round((rec.spikes.t + t0) * fs).astype(int).tolist()))
        want = []
        for slot, e in enumerate(members):
            i = planted[int(r.well)][e]
            i = i[(i / fs >= r.window_idx * W * W_SIZE) & (i / fs < (r.window_idx + 1) * W * W_SIZE)]
            want += [(slot, int(k)) for k in i]
        assert got == sorted(want), (r.well, r.subregion, r.window_idx, len(got), len(want))
        assert np.abs(rec.spikes.t + t0 - np.round((rec.spikes.t + t0) * fs) / fs).max() < 1e-9
        assert rec.spikes.n_channels == 9 and rec.spikes.duration_s == T_WIN
        assert r.n_spikes == len(want) and abs(r.rate_hz - len(want) / (9 * T_WIN)) < 1e-12
        assert r.n_fired == len({s for s, _k in want}) and r.electrodes == ' '.join(map(str, members))
        assert abs(r.t0_s - t0) < 1e-9
        total += len(want)
    return total


# ------------------------------------------------------------------ checks ---

def test_known_answer():
    f = fixture()
    assert f['rc'] == 0
    expect = {(w, s, j) for (w, s) in f['regions'] for j in range(4)} - {(2, 0, 3)}     # the silent window
    n = check_export(f['out'], f['planted'], f['regions'], f['fs'], expect)
    idx = pd.read_csv(os.path.join(f['out'], loading.RECORDED_INDEX_NAME))
    assert sorted(idx['row']) == list(range(19)) and set(idx['condition']) == set(CLASSES)
    assert set(zip(idx['well'], idx['well_name'])) == {(1, 'A3'), (2, 'A1'), (3, 'B1')}
    rep = open(os.path.join(f['out'], E.REPORT_NAME)).read()
    assert '[regions] wrote 19 window(s) of 3 well(s); 0 well(s) refused' in rep
    assert os.path.join('raw root', 'Batch3/B/ptrain_B1') in rep and 'WARNING' not in rep
    return '%d spikes in 19 windows; largest difference from the bank %.1e' % (n, idx['bank_max_dev'].max())


SBI_DRIVER = r'''
import csv, json, os, sys
root, pipe, sbix = sys.argv[1:4]
os.environ["WT_SBIX_DIR"] = sbix
sys.path.insert(0, os.path.join(pipe, "projects", "linddup", "window_test"))
import wt_common as WC
import wt_bank as WB
WC.use_extractor(sbix); WC.use_sbi()
import cohort_manifest as CM
import latent_bank as LB
ext = os.path.join(root, "extracted_test"); os.makedirs(ext)
doc = json.load(open(os.path.join(root, "cohort_manifest.json"))); doc["extract_root"] = ext
doc["source_format"] = {k: v for k, v in doc["source_format"].items() if v is not None}
CM.write_manifest(doc, os.path.join(ext, "cohort_manifest.json"))
banks = os.path.join(root, "banks"); os.makedirs(os.path.join(banks, "linddupn_sim"))
base = {"dataset": "linddupn", "paths": {"sbix_dir": sbix, "banks_root": banks, "work_root": root},
        "envs": {"extract": "e", "train": "t"}, "real": {"extract_root": ext, "cohort_map": None},
        "bank": {"t_win_s": 2.0, "n_e": 9, "floor_hz": 0.1}}
for name, d in (("base", base), ("look", {"ensemble": "A1:A1", "out_root": "x", "n_shards": 1})):
    json.dump(d, open(os.path.join(root, name + ".json"), "w"))
cfg = json.load(open(os.path.join(pipe, "projects", "dup15div35", "dup15div35_regions.json")))
cfg.update(base_pipeline_config=os.path.join(root, "base.json"), base_look_config=os.path.join(root, "look.json"),
           raw_root=os.path.join(root, "raw root"), recordings_map=os.path.join(root, "map.csv"),
           recordings_map_root="extracted_test", out_root=os.path.join(root, "regions_sbi"))
json.dump(cfg, open(os.path.join(root, "wt.json"), "w"))
wt = WC.load(os.path.join(root, "wt.json"))
WB.build(wt, ncpus=1, log=lambda *a: None)
a, _side = LB.read_shard(WC.variant_paths(wt, "N")["real_shard"])
with open(os.path.join(root, "regions_sbi", "hier_windows.csv"), "w", newline="") as fh:
    wr = csv.writer(fh, lineterminator="\n")                       # look_hier.py: the bank's rows in order
    wr.writerow("row cls well subregion rep_group window_idx contaminated".split())
    for i in range(a["x"].shape[0]):
        wr.writerow([i] + [int(a[k][i]) for k in ("cls", "well", "subregion", "rep_group", "window_idx")] + [False])
print(WC.variant_paths(wt, "N")["real_shard"])
'''


def test_bank_by_sbi():
    need = (os.path.join(PIPE, 'projects', 'linddup', 'window_test', 'wt_bank.py'),
            os.path.join(PIPE, 'projects', 'dup15div35', 'dup15div35_regions.json'),
            os.path.join(SBIX, 'cohort_manifest.py'))
    if not all(map(os.path.isfile, need)):
        raise unittest.SkipTest('needs SBI_PIPELINE_DIR=%s and SBIX_DIR=%s' % (PIPE, SBIX))
    f = fixture()
    drv = os.path.join(_TMP, 'sbi_driver.py')
    with open(drv, 'w') as fh:
        fh.write(SBI_DRIVER)
    env = {k: v for k, v in os.environ.items() if k not in ('SBI_HPC_DIR', 'PYTHONPATH')}
    r = subprocess.run([sys.executable, drv, f['root'], PIPE, SBIX], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stdout + r.stderr
    reg = os.path.join(f['root'], 'regions_sbi')
    ds = dataset_json(f['root'], reg, bank=r.stdout.strip().splitlines()[-1],
                      cohort_manifest=os.path.join(f['root'], 'extracted_test', 'cohort_manifest.json'))
    out = os.path.join(f['root'], 'out_sbi')
    rc = E.main(['--dataset', ds, '--out', out])
    rep = open(os.path.join(out, E.REPORT_NAME)).read()
    assert rc == 0, rep
    pat = pd.read_csv(os.path.join(reg, 'patches.csv'))
    regions = {(int(p.well), int(p.rank)): [int(e) for e in p.member_ids.split(';')] for p in pat.itertuples()}
    win = pd.read_csv(os.path.join(reg, 'windows.csv'))
    win = win[win['kept'] == 1]
    expect = set(zip(win['well'], win['rank'], win['window_idx']))
    n = check_export(out, f['planted'], regions, f['fs'], expect)
    dev = pd.read_csv(os.path.join(out, loading.RECORDED_INDEX_NAME))['bank_max_dev'].max()
    return '%d regions of near_similar, %d windows, %d spikes; largest difference from the bank %.1e' % (
        len(regions), len(expect), n, dev)


def test_edges():
    root = os.path.join(_TMP, 'edges')
    os.makedirs(root)
    fs, n = 10000.0, 81000
    planted = write_raw(root, fs, n, 2)
    # spikes moved onto the bin edges: every second one
    for w in planted:
        for e in planted[w]:
            i = planted[w][e].copy()
            i[::2] = (i[::2] // 100) * 100
            planted[w][e] = np.unique(i)
            a = np.zeros((n, 1), dtype=np.uint8)
            a[planted[w][e]] = 1
            sio.savemat(os.path.join(root, 'raw root', WELLS[w][1], 'ptrain_%d.mat' % e), {'ptrain': a})
    write_common(root, fs, n)
    regions = {(1, 0): list(range(9)), (3, 0): list(range(20, 29))}
    out = os.path.join(root, 'out')
    rc = E.main(['--dataset', dataset_json(root, tables_by_hand(root, planted, fs, n, regions)), '--out', out])
    assert rc == 0, open(os.path.join(out, E.REPORT_NAME)).read()
    n_sp = check_export(out, planted, regions, fs, {(w, s, j) for (w, s) in regions for j in range(4)})
    return '%d spikes, about half on a bin edge' % n_sp


def test_refusals():
    f = fixture()
    root = f['root']

    def run(tag, ds, want_rc, refused=(), words='', others=True):
        out = os.path.join(root, 'neg_' + tag)
        rc = E.main(['--dataset', ds, '--out', out])
        rep = open(os.path.join(out, E.REPORT_NAME)).read() if os.path.isdir(out) else ''
        assert rc == want_rc, (tag, rc, rep)
        for w in refused:
            line = [x for x in rep.splitlines() if x.startswith('well %d ' % w)][0]
            assert 'REFUSED' in line and words in line, (tag, line)
            assert not os.path.exists(os.path.join(out, 'w%d' % w)) and not os.path.exists(os.path.join(out, '.tmp_w%d' % w))
        if want_rc == 1 and others:
            idx = pd.read_csv(os.path.join(out, loading.RECORDED_INDEX_NAME))
            assert set(idx['well']) == {1, 2, 3} - set(refused), tag
        return rep

    def edited(name, fn, src=None):
        src = src or os.path.join(root, 'map.csv')
        path = os.path.join(root, name)
        with open(src) as fh, open(path, 'w') as gh:
            gh.write(fn(fh.read()))
        return path

    swap = edited('map_swap.csv', lambda s: s.replace('Batch3/B/ptrain_A1', '@').replace('Batch3/B/ptrain_B1', 'Batch3/B/ptrain_A1')
                  .replace('@', 'Batch3/B/ptrain_B1'))
    run('swap', dataset_json(root, f['reg'], recordings_map=swap), 1, (2, 3), 'x2')
    # one electrode's raster 0.31 s later (the same number of spikes)
    e = f['regions'][(3, 0)][4]
    path = os.path.join(root, 'raw root', WELLS[3][1], 'ptrain_%d.mat' % e)
    keep = open(path, 'rb').read()
    a = sio.loadmat(path)['ptrain']
    sio.savemat(path, {'ptrain': np.roll(a, int(0.31 * f['fs']), axis=0)})
    rep = run('shift', f['ds'], 1, (3,))
    assert 'x3' in rep or 'x4' in rep, rep
    sio.savemat(path, {'ptrain': np.roll(a, 60, axis=0)})        # 6 ms: the counts per window stay
    run('shift_small', f['ds'], 1, (3,), 'x4')
    os.unlink(path)
    run('missing', f['ds'], 1, (3,), 'no raster of electrode %d' % e)
    open(path, 'wb').write(keep)
    with np.load(os.path.join(f['reg'], 'shard_0000.npz')) as z:
        arr = dict(z)
    i = int(np.flatnonzero((arr['well'] == 2) & (arr['subregion'] == 1))[2])
    arr['x'] = arr['x'].copy()
    arr['x'][i, 77] += 0.01 * arr['x'][i].max()
    np.savez(os.path.join(root, 'shard_bad.npz'), **arr)
    run('bank', dataset_json(root, f['reg'], bank=os.path.join(root, 'shard_bad.npz')), 1, (2,), 'x4')
    run('class', dataset_json(root, f['reg'], class_names=['plateB', 'plateA']), 1, (1, 2, 3), 'x1', others=False)
    h = edited('hier_short.csv', lambda s: '\n'.join(s.splitlines()[:-1]) + '\n', os.path.join(f['reg'], 'hier_windows.csv'))
    run('tables', dataset_json(root, f['reg'], hier_windows_csv=h), 2)
    assert E.main(['--dataset', f['ds'], '--out', f['out']]) == 2
    assert E.main(['--dataset', dataset_json(root, f['reg'], raw_root='/nonexistent'), '--out', os.path.join(root, 'x')]) == 2
    c = edited('patches_cult.csv', lambda s: s.replace('Batch2_A__ptrain_A3', 'other name'), os.path.join(f['reg'], 'patches.csv'))
    rep = run('culture', dataset_json(root, f['reg'], patches_csv=c), 0)
    assert rep.count('WARNING') == 1 and 'other name' in rep
    d = pd.read_csv(c, dtype=str)
    i = int(np.flatnonzero(d['culture'] == 'other name')[0])
    d.loc[i, 'member_mfrs'] = ';'.join(d.loc[i, 'member_mfrs'].split(';')[:8])
    d.to_csv(c, index=False)
    rep = run('eight', dataset_json(root, f['reg'], patches_csv=c), 1, (1,), 'has 9 electrodes and 8 rates')
    assert rep.count('WARNING') == 1 and 'other name' in rep


def test_not_a_number():
    f = fixture()
    root = f['root']
    for name, col in (('patches.csv', 'member_mfrs'), ('windows.csv', 'mbar')):
        d = pd.read_csv(os.path.join(f['reg'], name), dtype=str)
        i = int(np.flatnonzero(d['well'] == '3')[0])
        d.loc[i, col] = ';'.join(['nan'] + d.loc[i, col].split(';')[1:])
        path = os.path.join(root, 'nan_' + name)
        d.to_csv(path, index=False)
        out = os.path.join(root, 'nan_out_' + col)
        assert E.main(['--dataset', dataset_json(root, f['reg'], **{name[:-4] + '_csv': path}), '--out', out]) == 1
        rep = open(os.path.join(out, E.REPORT_NAME)).read()
        assert rep.count('REFUSED') == 1 and 'well 3 ' in [x for x in rep.splitlines() if 'REFUSED' in x][0], rep
    man = json.load(open(os.path.join(root, 'cohort_manifest.json')))
    man['wells'][3]['T_rec'] = float('nan')
    path = os.path.join(root, 'nan_manifest.json')
    json.dump(man, open(path, 'w'))
    out = os.path.join(root, 'nan_out_T')
    assert E.main(['--dataset', dataset_json(root, f['reg'], cohort_manifest=path), '--out', out]) == 1
    assert 'REFUSED: x1' in open(os.path.join(out, E.REPORT_NAME)).read()
    for k, (name, col, text, check) in enumerate((
            ('patches', 'cls', 'abc', 'x1'), ('hier_windows', 'cls', 'nan', 'x1'), ('patches', 'member_mfrs', 'abc', 'x2'),
            ('windows', 'mbar', 'abc', 'x3'), ('windows', 'n_fired', 'nan', 'x3'), ('windows', 'n_fired', '8.5', 'x3'))):
        d = pd.read_csv(os.path.join(f['reg'], name + '.csv'), dtype=str)
        i = int(np.flatnonzero(d['well'] == '3')[0])
        d.loc[i, col] = ';'.join([text] + d.loc[i, col].split(';')[1:])
        path, out = os.path.join(root, 'cell_%d.csv' % k), os.path.join(root, 'cell_%d' % k)
        d.to_csv(path, index=False)
        assert E.main(['--dataset', dataset_json(root, f['reg'], **{name + '_csv': path}), '--out', out]) == 1, (name, col, text)
        bad = [x for x in open(os.path.join(out, E.REPORT_NAME)).read().splitlines() if 'REFUSED' in x]
        assert len(bad) == 1 and bad[0].startswith('well 3 ') and 'REFUSED: %s: ' % check in bad[0], bad
        assert col in bad[0] and name + '_csv' in bad[0] and text in bad[0], bad
        assert set(pd.read_csv(os.path.join(out, loading.RECORDED_INDEX_NAME))['well']) == {1, 2}


def test_closing_edge():
    # 60,001 samples at 10 kHz: K = 600 bins, the last closing at sample 60,000, which numpy.histogram counts
    root = os.path.join(_TMP, 'closing')
    os.makedirs(root)
    fs, n = 10000.0, 60001
    planted = write_raw(root, fs, n, 4)
    e = 4
    planted[1][e] = np.unique(np.append(planted[1][e], 60000))
    a = np.zeros((n, 1), dtype=np.uint8)
    a[planted[1][e]] = 1
    sio.savemat(os.path.join(root, 'raw root', WELLS[1][1], 'ptrain_%d.mat' % e), {'ptrain': a})
    write_common(root, fs, n)
    regions = {(1, 0): list(range(9))}
    reg = tables_by_hand(root, planted, fs, n, regions)
    # the bank as numpy.histogram makes it: the closing spike is in bin 599
    out = {}
    for j in range(3):
        c = np.stack([np.histogram(planted[1][x] / fs, bins=np.arange(601) * W_SIZE)[0] for x in range(9)])
        from scipy.ndimage import gaussian_filter1d
        s, m = gaussian_filter1d(c.astype(float), 2.0, axis=1), c[:, j * W:(j + 1) * W].mean(axis=1)
        out[j] = (s[:, j * W:(j + 1) * W] / m[:, None]).mean(axis=0), m.mean()
    assert abs(out[2][1] * 9 * W - np.sum([(planted[1][x] >= 40000).sum() for x in range(9)])) < 1e-6
    np.savez(os.path.join(reg, 'shard_0000.npz'), x=np.stack([out[j][0] for j in range(3)]).astype(np.float32),
             well=np.ones(3, int), subregion=np.zeros(3, int), window_idx=np.arange(3))
    w = pd.read_csv(os.path.join(reg, 'windows.csv'))
    w['mbar'] = [repr(float(out[j][1])) for j in range(3)]
    w.to_csv(os.path.join(reg, 'windows.csv'), index=False)
    d = os.path.join(root, 'out')
    assert E.main(['--dataset', dataset_json(root, reg), '--out', d]) == 0, open(os.path.join(d, E.REPORT_NAME)).read()


def test_interrupted():
    f = fixture()
    out = os.path.join(f['root'], 'out_again')
    os.makedirs(os.path.join(out + '.part', 'w1'))
    stale = os.path.join(out + '.part', 'w1', 'stale.npz')
    open(stale, 'w').close()
    ended = subprocess.Popen(['true'])
    ended.wait()
    me = socket.gethostname()
    for who in (None, '%s %d' % (me, os.getpid()), 'another-node %d' % ended.pid, 'nonsense'):
        if who is not None:                                                 # who writes there: not said, alive, elsewhere
            with open(os.path.join(out + '.part', E.OWNER_NAME), 'w') as fh:
                fh.write(who + '\n')
        assert E.main(['--dataset', f['ds'], '--out', out]) == 2, who
        assert os.path.isfile(stale) and not os.path.exists(out), who
    with open(os.path.join(out + '.part', E.OWNER_NAME), 'w') as fh:
        fh.write('%s %d\n' % (me, ended.pid))                              # killed, on this machine
    assert E.main(['--dataset', f['ds'], '--out', out]) == 0
    assert sorted(os.listdir(out)) == sorted(os.listdir(f['out']))
    assert not os.path.exists(out + '.part') and not os.path.exists(os.path.join(out, 'w1', 'stale.npz'))
    assert open(os.path.join(out, loading.RECORDED_INDEX_NAME)).read() == \
        open(os.path.join(f['out'], loading.RECORDED_INDEX_NAME)).read()
    os.makedirs(os.path.join(f['root'], 'empty'))
    assert E.main(['--dataset', f['ds'], '--out', os.path.join(f['root'], 'empty')]) == 0      # an empty folder is taken


def test_two_exports():
    f = fixture()
    cmd = [sys.executable, os.path.join(HERE, 'export_region_windows.py'), '--dataset', f['ds'], '--out']
    index = open(os.path.join(f['out'], loading.RECORDED_INDEX_NAME)).read()
    for k in range(4):
        out = os.path.join(f['root'], 'both_%d' % k)
        if k % 2:                                                           # over what a killed export left
            os.makedirs(os.path.join(out + '.part', 'w1'))
            ended = subprocess.Popen(['true'])
            ended.wait()
            with open(os.path.join(out + '.part', E.OWNER_NAME), 'w') as fh:
                fh.write('%s %d\n' % (socket.gethostname(), ended.pid))
        ps = [subprocess.Popen(cmd + [out], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) for _ in range(3)]
        said = [p.communicate()[0] for p in ps]
        assert sorted(p.returncode for p in ps) == [0, 2, 2] and not any('Traceback' in x for x in said), said
        assert open(os.path.join(out, loading.RECORDED_INDEX_NAME)).read() == index
        assert all(os.path.isfile(os.path.join(out, x)) for x in pd.read_csv(os.path.join(out, loading.RECORDED_INDEX_NAME))['file'])
        assert not [x for x in os.listdir(f['root']) if x.startswith('both_%d.' % k)]      # no working folder left


def test_out():
    f = fixture()
    real, link = os.path.join(f['root'], 'scratch'), os.path.join(f['root'], 'linked')
    os.makedirs(real)
    os.symlink(real, link)
    assert E.main(['--dataset', f['ds'], '--out', link]) == 0
    assert os.path.islink(link) and os.path.isfile(os.path.join(real, loading.RECORDED_INDEX_NAME))
    path = os.path.join(f['root'], 'a_file')
    with open(path, 'w') as fh:
        fh.write('mine')
    assert E.main(['--dataset', f['ds'], '--out', path]) == 2 and open(path).read() == 'mine'
    assert not os.path.exists(path + '.part')


def test_determinism():
    f = fixture()
    out = os.path.join(f['root'], 'out2')
    assert E.main(['--dataset', f['ds'], '--out', out, '--workers', '2']) == 0
    names = [loading.RECORDED_INDEX_NAME, E.REPORT_NAME]
    assert all(open(os.path.join(f['out'], x)).read() == open(os.path.join(out, x)).read() for x in names)
    for rel in pd.read_csv(os.path.join(out, names[0]))['file']:
        with np.load(os.path.join(f['out'], rel)) as a, np.load(os.path.join(out, rel)) as b:
            assert all(np.array_equal(a[k], b[k]) for k in a.files)


def test_dataset_file():
    ds = load_dataset(os.path.join(HERE, 'datasets', 'dup15div35.json'))
    assert ds.t_win_s == 180.0 and ds.n_electrodes == 9 and len(ds.class_names) == 3
    try:
        load_dataset(dataset_json(_TMP, _TMP, typo=1))
        raise AssertionError('an unknown key was accepted')
    except ValueError as exc:
        assert 'typo' in str(exc)
    cfg = os.path.join(PIPE, 'projects', 'dup15div35', 'dup15div35_regions.json')
    if not os.path.isfile(cfg):
        return 'SBI clone absent: its paths not compared'
    c = json.load(open(cfg))
    b = json.load(open(os.path.join(PIPE, 'projects', 'dup15div35', 'dup15div35_base.json')))
    r = c['out_root']
    assert ds.raw_root == c['raw_root'] and ds.recordings_map_root == c['recordings_map_root']
    assert ds.patches_csv == r + '/patches.csv' and ds.windows_csv == r + '/windows.csv'
    assert ds.bank_shard == '%s/banks/N/%s_real/shard_0000.npz' % (r, c['dataset_tag'])
    assert ds.hier_windows_csv == r + '/looks/N/hier/hier_windows.csv'
    assert ds.cohort_manifest == b['real']['extract_root'] + '/cohort_manifest.json'
    assert ds.recordings_map == c['recordings_map'].replace('<checkout>', b['paths']['sbi_dir'])
    m = pd.read_csv(os.path.join(PIPE, 'projects', 'dup15div35', 'dup15div35_recordings_map.csv'))
    assert list(dict.fromkeys(m['condition'])) == list(ds.class_names)
    return 'paths equal to SBI\'s dup15div35_regions.json and dup15div35_base.json'


def test_bytes():
    for f in ('export_region_windows.py', 'dataset.py', 'datasets/dup15div35.json', 'smoke_runner.py',
              'smoke_test_region_export.py'):
        b = open(os.path.join(HERE, f), 'rb').read()
        assert b.count(b'\r') == 0 and all(c < 128 for c in b), f


if __name__ == '__main__':
    try:
        status = smoke_runner.run(globals())
    finally:
        shutil.rmtree(_TMP, ignore_errors=True)
    sys.exit(status)
