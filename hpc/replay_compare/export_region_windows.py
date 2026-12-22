#!/usr/bin/env python3
"""export_region_windows.py -- the recorded windows behind a hierarchy's
parameter sets (SPEC Block 24, D-023), from the raw rasters.

For a bank built by SBI's wt_bank.py (regions of 9 electrodes, windows of
180 s back to back), it writes every window of hier_windows.csv in Block 16's
format: recorded_windows_index.csv and one npz per window.

    python3 export_region_windows.py --dataset datasets/dup15div35.json --out DIR [--workers N]

Each well is written only when the raw rasters reproduce what the bank holds:
its class (x1), the rate of each electrode (x2), each window's mean count and
number of firing electrodes (x3), each window's stored trace (x4), and the
exported times fall in the recording's own bins (x5). export_report.txt says
which raw folder each well is.

The files are written in <out>.part, renamed to <out> when all are there: what
an interrupted export left is replaced by the next.
Last line: "[regions] wrote <n> window(s) of <w> well(s); <r> well(s) refused".
Exit 0 when none is refused, 1 otherwise, 2 for a refused start.
Needs numpy, scipy and pandas. Pure ASCII, LF line endings.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402
import scipy.io as sio                  # noqa: E402

import ifr as IFR                       # noqa: E402
from config import IFRConfig            # noqa: E402
from dataset import DataSet, load_dataset   # noqa: E402
from loading import RECORDED_INDEX_NAME     # noqa: E402

REPORT_NAME = 'export_report.txt'
DEFAULT_PATTERN = r'^ptrain_(\d+)\.mat$'     # the extractor's default file name
DEFAULT_VARNAME = 'ptrain'
RATE_RTOL = 1e-9        # x2, x3: float64 arithmetic on the same counts
BANK_RTOL, BANK_ATOL = 1e-4, 1e-6            # x4: the bank is float32 (Block 20's tolerance)
EDGE_S = 1e-9           # s, x5: a time this close to a bin edge may fall on either side
INDEX_COLUMNS = ['well', 'condition', 'subregion', 'window_idx', 'file', 'row', 'plate', 'well_name',
                 'raw_folder', 't0_s', 'electrodes', 'n_spikes', 'n_fired', 'rate_hz', 'bank_max_dev']


class Refused(Exception):
    """A well, or the start, that does not pass a check of SPEC Block 24."""


# ---------------------------------------------------------------- reading ---

def read_raster(path: str, varname: str):
    """(sample indices of the spikes, number of samples) of one ptrain file: a
    MATLAB v5 file whose `varname` is a column of 0 and 1. The same reading as
    Sbi-extractor's load_ptrain_file with format 'raster'."""
    a = np.asarray(sio.loadmat(path, variable_names=[varname]).get(varname))
    if a.dtype == object or a.ndim != 2 or 1 not in a.shape:
        raise Refused('%s: no raster %r of shape (n, 1)' % (path, varname))
    a = a.ravel()
    if a.size and a.max() > 1:
        raise Refused('%s: a value above 1 in the raster' % path)
    return np.flatnonzero(a), int(a.size)


def _csv(path: str, columns, what: str) -> pd.DataFrame:
    if not os.path.isfile(path):
        raise Refused('%s: no file %s' % (what, path))
    df = pd.read_csv(path)
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise Refused('%s %s lacks the columns %s' % (what, path, missing))
    return df


def read_tables(ds: DataSet) -> Dict:
    """The tables of the data set, checked against one another."""
    pat = _csv(ds.patches_csv, ('well', 'culture', 'cls', 'rank', 'member_ids', 'member_mfrs'), 'patches_csv')
    win = _csv(ds.windows_csv, ('well', 'rank', 'window_idx', 'start', 'mbar', 'n_fired', 'kept'), 'windows_csv')
    hier = _csv(ds.hier_windows_csv, ('row', 'cls', 'well', 'subregion', 'window_idx'), 'hier_windows_csv')
    rmap = _csv(ds.recordings_map, ('extracted_path', 'raw_path_new'), 'recordings_map')
    for path, what in ((ds.cohort_manifest, 'cohort_manifest'), (ds.bank_shard, 'bank_shard')):
        if not os.path.isfile(path):
            raise Refused('%s: no file %s' % (what, path))
    if not os.path.isdir(ds.raw_root):
        raise Refused('raw_root: no folder %s' % ds.raw_root)
    with open(ds.cohort_manifest) as fh:
        man = json.load(fh)
    a = set(zip(hier['well'], hier['subregion'], hier['window_idx']))
    k = win[win['kept'].astype(int) == 1]
    b = set(zip(k['well'], k['rank'], k['window_idx']))
    if len(a) != len(hier) or a != b:
        raise Refused('the windows of %s (%d) are not the kept windows of %s (%d): %d and %d of their own'
                      % (ds.hier_windows_csv, len(hier), ds.windows_csv, len(k), len(a - b), len(b - a)))
    raw_of = {str(r.extracted_path).strip(): str(r.raw_path_new).strip() for r in rmap.itertuples()}
    return {'patches': pat, 'windows': win, 'hier': hier, 'manifest': man, 'raw_of': raw_of}


def well_tasks(ds: DataSet, tab: Dict) -> List[Dict]:
    """One task per well of hier_windows.csv: its raw folder, regions, windows."""
    man, pre = tab['manifest'], tab['manifest']['preprocessing']
    src = man.get('source_format') or {}
    if (src.get('ptrain_format') or 'raster') != 'raster':
        raise Refused('the cohort declares ptrain_format %r; only raster is read' % src['ptrain_format'])
    tasks = []
    for well, hw in tab['hier'].groupby('well'):
        well = int(well)
        t = {'well': well, 'refused': '', 'warnings': []}
        tasks.append(t)
        if not 0 <= well < len(man['wells']):
            t['refused'] = 'x1: the manifest has %d wells' % len(man['wells'])
            continue
        w = man['wells'][well]
        out_dir = str(w['out_dir']).replace(os.sep, '/')
        pw = tab['patches'][tab['patches']['well'] == well]
        cls = sorted(set(hw['cls'].astype(int)) | set(pw['cls'].astype(int)))
        name = ds.class_names[cls[0]] if len(cls) == 1 and 0 <= cls[0] < len(ds.class_names) else None
        t.update(out_dir=out_dir, plate=out_dir.split('/')[0], cls=cls)
        if name is None or name != out_dir.split('/')[0]:
            t['refused'] = ('x1: folder %s, cls %s of the tables (class_names %s)'
                            % (out_dir, cls, list(ds.class_names)))
            continue
        rel = tab['raw_of'].get('%s/%s' % (ds.recordings_map_root, out_dir))
        if rel is None:
            t['refused'] = 'x1: no row %s/%s in the recordings map' % (ds.recordings_map_root, out_dir)
            continue
        if set(pw['culture']) != {w.get('culture')}:
            t['warnings'].append('patches_csv names the culture %s, the manifest %s'
                                 % (sorted(set(pw['culture'])), w.get('culture')))
        regions = []
        for rank, hr in hw.groupby('subregion'):
            p = pw[pw['rank'] == rank]
            if len(p) != 1:
                t['refused'] = 'x1: %d rows of region %d in patches_csv' % (len(p), rank)
                break
            tw = tab['windows']
            tw = tw[(tw['well'] == well) & (tw['rank'] == rank)].set_index('window_idx')
            regions.append({
                'rank': int(rank), 'members': [int(x) for x in str(p['member_ids'].iloc[0]).split(';')],
                'mfrs': [float(x) for x in str(p['member_mfrs'].iloc[0]).split(';')],
                'windows': [{'row': int(h.row), 'j': int(h.window_idx), 'start': int(tw.loc[h.window_idx, 'start']),
                             'mbar': float(tw.loc[h.window_idx, 'mbar']),
                             'n_fired': int(tw.loc[h.window_idx, 'n_fired'])} for h in hr.itertuples()]})
        t.update(raw_folder=os.path.join(ds.raw_root, rel), well_name=re.sub('^ptrain_', '', rel.split('/')[-1]),
                 regions=regions, T_rec=w.get('T_rec'), fs=float(pre['fs_raw']), w_size=float(pre['w_size']),
                 sigma_bins=float(pre['gaussian_window']) / float(pre['w_size']),
                 pattern=src.get('ptrain_name_pattern') or DEFAULT_PATTERN,
                 varname=src.get('ptrain_varname') or DEFAULT_VARNAME,
                 t_win=ds.t_win_s, n_e=ds.n_electrodes, bank=ds.bank_shard)
    return tasks


# --------------------------------------------------------------- one well ---

def _bank_rows(path: str, well: int) -> Dict:
    """{(subregion, window_idx): x} of one well of the bank shard."""
    with np.load(path, allow_pickle=False) as z:
        sel = np.flatnonzero(z['well'] == well)
        x = z['x'][sel].astype(np.float64)
        return {(int(s), int(j)): x[i] for i, (s, j)
                in enumerate(zip(z['subregion'][sel], z['window_idx'][sel]))}


def export_well(t: Dict, out: str) -> Dict:
    """Checks x1 to x5 for one well, then its files. Returns {well, ok, reason,
    rows, lines}; a refused well leaves no file."""
    well, lines = t['well'], []
    tmp = os.path.join(out, '.tmp_w%d' % well)
    try:
        if t['refused']:
            raise Refused(t['refused'])
        if not os.path.isdir(t['raw_folder']):
            raise Refused('x1: no raw folder %s' % t['raw_folder'])
        rx = re.compile(t['pattern'])
        file_of = {int(m.group(1)): m.group(0) for m in map(rx.match, os.listdir(t['raw_folder'])) if m}
        cfg = IFRConfig(bin_s=t['w_size'], sigma_bins=t['sigma_bins'])
        w, n_e = t['w_size'], t['n_e']
        W = int(round(t['t_win'] / w))
        bank = _bank_rows(t['bank'], well)
        os.makedirs(tmp)
        rows, n_ref, worst = [], None, 0.0
        for reg in t['regions']:
            if len(reg['members']) != n_e or len(reg['mfrs']) != n_e:
                raise Refused('x2: region %d has %d electrodes, expected %d' % (reg['rank'], len(reg['members']), n_e))
            times = []
            for e, mfr in zip(reg['members'], reg['mfrs']):
                if e not in file_of:
                    raise Refused('x2: no raster of electrode %d in %s' % (e, t['raw_folder']))
                idx, n = read_raster(os.path.join(t['raw_folder'], file_of[e]), t['varname'])
                n_ref = n if n_ref is None else n_ref
                T_rec = n / t['fs']
                # "not (... <= tol)": a NaN of the tables fails the check (final check F4)
                if n != n_ref or (t['T_rec'] is not None and not abs(T_rec - float(t['T_rec'])) <= w):
                    raise Refused('x1: electrode %d has %d samples (%.4f s); the others %d, the manifest %s s'
                                  % (e, n, T_rec, n_ref, t['T_rec']))
                if not abs(idx.size / T_rec - mfr) <= RATE_RTOL * mfr:
                    raise Refused('x2: electrode %d of region %d fires at %.10g Hz in %s, %.10g Hz in patches_csv'
                                  % (e, reg['rank'], idx.size / T_rec, t['raw_folder'], mfr))
                times.append(idx.astype(np.float64) / t['fs'])
            # the whole recording in the bank's bins (SBI: K = int(T_rec / w), edges k w)
            edges = np.arange(int(T_rec / w) + 1, dtype=np.float64) * w
            counts = np.stack([np.histogram(x, bins=edges)[0] for x in times])
            smoothed = IFR.smooth_counts(counts, cfg)
            for win in reg['windows']:
                j, k0 = win['j'], win['start']
                if k0 != j * W or k0 + W >= edges.size:
                    raise Refused('x3: region %d window %d starts at bin %d of %d' % (reg['rank'], j, k0, edges.size - 1))
                cw = counts[:, k0:k0 + W]
                x, n_f = IFR.pool_normalised(cw, smoothed[:, k0:k0 + W])
                if not abs(cw.sum() / (n_e * W) - win['mbar']) <= RATE_RTOL * win['mbar'] or n_f != win['n_fired']:
                    raise Refused('x3: region %d window %d: mean count %.10g and %d firing; windows_csv %.10g and %d'
                                  % (reg['rank'], j, cw.sum() / (n_e * W), n_f, win['mbar'], win['n_fired']))
                stored = bank.get((reg['rank'], j))
                if stored is None or stored.size != W:
                    raise Refused('x4: the bank has no row of %d bins for region %d window %d' % (W, reg['rank'], j))
                dev = float(np.max(np.abs(x - stored)))
                if not dev <= BANK_RTOL * float(stored.max()) + BANK_ATOL:
                    raise Refused('x4: region %d window %d: the trace from the rasters differs from the bank\'s by %.3g '
                                  '(its maximum %.3g)' % (reg['rank'], j, dev, stored.max()))
                worst = max(worst, dev)
                t0, t1 = edges[k0], edges[k0 + W]
                parts = [np.minimum(v[(v >= t0) & (v < t1)] - t0, np.nextafter(t['t_win'], 0.0)) for v in times]
                again = np.stack([IFR.spike_counts(v, t['t_win'], w) for v in parts])
                around = [v[(v >= t0 - EDGE_S) & (v <= t1 + EDGE_S)] for v in times]      # both ends (F5)
                near = sum(int(np.sum(np.abs(v / w - np.round(v / w)) * w <= EDGE_S)) for v in around)
                if np.abs(again - cw).sum() > 2 * near:
                    raise Refused('x5: region %d window %d: the exported times fall in other bins' % (reg['rank'], j))
                det_t = np.concatenate(parts)
                det_ch = np.repeat(np.arange(n_e, dtype=np.int16), [v.size for v in parts])
                order = np.lexsort((det_ch, det_t))
                fname = 's%d_win%d.npz' % (reg['rank'], j)
                np.savez_compressed(os.path.join(tmp, fname), det_t=det_t[order], det_ch=det_ch[order],
                                    duration_s=float(t['t_win']), n_electrodes=int(n_e),
                                    electrodes=np.asarray(reg['members'], dtype=np.int64), t0_s=float(t0))
                rows.append({'well': well, 'condition': t['plate'], 'subregion': reg['rank'], 'window_idx': j,
                             'file': 'w%d/%s' % (well, fname), 'row': win['row'], 'plate': t['plate'],
                             'well_name': t['well_name'], 'raw_folder': t['raw_folder'], 't0_s': float(t0),
                             'electrodes': ' '.join(map(str, reg['members'])), 'n_spikes': int(det_t.size),
                             'n_fired': n_f, 'rate_hz': det_t.size / (n_e * t['t_win']), 'bank_max_dev': dev})
        final = os.path.join(out, 'w%d' % well)
        os.rename(tmp, final)
        lines += ['    WARNING: %s' % x for x in t['warnings']]
        lines.append('    %d region(s), %d window(s); largest difference from the bank %.2g'
                     % (len(t['regions']), len(rows), worst))
        return {'well': well, 'ok': True, 'reason': '', 'rows': rows, 'lines': lines}
    except Exception as exc:        # one well's unreadable file refuses that well only
        shutil.rmtree(tmp, ignore_errors=True)
        reason = str(exc) if isinstance(exc, Refused) else '%s: %s' % (type(exc).__name__, exc)
        return {'well': well, 'ok': False, 'reason': reason, 'rows': [], 'lines': lines}


# ------------------------------------------------------------ entry point ---

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description='SPEC Block 24: the recorded windows of a region bank.')
    p.add_argument('--dataset', required=True, help='datasets/<name>.json')
    p.add_argument('--out', required=True, help='new or empty output folder')
    p.add_argument('--workers', type=int, default=1, help='wells at once')
    return p


def main(argv=None) -> int:
    a = build_parser().parse_args(argv)
    try:
        if os.path.isdir(a.out) and os.listdir(a.out):
            raise Refused('--out %s is not empty: remove it to export again' % a.out)
        ds = load_dataset(a.dataset)
        tasks = well_tasks(ds, read_tables(ds))
    except (Refused, ValueError, OSError, KeyError) as exc:
        print('ERROR: %s%s' % ('' if isinstance(exc, (Refused, ValueError)) else type(exc).__name__ + ': ', exc))
        print('[regions] wrote 0 window(s) of 0 well(s); start refused')
        return 2
    out = os.path.abspath(a.out)
    part = out + '.part'
    shutil.rmtree(part, ignore_errors=True)        # what an interrupted export left (F8)
    os.makedirs(part)
    print('[regions] %s: %d well(s), %d region(s), %d window(s)'
          % (ds.label, len(tasks), sum(len(t.get('regions', [])) for t in tasks),
             sum(len(r['windows']) for t in tasks for r in t.get('regions', []))), flush=True)
    if a.workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=int(a.workers)) as ex:
            results = list(ex.map(export_well, tasks, [part] * len(tasks)))
    else:
        results = [export_well(t, part) for t in tasks]
    report, rows = [], []
    for t, r in zip(tasks, results):
        report.append('well %d = %s (%s, cls %s): %s' % (t['well'], t.get('raw_folder', '?'), t.get('plate', '?'),
                                                         ','.join(map(str, t.get('cls', []))) or '?',
                                                         'ok' if r['ok'] else 'REFUSED: ' + r['reason']))
        report += r['lines']
        rows += r['rows']
    df = pd.DataFrame(rows, columns=INDEX_COLUMNS).sort_values(['well', 'subregion', 'window_idx'])
    df.to_csv(os.path.join(part, RECORDED_INDEX_NAME), index=False)
    n_bad = sum(not r['ok'] for r in results)
    report.append('[regions] wrote %d window(s) of %d well(s); %d well(s) refused'
                  % (len(df), len(results) - n_bad, n_bad))
    with open(os.path.join(part, REPORT_NAME), 'w') as fh:
        fh.write('\n'.join(report) + '\n')
    if os.path.isdir(out):
        os.rmdir(out)                              # empty: checked at the start
    os.rename(part, out)
    print('\n'.join(report))
    return 1 if n_bad else 0


if __name__ == '__main__':
    sys.exit(main())
