#!/usr/bin/env python3
"""export_recorded_windows.py -- the real windows of the LindDUP wells (SPEC Block 20, D-012).

Writes the recorded windows of SBI's LindDUP real bank in the format Block 16
reads (recorded_windows_index.csv and one npz per window), from the raw
rasters, so that Figures A and B show each recording next to its replay.

A window is (well, subregion, window_idx) as Sbi-extractor's
export_windows/bank_real.py defines it: well = the position of the well in the
cohort manifest's `wells`; subregion s = trace_subregion_<ss>.npz; window j =
samples [j W, (j + 1) W) of the stored trace, W = round(t_win_s / w_size).
Its 9 electrodes are the members of subregion s in the extractor's own
partition (partition_subregions), recomputed from the raw ptrain files and
accepted only if the stored centres, the discarded set and every subregion's
stored trace are reproduced (checks r1-r4 of SPEC Block 20).

    python3 export_recorded_windows.py --replay_index <campaign>/replay_index.csv \
        --out <campaign>/recorded_windows [--workers 8] [--only_source]

On many cores (amendment 1, D-013): one task per well writes a part,
    python3 export_recorded_windows.py ... --out OUT --part --well_rank K
(K-th well, 0-based, of the sorted wells of the replay index; writes
OUT/w<well>/ and OUT/parts/w<well>.json), then
    python3 export_recorded_windows.py ... --out OUT --merge
builds the index and the report from the parts (a well without a part is
refused: "no part").

Last line: "[recorded] wrote <n> window(s) of <w> well(s); <r> well(s) refused"
(--part: "[recorded] part: well <w> ok|REFUSED ..."). Exit 0 when no well is
refused, 1 otherwise, 2 for a refused start.
Pure ASCII, LF line endings.
"""
import argparse
import json
import math
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from config import IFRConfig            # noqa: E402
from containers import SpikeWindow      # noqa: E402
import ifr as IFR                       # noqa: E402

DEFAULT_MANIFEST = ('/davinci-1/home/ldellamea/Deep Summary Network/Deep_bio/'
                    'extracted_v2/cohort_manifest.json')
DEFAULT_COHORT_MAP = ('/davinci-1/home/ldellamea/SBI/hpc/pipeline/projects/linddup/'
                      'linddup_cohort_map.csv')
DEFAULT_SBIX = '/davinci-1/home/ldellamea/repos/Sbi-extractor'
DEFAULT_SBI_HPC = '/davinci-1/home/ldellamea/SBI/hpc'   # linddup.json paths.sbi_dir + /hpc
INDEX_NAME = 'recorded_windows_index.csv'
REPORT_NAME = 'export_report.txt'
PARTS_DIR = 'parts'
CONDITION_OF_CLASS = {'control': 'control', 'pathological': 'DUP'}   # SBI first look's naming


@dataclass(frozen=True)
class ExportConfig:
    """Window length and check tolerances (SPEC Block 20)."""
    t_win_s: float = 180.0      # s, the bank's window [SBI linddup.json bank.t_win_s]
    n_electrodes: int = 9       # electrodes per subregion [SBI linddup.json bank.n_e]
    rel_tol: float = 1e-4       # of max(stored): float32 storage, summation order (SPEC r3, r4)
    abs_tol: float = 1e-6       # absolute floor of the same tolerance
    truncate: float = 4.0       # kernel half-width in sigmas, scipy's default as in the extractor


class Refused(Exception):
    """A well (or the start) that does not pass a check of SPEC Block 20."""


# ---------------------------------------------------------------------------
# the extractor's code (Sbi-extractor, not a package: imported from its clone)
# ---------------------------------------------------------------------------
def import_extractor(sbix_dir, sbi_hpc_dir=None):
    """(channel_subset_extraction, cohort_manifest) from the clone at sbix_dir.
    The extractor's cohort_config imports SBI's hpc/dsn/cohort.py through
    SBI_HPC_DIR (its dsn_tree.py); set from sbi_hpc_dir when not already set."""
    if sbi_hpc_dir and not os.environ.get('SBI_HPC_DIR'):
        if not os.path.isdir(os.path.join(sbi_hpc_dir, 'dsn')):
            raise Refused('no folder %s/dsn (--sbi_hpc_dir)' % sbi_hpc_dir)
        os.environ['SBI_HPC_DIR'] = sbi_hpc_dir
    for p in (os.path.join(sbix_dir, 'extractor'), sbix_dir):
        if not os.path.isdir(p):
            raise Refused('no folder %s (--sbix_dir)' % p)
        if p not in sys.path:
            sys.path.insert(0, p)
    import channel_subset_extraction as cse   # noqa: E402
    import cohort_manifest as cm               # noqa: E402
    return cse, cm


# ---------------------------------------------------------------------------
# the well table: manifest + cohort map (bank_real.py's numbering)
# ---------------------------------------------------------------------------
def well_table(manifest, cohort_map):
    """One dict per manifest well, in manifest order: index, out_dir, culture,
    cls, plate, batch, included. batch = index of the plate folder among the
    sorted plate folders of every manifest well; included from the cohort map
    (every manifest well must have a row)."""
    wells = list(manifest['wells'])
    parts = []
    for w in wells:
        p = str(w['out_dir']).replace(os.sep, '/').split('/')
        if len(p) < 3:
            raise Refused('manifest well %s: out_dir %r has no <class>/<plate>/<well> form'
                          % (w.get('culture'), w['out_dir']))
        parts.append(p)
    plates = sorted({p[1] for p in parts})
    incl = {}
    for _, r in cohort_map.iterrows():
        incl[str(r['out_dir']).strip().replace(os.sep, '/')] = (
            str(r['include']).strip().lower() == 'yes')
    table = []
    for i, (w, p) in enumerate(zip(wells, parts)):
        key = '/'.join(p)
        if key not in incl:
            raise Refused('cohort map has no row for manifest well %d (%s)' % (i, key))
        table.append({'index': i, 'out_dir': key, 'culture': str(w.get('culture', '')),
                      'cls': p[0], 'plate': p[1], 'batch': plates.index(p[1]),
                      'included': incl[key]})
    return table


def check_mapping(table, replay):
    """Checks m1-m3 for every well of the replay index. Returns
    {well: reason} for the refused wells."""
    refused = {}
    for well, g in replay.groupby('well'):
        well = int(well)
        if not 0 <= well < len(table):
            refused[well] = 'm1: well %d is not in the manifest (%d wells)' % (well, len(table))
            continue
        t = table[well]
        conds = sorted(set(g['condition'].astype(str)))
        want = CONDITION_OF_CLASS.get(t['cls'])
        if want is None or conds != [want]:
            refused[well] = ('m1: manifest class %r (%s), replay index condition %s'
                             % (t['cls'], t['out_dir'], conds))
            continue
        batches = sorted(set(int(b) for b in g['batch']))
        if batches != [t['batch']]:
            refused[well] = ('m2: computed batch %d (plate folder %s), replay index batch %s'
                             % (t['batch'], t['plate'], batches))
            continue
        if not t['included']:
            refused[well] = 'm3: the cohort map leaves %s out' % t['out_dir']
    return refused


# ---------------------------------------------------------------------------
# one well: partition, checks r1-r4, windows (runs in a worker process)
# ---------------------------------------------------------------------------
def _partition(cse, raw_folder, rec):
    """The extractor's partition of the raw folder, called as
    extract_channel_subsets calls it, with the well's recorded parameters."""
    load_kw = {'fs_raw': float(rec['fs_raw']), 'index_base': int(rec['index_base'])}
    for key, arg in (('ptrain_name_pattern', 'name_pattern'), ('ptrain_varname', 'varname'),
                     ('ptrain_format', 'fmt')):
        if rec.get(key) is not None:
            load_kw[arg] = rec[key]
    inv = cse.load_ptrain_folder(raw_folder, **load_kw)
    width, base = int(rec['grid_width']), int(rec['index_base'])
    indices = inv.indices
    cse.validate_grid(indices, width=width, base=base)
    rows, cols = cse._rowcol(np.asarray(indices, dtype=np.int64), width, base)
    coords = {int(i): (int(r), int(c)) for i, r, c in zip(indices, rows.tolist(), cols.tolist())}
    mfrs = cse.mean_firing_rates(inv, inv.T_rec)
    kw = {'n_subsets': int(rec['n_subsets']),
          'electrodes_per_subset': int(rec['electrodes_per_subset']),
          'mfr_threshold': float(rec['mfr_threshold'])}
    if rec.get('mfr_max') is not None:
        kw['mfr_max'] = float(rec['mfr_max'])
    subs, discarded = cse.partition_subregions(coords, mfrs, **kw)
    return inv, subs, discarded


def _ifr_R(times_by_slot, duration_s, bin_s, sigma_bins, truncate):
    """Block 16's R (smoothed count per bin per electrode) of the pooled slots."""
    t = np.concatenate(times_by_slot) if times_by_slot else np.zeros(0)
    ch = np.concatenate([np.full(x.size, c, dtype=np.int64) for c, x in enumerate(times_by_slot)]) \
        if times_by_slot else np.zeros(0, dtype=np.int64)
    win = SpikeWindow(t=t, ch=ch, n_channels=len(times_by_slot), duration_s=duration_s)
    cfg = IFRConfig(bin_s=bin_s, sigma_bins=sigma_bins, mode='reflect', truncate=truncate)
    return IFR.ifr(win, cfg).R


def _within(ours, stored, xcfg):
    """(max |ours - stored|, tolerance, ok) with tolerance rel_tol max(stored) + abs_tol."""
    d = float(np.max(np.abs(ours - stored))) if stored.size else 0.0
    tol = xcfg.rel_tol * float(np.max(np.abs(stored))) if stored.size else 0.0
    tol += xcfg.abs_tol
    return d, tol, d <= tol


def windows_of(K, W):
    """Window starts, back to back from 0, as the bank cuts them (bank_real.windows_of)."""
    return [j * W for j in range((K - W) // W + 1)] if K >= W else []


def export_well(task):
    """Checks r1-r4 for one well and, if all pass, its windows' files. Returns
    a dict: well, ok, reason, rows (index rows), lines (report lines)."""
    well, out_dir, condition, batch, sources, extract_root, sbix_dir, sbi_hpc_dir, out_root, only_source, xcfg = task
    lines = []
    try:
        cse, _cm = import_extractor(sbix_dir, sbi_hpc_dir)
        folder = os.path.join(extract_root, out_dir)
        with open(os.path.join(folder, 'traces_meta.json')) as fh:
            rec = json.load(fh)
        raw = rec.get('source_folder')
        if not raw or not os.path.isdir(raw):
            raise Refused('r1: raw folder %r of the record is not a folder' % raw)
        inv, subs, discarded = _partition(cse, raw, rec)
        # r1
        if int(inv.n_samples) != int(rec['n_samples_raw']) or len(inv.spikes) != int(rec['n_present']):
            raise Refused('r1: raw folder %s has %d samples and %d electrodes; the record %s and %s'
                          % (raw, inv.n_samples, len(inv.spikes), rec['n_samples_raw'], rec['n_present']))
        # r2
        centres = [int(s.center) for s in subs]
        if sorted(int(x) for x in discarded) != sorted(int(x) for x in rec.get('discarded', [])):
            raise Refused('r2: discarded set differs from the record (%d vs %d electrodes)'
                          % (len(discarded), len(rec.get('discarded', []))))
        if centres != [int(x) for x in rec['centers']]:
            raise Refused('r2: centres %s, the record %s' % (centres, list(rec['centers'])))
        fs_raw, w_size = float(rec['fs_raw']), float(rec['w_size'])
        sigma_bins = float(rec['gaussian_window']) / w_size
        reach = int(math.ceil(xcfg.truncate * sigma_bins))
        W = int(round(xcfg.t_win_s / w_size))
        n_e = int(rec['electrodes_per_subset'])
        if n_e != xcfg.n_electrodes:
            raise Refused('r1: electrodes_per_subset %d, expected %d' % (n_e, xcfg.n_electrodes))
        planned = []    # (s, j, start, members, times_by_slot)
        for s, sub in enumerate(subs):
            with np.load(os.path.join(folder, 'trace_subregion_%02d.npz' % s), allow_pickle=False) as z:
                stored = np.asarray(z['ifr_trace'], dtype=np.float64).ravel()
            K = stored.size
            T = K * w_size
            members = [int(e) for e in sub.members]
            times = [np.asarray(inv.spikes[e], dtype=np.float64) / fs_raw for e in members]
            full = [x[x < T] for x in times]
            # r3: the full stored trace
            d, tol, ok = _within(_ifr_R(full, T, w_size, sigma_bins, xcfg.truncate), stored, xcfg)
            lines.append('    subregion %d: centre %d, r3 max dev %.3g (tol %.3g)' % (s, centres[s], d, tol))
            if not ok:
                raise Refused('r3: subregion %d: recomputed trace differs from the stored one by %.3g > %.3g'
                              % (s, d, tol))
            starts = windows_of(K, W)
            for (ss, jj) in sources:
                if ss == s and not 0 <= jj < len(starts):
                    raise Refused('m4: source window (%d, %d) past the %d windows of subregion %d'
                                  % (ss, jj, len(starts), s))
            for j, start in enumerate(starts):
                if only_source and (s, j) not in sources:
                    continue
                t0 = start * w_size
                planned.append((s, j, start, stored[start:start + W], members, times, t0))
        for (ss, jj) in sources:
            if not 0 <= ss < len(subs):
                raise Refused('m4: source subregion %d of %d' % (ss, len(subs)))
        # windows and r4
        tmp = os.path.join(out_root, '.tmp_w%d' % well)
        shutil.rmtree(tmp, ignore_errors=True)
        os.makedirs(tmp)
        rows, worst = [], 0.0
        top = np.nextafter(xcfg.t_win_s, 0.0)
        for (s, j, start, stored_w, members, times, t0) in planned:
            slot_t = []
            for x in times:
                m = (x >= t0) & (x < t0 + xcfg.t_win_s)
                slot_t.append(np.minimum(x[m] - t0, top))
            d, tol, ok = _within(_ifr_R(slot_t, xcfg.t_win_s, w_size, sigma_bins, xcfg.truncate)[reach:W - reach],
                                 stored_w[reach:W - reach], xcfg)
            if not ok:
                raise Refused('r4: subregion %d window %d: window IFR differs from the stored samples by %.3g > %.3g'
                              % (s, j, d, tol))
            worst = max(worst, d)
            det_t = np.concatenate(slot_t)
            det_ch = np.concatenate([np.full(x.size, c, dtype=np.int16) for c, x in enumerate(slot_t)])
            order = np.lexsort((det_ch, det_t))
            fname = 's%02d_win%d.npz' % (s, j)
            np.savez_compressed(os.path.join(tmp, fname), det_t=det_t[order], det_ch=det_ch[order],
                                duration_s=float(xcfg.t_win_s), n_electrodes=int(n_e),
                                electrodes=np.asarray(members, dtype=np.int64), t0_s=float(t0))
            rows.append({'well': well, 'condition': condition, 'subregion': s, 'window_idx': j,
                         'file': 'w%d/%s' % (well, fname), 'batch': batch, 'out_dir': out_dir,
                         't0_s': t0, 'electrodes': ' '.join(str(e) for e in members),
                         'n_spikes': int(det_t.size), 'check_r4_maxdev': d,
                         'is_source': int((s, j) in sources)})
        final = os.path.join(out_root, 'w%d' % well)
        os.rename(tmp, final)
        lines.append('    %d window(s) written, r4 max dev %.3g' % (len(rows), worst))
        return {'well': well, 'ok': True, 'reason': '', 'rows': rows, 'lines': lines}
    except Refused as exc:
        shutil.rmtree(os.path.join(out_root, '.tmp_w%d' % well), ignore_errors=True)
        return {'well': well, 'ok': False, 'reason': str(exc), 'rows': [], 'lines': lines}
    except Exception as exc:   # an unreadable file of one well: that well only
        shutil.rmtree(os.path.join(out_root, '.tmp_w%d' % well), ignore_errors=True)
        return {'well': well, 'ok': False, 'reason': 'error: %s: %s' % (type(exc).__name__, exc),
                'rows': [], 'lines': lines}


# ---------------------------------------------------------------------------
# entry point
# ---------------------------------------------------------------------------
def build_parser():
    p = argparse.ArgumentParser(description='SPEC Block 20: the real windows of the LindDUP wells.')
    p.add_argument('--replay_index', required=True, help='a replay campaign\'s replay_index.csv')
    p.add_argument('--out', required=True, help='new or empty output folder')
    p.add_argument('--manifest', default=DEFAULT_MANIFEST)
    p.add_argument('--cohort_map', default=DEFAULT_COHORT_MAP)
    p.add_argument('--sbix_dir', default=DEFAULT_SBIX)
    p.add_argument('--sbi_hpc_dir', default=DEFAULT_SBI_HPC,
                   help='SBI clone hpc/ (used when SBI_HPC_DIR is not set)')
    p.add_argument('--t_win_s', type=float, default=ExportConfig.t_win_s)
    p.add_argument('--only_source', action='store_true', help='only the replay sets\' own windows')
    p.add_argument('--wells', default=None, help='comma list of wells (default: every well of the index)')
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--part', action='store_true',
                   help='export one well (--well_rank) into OUT/w<well> and OUT/parts/ (amendment 1)')
    p.add_argument('--well_rank', type=int, default=None,
                   help='with --part: the 0-based rank of the well among the sorted wells of the index')
    p.add_argument('--merge', action='store_true', help='build the index and report from OUT/parts/')
    return p


def _jsonable(r):
    """export_well's result with plain Python types (the part file)."""
    rows = [{k: (v.item() if hasattr(v, 'item') else v) for k, v in row.items()} for row in r['rows']]
    return {'well': int(r['well']), 'ok': bool(r['ok']), 'reason': str(r['reason']),
            'rows': rows, 'lines': [str(x) for x in r['lines']]}


def _finish(out, table, refused, results):
    """The index, the report and the last line, from mapping refusals and
    per-well results. Returns the exit status."""
    rows, report = [], []
    for well in sorted(refused):
        report.append('well %d REFUSED: %s' % (well, refused[well]))
    for r in sorted(results, key=lambda r: r['well']):
        t = table[r['well']] if 0 <= r['well'] < len(table) else {'out_dir': '?', 'batch': -1}
        report.append('well %d (%s, batch %d) %s' % (r['well'], t['out_dir'], t['batch'],
                                                     'ok' if r['ok'] else 'REFUSED: ' + r['reason']))
        report.extend(r['lines'])
        if not r['ok']:
            refused[r['well']] = r['reason']
        rows.extend(r['rows'])
    cols = ['well', 'condition', 'subregion', 'window_idx', 'file', 'batch', 'out_dir', 't0_s',
            'electrodes', 'n_spikes', 'check_r4_maxdev', 'is_source']
    df = pd.DataFrame(rows, columns=cols).sort_values(['well', 'subregion', 'window_idx'])
    df.to_csv(os.path.join(out, INDEX_NAME), index=False, float_format='%.10g')
    n_wells = len(set(df['well'])) if len(df) else 0
    last = '[recorded] wrote %d window(s) of %d well(s); %d well(s) refused' % (len(df), n_wells, len(refused))
    with open(os.path.join(out, REPORT_NAME), 'w') as fh:
        fh.write('\n'.join(report + [last]) + '\n')
    for line in report:
        print(line)
    print(last)
    return 0 if not refused else 1


def main(argv=None):
    a = build_parser().parse_args(argv)
    xcfg = ExportConfig(t_win_s=float(a.t_win_s))
    try:
        if a.part and a.merge:
            raise Refused('--part and --merge exclude each other')
        if a.part and a.well_rank is None:
            raise Refused('--part needs --well_rank')
        if not (a.part or a.merge) and os.path.isdir(a.out) and os.listdir(a.out):
            raise Refused('--out %s is not empty' % a.out)
        for path, what in ((a.replay_index, '--replay_index'), (a.manifest, '--manifest'),
                           (a.cohort_map, '--cohort_map')):
            if not os.path.isfile(path):
                raise Refused('%s: no file %s' % (what, path))
        _cse, cm = import_extractor(a.sbix_dir, a.sbi_hpc_dir)
        manifest = cm.read_manifest(a.manifest)
        table = well_table(manifest, pd.read_csv(a.cohort_map, dtype=str))
        replay = pd.read_csv(a.replay_index)
        need = ['well', 'condition', 'batch', 'source_subregion', 'source_window_idx']
        missing = [c for c in need if c not in replay.columns]
        if missing:
            raise Refused('--replay_index lacks the columns %s' % missing)
        if a.wells:
            keep = sorted(int(x) for x in a.wells.split(','))
            unknown = sorted(set(keep) - set(int(w) for w in replay['well']))
            if unknown:
                raise Refused('--wells %s are not in the replay index' % unknown)
            replay = replay[replay['well'].astype(int).isin(keep)]
        extract_root = str(manifest['extract_root'])
        if a.part:
            ranked = sorted(set(int(w) for w in replay['well']))
            if not 0 <= a.well_rank < len(ranked):
                raise Refused('--well_rank %d: the index has %d well(s)' % (a.well_rank, len(ranked)))
            replay = replay[replay['well'].astype(int) == ranked[a.well_rank]]
            if os.path.exists(os.path.join(a.out, 'w%d' % ranked[a.well_rank])):
                raise Refused('%s/w%d exists: remove it to export that well again' % (a.out, ranked[a.well_rank]))
        if a.merge and not os.path.isdir(os.path.join(a.out, PARTS_DIR)):
            raise Refused('--merge: no folder %s/%s' % (a.out, PARTS_DIR))
    except Refused as exc:
        print('ERROR: %s' % exc)
        print('[recorded] wrote 0 window(s) of 0 well(s); start refused')
        return 2
    os.makedirs(a.out, exist_ok=True)
    if a.merge:
        expected = sorted(set(int(w) for w in replay['well']))
        results, refused = [], {}
        for well in expected:
            path = os.path.join(a.out, PARTS_DIR, 'w%d.json' % well)
            if not os.path.isfile(path):
                refused[well] = 'no part (its array task did not finish; see its log)'
                continue
            with open(path) as fh:
                results.append(json.load(fh))
        print('[recorded] merge: %d part(s) of %d well(s) in %s/%s'
              % (len(results), len(expected), a.out, PARTS_DIR))
        return _finish(a.out, table, refused, results)
    refused = check_mapping(table, replay)
    tasks = []
    for well, g in replay.groupby('well'):
        well = int(well)
        if well in refused:
            continue
        sources = set((int(r.source_subregion), int(r.source_window_idx)) for r in g.itertuples())
        tasks.append((well, table[well]['out_dir'], str(g['condition'].iloc[0]), table[well]['batch'],
                      sources, extract_root, a.sbix_dir, a.sbi_hpc_dir, a.out, bool(a.only_source), xcfg))
    print('[recorded] manifest %s (sha256 %s): %d wells; %d well(s) to export, %d refused by the mapping checks'
          % (manifest.get('_path', a.manifest), str(manifest.get('_digest', ''))[:16], len(table),
             len(tasks), len(refused)))
    if a.workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=int(a.workers)) as ex:
            results = list(ex.map(export_well, tasks))
    else:
        results = [export_well(t) for t in tasks]
    if a.part:
        os.makedirs(os.path.join(a.out, PARTS_DIR), exist_ok=True)
        parts = [_jsonable(r) for r in results] + [
            {'well': w, 'ok': False, 'reason': why, 'rows': [], 'lines': []} for w, why in refused.items()]
        for r in parts:
            tmp = os.path.join(a.out, PARTS_DIR, '.w%d.json.tmp' % r['well'])
            with open(tmp, 'w') as fh:
                json.dump(r, fh)
            os.replace(tmp, os.path.join(a.out, PARTS_DIR, 'w%d.json' % r['well']))
            for line in r['lines']:
                print(line)
            print('[recorded] part: well %d %s' % (r['well'], 'ok, %d window(s)' % len(r['rows'])
                                                   if r['ok'] else 'REFUSED: ' + r['reason']))
        return 0 if all(r['ok'] for r in parts) else 1
    return _finish(a.out, table, refused, results)


if __name__ == '__main__':
    sys.exit(main())
