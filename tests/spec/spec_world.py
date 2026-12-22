"""Synthetic inputs of the spec-derived tests (Blocks 15, 16, 23, 24).

Written from SPEC.md and from the SBI scripts that write the real files
(sci/coarse 41e0d9c), not from the code under test or its smoke tests: raw
wells of planted spikes, the tables and the bank of a region bank, the two
files of a hierarchy, a replay campaign, and a stub of PBS.

Pure ASCII, LF line endings.
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

ROOT = Path(__file__).resolve().parents[2]
COMPARE = ROOT / 'hpc' / 'replay_compare'
PIPE = ROOT / 'hpc' / 'Phenomenological_finalv1'
LCD = PIPE / 'LindaColloDUP'
PIPELINE = ('HPC_main_sweep.py', 'HPC_single_run.py', 'ASD_fun_BD_cpp.py', 'aggregate_sweep.py',
            'burst_metrics.py', 'burst_plots.py', 'synapse_pdist.csv')
PATCHERS = ('apply_freeze_patch.py', 'apply_box_patch.py', 'apply_n02_ranges_patch.py')
# HANDOFF_2026-12-12_ANN_reply_to_SBI_n02_facts.md, section 7
N02_SHA = {
    'HPC_main_sweep.py': 'e7a6aa4094c6eff0f85fefbc66ac3f8b5ce3d3e1f33258ae186e00d7ae467adc',
    'HPC_single_run.py': 'a6b93cef23564de49d873054b7229e2311855aa3c0f524a7ad1f363de0110873',
    'ASD_fun_BD_cpp.py': '24ce0c3bf535e5a7e15a56bf24ec73db062901890ec140a942da699e761e7638',
    'synapse_pdist.csv': '2845430bbccc1bcc74da815c78ffcc1f5bf28300c38281a47efd08b8c18efd0e'}

FS = 10110.09                    # Hz, SPEC Block 24
W_S = 0.01                       # s, bin
SIGMA_S = 0.02                   # s, Gaussian
PLATES = ('plate1481', 'plate2013', 'plate2816')


def env(**over):
    """The tests' environment for child processes."""
    e = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', MPLBACKEND='Agg', OMP_NUM_THREADS='1')
    for k in ('PBS_ARRAY_INDEX', 'PBS_JOBID', 'NCPUS', 'TMPDIR'):
        e.pop(k, None)
    e.update({k: str(v) for k, v in over.items()})
    return e


def run(cmd, cwd=None, timeout=900, **over):
    return subprocess.run([str(c) for c in cmd], cwd=None if cwd is None else str(cwd), env=env(**over),
                          capture_output=True, text=True, timeout=timeout)


def scratch_clone(dst: Path) -> Path:
    """The tracked files of hpc/ and specs/roadmap/ copied from the working tree."""
    names = subprocess.run(['git', '-C', str(ROOT), 'ls-files', '-z', 'hpc', 'specs/roadmap'],
                           capture_output=True, check=True).stdout.decode().split('\0')
    for n in filter(None, names):
        if not (ROOT / n).is_file():
            continue
        (dst / n).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / n, dst / n)
    return dst


def n02_library(dst: Path) -> Path:
    """The root pipeline with the three patches, applied by hand (Blocks 4, 18)."""
    dst.mkdir(parents=True, exist_ok=True)
    for f in PIPELINE:
        shutil.copy2(PIPE / f, dst / f)
    for p in PATCHERS:
        r = run([sys.executable, LCD / p, '--file', dst / 'HPC_main_sweep.py'])
        assert r.returncode == 0, r.stdout + r.stderr
    for f in dst.glob('*.bak-*'):
        f.unlink()
    return dst


# ---------------------------------------------------------------- PBS stub ---

QSUB = r'''#!/usr/bin/env python3
"""A qsub that keeps its arguments (one JSON list per line of $STUB_LOG) and
prints a job id; it follows PBS on what it accepts: -J X-Y needs X < Y."""
import json, os, re, sys
log = os.environ['STUB_LOG']
argv = sys.argv[1:]
n = sum(1 for _ in open(log)) if os.path.exists(log) else 0
with open(log, 'a') as fh:
    fh.write(json.dumps(argv) + '\n')
if '-J' in argv:
    m = re.match(r'^(\d+)-(\d+)$', argv[argv.index('-J') + 1])
    if not m or int(m.group(1)) >= int(m.group(2)):
        sys.exit('qsub: illegal -J value')
if os.environ.get('STUB_REFUSE_AFTER') == '1' and any(re.search(r'depend=after:', a) for a in argv):
    sys.exit('qsub: Unknown Job Id')
if str(n + 1) in os.environ.get('STUB_FAIL_CALLS', '').split(','):
    sys.exit('qsub: would exceed the queue limit')
print('%d%s.pbsserver' % (7001 + n, '[]' if '-J' in argv else ''))
'''
QSTAT = r'''#!/bin/bash
# the jobs still in the queue are the words of $STUB_QUEUE
for j in "$@"; do case " ${STUB_QUEUE:-} " in *" $j "*) exit 0 ;; esac; done
echo "qstat: Unknown Job Id" >&2; exit 153
'''


def stub_pbs(folder: Path) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    for name, text in (('qsub', QSUB), ('qstat', QSTAT)):
        (folder / name).write_text(text)
        (folder / name).chmod(0o755)
    return folder


def with_stubs(stubs: Path, log: Path, **over):
    return dict(PATH='%s%s%s' % (stubs, os.pathsep, os.environ['PATH']), STUB_LOG=log, **over)


def qsub_calls(log: Path):
    return [json.loads(x) for x in log.read_text().splitlines()] if log.exists() else []


def opt(argv, name):
    return argv[argv.index(name) + 1]


def job_vars(argv):
    """What PBS hands the job: -v split at the commas."""
    out = {}
    for item in opt(argv, '-v').split(','):
        k, eq, v = item.partition('=')
        assert eq, 'a -v item without "=": %r' % item
        out[k] = v
    return out


# ------------------------------------------------------ smoothing, by hand ---

def kernel(sigma_bins=2.0, truncate=4.0):
    r = int(truncate * sigma_bins + 0.5)
    j = np.arange(-r, r + 1)
    w = np.exp(-j ** 2 / (2.0 * sigma_bins ** 2))
    return w / w.sum()


def smooth_by_hand(c):
    """Explicit convolution of the explicitly reflected (d c b a | a b c d | d c b a)
    count vector with the explicit normalised kernel; numpy only."""
    w = kernel()
    r = (w.size - 1) // 2
    c = np.asarray(c, dtype=np.float64)
    ext = np.concatenate([c[:r][::-1], c, c[-r:][::-1]])
    return np.array([np.dot(w, ext[k:k + w.size]) for k in range(c.size)])


def bin_of(t, K):
    """Index of the bin [k w, (k + 1) w) of each time, on the edges k w."""
    return np.searchsorted(np.arange(K + 1) * W_S, t, side='right') - 1


def counts_by_hand(times, K):
    c = np.zeros((len(times), K))
    for e, t in enumerate(times):
        for k in bin_of(np.asarray(t), K):
            if 0 <= k < K:
                c[e, k] += 1
    return c


# --------------------------------------------------------------- raw wells ---

class Cohort:
    """Raw wells of planted spikes and the tables of a region bank about them.

    wells: list of (class name, raw path); electrodes are 1-based on a grid of
    48 columns, as the real recordings. planted[w][e] = sorted sample indices."""

    def __init__(self, root: Path, wells, n_samples, t_win=2.0, fs=FS, seed=20261222,
                 map_root='extracted_dup15div35_p3'):
        self.root, self.wells, self.n, self.fs, self.t_win = Path(root), wells, int(n_samples), fs, t_win
        self.map_root = map_root
        self.rng = np.random.default_rng(seed)
        self.raw_root = self.root / 'Dup15 Div35'                  # a space, as the real path
        self.planted = []
        self.W = int(round(t_win / W_S))
        self.T_rec = self.n / fs
        self.K = int(self.T_rec / W_S)
        self.n_win = self.K // self.W

    # .. the rasters
    def plant(self, electrodes, rates):
        d = {}
        for e, r in zip(electrodes, rates):
            m = int(self.rng.poisson(r * self.T_rec))
            d[int(e)] = np.sort(self.rng.choice(self.n, size=min(m, self.n), replace=False))
        return d

    def out_dir(self, w):
        plate, raw = self.wells[w]
        batch, number, well = raw.split('/')
        return '%s/%s_%s/%s' % (plate, batch, number, well)

    def write_raster(self, w, e, idx=None, n=None):
        folder = self.raw_root / self.wells[w][1]
        folder.mkdir(parents=True, exist_ok=True)
        a = np.zeros((self.n if n is None else n, 1), dtype=np.uint8)
        a[self.planted[w][e] if idx is None else idx, 0] = 1
        sio.savemat(str(folder / ('ptrain_%d.mat' % e)), {'ptrain': a}, do_compression=True)

    def write_rasters(self):
        for w in range(len(self.wells)):
            for e in self.planted[w]:
                self.write_raster(w, e)

    # .. what surrounds them
    def write_map_and_manifest(self, cultures=None, T_rec=None):
        with open(self.root / 'recordings_map.csv', 'w', newline='') as fh:
            wr = csv.writer(fh, lineterminator='\n')
            wr.writerow(('well_id', 'condition', 'n_electrode_files', 'raw_path_new', 'extracted_path', 'note'))
            for w, (plate, raw) in enumerate(self.wells):
                wr.writerow(('w%d' % w, plate, len(self.planted[w]), raw, '%s/%s' % (self.map_root, self.out_dir(w)), ''))
        self.extract_root = self.root / self.map_root
        self.extract_root.mkdir(exist_ok=True)
        classes = list(PLATES)
        self.manifest = {
            'manifest_version': 1, 'extract_root': str(self.extract_root),
            'preprocessing': {'fs_raw': self.fs, 'index_base': 1, 'grid_width': 48, 'n_subsets': 9,
                              'electrodes_per_subset': 9, 'mfr_threshold': 0.1, 'w_size': W_S,
                              'gaussian_window': SIGMA_S},
            'source_format': {'ptrain_format': None, 'ptrain_varname': None, 'ptrain_name_pattern': None},
            'classes': classes, 'n_wells': len(self.wells),
            'wells': [{'culture': (cultures or {}).get(w, self.culture(w)), 'out_dir': self.out_dir(w),
                       'T_rec': self.T_rec if T_rec is None else T_rec} for w in range(len(self.wells))]}
        (self.extract_root / 'cohort_manifest.json').write_text(json.dumps(self.manifest))

    def culture(self, w):
        p = self.out_dir(w).split('/')
        return '%s__%s' % (p[1], p[2])

    # .. the tables and the bank, from the definitions of SPEC Block 24
    def region_tables(self, regions):
        """regions: {well: [[9 electrodes], ...]}. Writes patches.csv, windows.csv
        and the bank's shard; returns the kept windows [(well, rank, j)]."""
        out = self.root / 'regions'
        out.mkdir(exist_ok=True)
        prow, wrow, X, ids = [], [], [], []
        for w in sorted(regions):
            cls = PLATES.index(self.wells[w][0])
            for rank, members in enumerate(regions[w]):
                times = [self.planted[w][e] / self.fs for e in members]
                prow.append((w, self.culture(w), cls, rank, 0, 0, ';'.join(map(str, members)),
                             ';'.join(repr(float(len(t) / self.T_rec)) for t in times)))
                c = counts_by_hand(times, self.K)
                s = np.stack([smooth_by_hand(x) for x in c])
                for j in range(self.n_win):
                    cw, sw = c[:, j * self.W:(j + 1) * self.W], s[:, j * self.W:(j + 1) * self.W]
                    m = cw.mean(axis=1)
                    f = m > 0
                    wrow.append((w, rank, j, j * self.W, repr(float(cw.sum() / cw.size)), int(f.sum()), int(f.any())))
                    if f.any():
                        X.append((sw[f] / m[f, None]).mean(axis=0).astype(np.float32))
                        ids.append((w, cls, rank, j))
        self._csv(out / 'patches.csv', ('well', 'culture', 'cls', 'rank', 'r', 'c', 'member_ids', 'member_mfrs'), prow)
        self._csv(out / 'windows.csv', ('well', 'rank', 'window_idx', 'start', 'mbar', 'n_fired', 'kept'), wrow)
        a = np.array(ids)
        np.savez(out / 'shard_0000.npz', x=np.stack(X), well=a[:, 0], cls=a[:, 1], subregion=a[:, 2], window_idx=a[:, 3])
        self.regions = regions
        return [(int(w), int(r), int(j)) for w, _c, r, j in ids]

    def hier_windows(self, kept, used=None, order=None):
        """hier_windows.csv: one row per bank row, in SBI's columns."""
        rows = [(i, PLATES.index(self.wells[w][0]), w, r, w, j, False, 0.0, 1.0, False,
                 True if used is None else (w, r, j) in used) for i, (w, r, j) in enumerate(kept)]
        if order is not None:
            rows = [rows[i] for i in order]
        self._csv(self.root / 'regions' / 'hier_windows.csv',
                  ('row', 'cls', 'well', 'subregion', 'rep_group', 'window_idx', 'contaminated', 'gate_T',
                   'gate_p', 'flag', 'used'), rows)

    @staticmethod
    def _csv(path, columns, rows):
        with open(path, 'w', newline='') as fh:
            wr = csv.writer(fh, lineterminator='\n')
            wr.writerow(columns)
            wr.writerows(rows)

    def dataset(self, name='dataset.json', **over):
        r = self.root / 'regions'
        d = {'_comment': 'a synthetic data set', 'name': 'synth', 'label': 'SYNTH DIV 35', 'class_names': list(PLATES),
             'raw_root': str(self.raw_root), 'cohort_manifest': str(self.extract_root / 'cohort_manifest.json'),
             'recordings_map': str(self.root / 'recordings_map.csv'), 'recordings_map_root': self.map_root,
             'patches_csv': str(r / 'patches.csv'), 'windows_csv': str(r / 'windows.csv'),
             'bank_shard': str(r / 'shard_0000.npz'), 'hier_windows_csv': str(r / 'hier_windows.csv'),
             't_win_s': self.t_win, 'n_electrodes': 9}
        d.update(over)
        p = self.root / name
        p.write_text(json.dumps(d))
        return p


# ------------------------------------------------------- a hierarchy's files ---

def unit_tag(u):
    return re.sub(r'[^A-Za-z0-9]', '_', u)                  # SBI look_vectors._unit_tag


FREE = (0, 1, 4, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17)         # n02's 13 free axes (Block 4)


class Hierarchy:
    """hier_parameter_sets.csv and hier_windows.csv in the columns and the row
    order of SBI's look_hier.py: windows (bank order), regions, wells."""

    def __init__(self, registry, windows, seed=7, n=38, outside=(), equal_to_window=()):
        """windows: list of (well, subregion, window_idx, cls, used). outside:
        window rows whose U_0_sr is above 0.7. equal_to_window: wells whose
        vector is their first used window's."""
        self.reg, self.windows, self.n = registry, windows, n
        rng = np.random.default_rng(seed)
        self.sets = []                                      # dicts, file order
        self.table = {i: w for i, w in enumerate(windows)}
        base = np.array(registry['nominal'], dtype=np.float64)
        base[34], base[31], base[33] = 4.0, -48.0, -58.2    # frozen values of n02 (Block 4)

        def vector():
            p = base.copy()
            for k in FREE:
                lo, hi = registry['bounds'][k]
                u = rng.random()
                p[k] = math.exp(math.log(lo) + u * (math.log(hi) - math.log(lo))) if k in registry['log'] \
                    else lo + u * (hi - lo)
            return p, float(0.01 + rng.random() * 0.39)

        for i, (w, s, j, cls, used) in enumerate(windows):
            p, c = vector()
            if i in outside:
                p[7] = float(0.7 + 0.3 * (1.0 - rng.random()))
            self.add('window', 'row=%d' % i, cls, int(used), p, c, 'U_0_sr' if i in outside else '')
        for w, s in sorted({(x[0], x[1]) for x in windows}):
            mine = [x for x in windows if x[:2] == (w, s)]
            self.add('region', 'well=%d;subregion=%d' % (w, s), mine[0][3], sum(x[4] for x in mine), *vector())
        for w in sorted({x[0] for x in windows}):
            mine = [x for x in windows if x[0] == w]
            p, c = vector()
            if w in equal_to_window:
                i = [i for i, x in enumerate(windows) if x[0] == w and x[4]][0]
                p, c = self.sets[i]['params'].copy(), self.sets[i]['conn_prob']
            self.add('well', 'well=%d' % w, mine[0][3], sum(x[4] for x in mine), p, c)

    def add(self, level, node, cls, n_used, params, conn_prob, outside=''):
        self.sets.append({'set_id': '%s:%s' % (level, node), 'level': level, 'node': node, 'cls': cls,
                          'n_used': n_used, 'n_seeds': 1, 'params': params, 'conn_prob': conn_prob,
                          'outside': outside})

    def columns(self):
        r = self.reg
        names = [r['names'][k] for k in FREE] + ['conn_prob']
        units = [r['units'][k] for k in FREE] + ['1']
        return (['set_id', 'level', 'node', 'group', 'cls', 'control', 'n_used', 'n_seeds', 'joint', 'joint_per_window']
                + ['u_' + x for x in names] + ['%s_%s' % (x, unit_tag(u)) for x, u in zip(names, units)]
                + ['theta37_%d' % k for k in range(self.n)] + ['params37_%d' % k for k in range(self.n)]
                + ['outside_reference_box'])

    def row(self, s):
        p = np.asarray(s['params'], dtype=np.float64)
        th = [math.log(p[k]) if k in self.reg['log'] else float(p[k]) for k in range(self.n)]
        return ([s['set_id'], s['level'], s['node'], 0, s['cls'], False, s['n_used'], s['n_seeds'], repr(-3.25), repr(-3.25)]
                + [repr(0.5)] * 14 + [repr(float(p[k])) for k in FREE] + [repr(float(s['conn_prob']))]
                + [repr(float(t)) for t in th] + [repr(float(x)) for x in p[:self.n]] + [s['outside']])

    def write(self, folder: Path, edit=None, edit_windows=None):
        """edit(header, rows) and edit_windows(header, rows) may change the text
        cells before they are written."""
        folder.mkdir(parents=True, exist_ok=True)
        h, rows = self.columns(), [self.row(s) for s in self.sets]
        if edit:
            h, rows = edit(h, rows)
        Cohort._csv(folder / 'hier_parameter_sets.csv', h, rows)
        hw = ['row', 'cls', 'well', 'subregion', 'rep_group', 'window_idx', 'contaminated', 'gate_T', 'gate_p', 'flag',
              'used', 'm_Sigma']
        rw = [[i, x[3], x[0], x[1], x[0], x[2], False, repr(0.5), repr(0.25), not x[4], bool(x[4]), repr(0.5)]
              for i, x in enumerate(self.windows)]
        if edit_windows:
            hw, rw = edit_windows(hw, rw)
        Cohort._csv(folder / 'hier_windows.csv', hw, rw)
        return folder / 'hier_parameter_sets.csv'


def grid_of_windows(wells=16, windows=276, regions=46, unused=5):
    """DUP15 DIV 35's structure: 16 wells of 17 (well 0 has no window), 46
    regions of 6 windows, cls by plate, a few windows not used."""
    per = [3] * wells
    for i in range(3 * wells - regions):
        per[i] = 2
    out = []
    for i in range(wells):
        w = i + 1
        cls = 0 if w < 5 else (1 if w < 11 else 2)
        for s in range(per[i]):
            for j in range(windows // regions):
                out.append([w, s, j, cls, True])
    assert len(out) == windows
    for i in range(unused):
        out[17 + 40 * i][4] = False
    return [tuple(x) for x in out]


def registry_of(lib: Path):
    """The registry of a pipeline copy (Block 8: not under test here)."""
    code = ('import json, sys; sys.path.insert(0, sys.argv[1]); import HPC_main_sweep as S; print("REG" + json.dumps(dict('
            'names=list(S.PARAM_NAMES), units=list(S.PARAM_UNITS), nominal=[float(x) for x in S.NOMINAL_PARAMS],'
            'bounds=[[float(a), float(b)] for a, b in S.PARAM_BOUNDS], log=sorted(int(i) for i in S.LOG_PARAMS))))')
    r = run([sys.executable, '-c', code, lib])
    line = [x for x in r.stdout.splitlines() if x.startswith('REG')]
    assert line, r.stdout + r.stderr
    return json.loads(line[0][3:])


# --------------------------------------------------------- a replay campaign ---

INDEX_COLUMNS = ('set_id', 'well', 'condition', 'kind', 'batch', 'reliability', 'source_subregion',
                 'source_window_idx', 'vector_idx', 'n_sets_sharing', 'sweep_dir', 'topo_idx', 'iter_idx', 'status',
                 'seed_run', 'conn_prob', 'n_neuronal_spikes', 'mean_FR_Hz', 'frac_active', 'activity_class',
                 'npz_relpath')                              # SPEC Block 15


def write_campaign(folder: Path, runs, duration_s):
    """runs: list of dict(set_id, kind, well, condition, sub, win, status, t, ch, mea).
    Files in the formats of Blocks 15 and 16."""
    folder.mkdir(parents=True, exist_ok=True)
    rows = []
    for k, r in enumerate(runs):
        sweep = 'sweep_replay_task%04d' % k
        topo = folder / sweep / 'topo_00000'
        topo.mkdir(parents=True)
        ok = r.get('status', 'ok') == 'ok'
        (topo / 'topology_meta.json').write_text(json.dumps({'Nn': 5, 'simtime_s': duration_s}))
        np.savez(topo / 'iter_00000.npz', spk_N_t=np.array([0.5], dtype=np.float32), spk_N_i=np.array([1], dtype=np.int32))
        if r.get('mea', True):
            m = folder / 'mea' / sweep / 'topo_00000'
            m.mkdir(parents=True)
            np.savez(m / 'mea_iter_00000.npz', det_t=np.asarray(r['t'], dtype=np.float32),
                     det_ch=np.asarray(r['ch'], dtype=np.int32), electrode_centers=np.zeros((9, 2), dtype=np.float32),
                     seed_run=np.int64(1000 + k), simtime=np.float64(1.0))
        rows.append([r['set_id'], r['well'], r['condition'], r['kind'], '', '', r['sub'], r['win'], k, 1, sweep, 0, 0,
                     r.get('status', 'ok'), 1000 + k if ok else '', repr(0.2), 1 if ok else '', repr(0.1) if ok else '',
                     repr(0.2) if ok else '', 'active' if ok else '',
                     '%s/topo_00000/iter_00000.npz' % sweep if ok else ''])
    Cohort._csv(folder / 'replay_index.csv', INDEX_COLUMNS, rows)
    return folder
