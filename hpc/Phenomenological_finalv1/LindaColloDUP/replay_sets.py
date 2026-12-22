#!/usr/bin/env python3
"""
replay_sets.py -- simulate prescribed parameter vectors with the campaign's
own sweep (SPEC Block 15; decision log D-006, D-007).

A replay is a sweep whose prior is a point: for each distinct vector of the
sets file, HPC_main_sweep.py of this folder (the freeze-patched copy) runs one
topology with --sweep_group all, every axis of that group held at the
vector's value with --freeze NAME=VALUE, and --conn_prob_lo = --conn_prob_hi
= the vector's conn_prob. The output has the campaign layout:

    campaign_replay_<tag>/
        replay_plan.json                what was planned (written by `plan`)
        replay_index.csv                one row per set_id and run (`verify`)
        replay_report.txt               the same, for reading (`verify`)
        sweep_replay_task<kkkk>/        vector k: job_args.json, manifest.json,
            replay_sweep.log            the sweep's own output
            topo_00000/                 topology.npz, topology_meta.json,
                iter_0000<s>.npz/.json  run seed s = 0 .. n_seeds-1

The sets file has one of two formats, told apart by its columns (SPEC Block 15,
amendment 5): the first look's (ann_parameter_sets.csv: 37 values, sets
w<well>_<J|S>, equal vectors merged into one run) and a hierarchy's
(hier_parameter_sets.csv, columns level and node: 37 or 38 values, sets
window:row=<r>, region:..., well:well=<w>, ONE RUN PER SET, D-023). A value
outside a campaign's prior box is simulated as given.

Usage (inside the LindaColloDUP folder, after APPLY_LCDUP.txt steps 0-5a, in
the brian_final environment; normally through launch_replay.sh, or through
launch_window_replays.sh for a hierarchy's file):
    python replay_sets.py plan   --sets CSV --lib_dir . --out DIR --tag TAG --seed_base N
                                 [--windows CSV --class_names A,B --levels well,window]
    python replay_sets.py run    --plan DIR/replay_plan.json --all --jobs J
    python replay_sets.py run    --plan DIR/replay_plan.json --range A:B --jobs J
    python replay_sets.py verify --plan DIR/replay_plan.json
Exit status: 0 = done; 1 = refused or a planned run is not 'ok'.

Pure ASCII, LF line endings (hpc-python-compat).
"""
from __future__ import annotations

import argparse
import dataclasses
import datetime
import hashlib
import importlib
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

PLAN_SCHEMA = 1
PLAN_NAME = 'replay_plan.json'
INDEX_NAME = 'replay_index.csv'
REPORT_NAME = 'replay_report.txt'
SWEEP_DIR_FMT = 'sweep_replay_task%04d'
N_DIMS_FILE = 37                 # columns params37_0 .. params37_36 of the first look's sets file
N_DIMS_FILES = (37, 38)          # accepted: n01's layout (g_sic appended) and n02's (amendment 5)
N_DIMS_LIB = 38                  # the registry this driver accepts (D-006)
APPENDED_AXIS = 'g_sic'          # registry index 37, appended at the library's nominal value

# Columns the sets file must have (the handoff of 2026-12-04, section 1.1).
SETS_REQUIRED = ('set_id', 'well', 'condition', 'batch', 'reliability',
                 'source_subregion', 'source_window_idx')
CONN_PROB_COLUMN = 'conn_prob_1'
PARAMS_PREFIX = 'params37_'
THETA_PREFIX = 'theta37_'

# A hierarchy's sets file and its windows table (SBI look_hier.py; amendment 5).
HIER_REQUIRED = ('set_id', 'level', 'node', 'cls', 'n_used', 'n_seeds')
HIER_WINDOWS_NAME = 'hier_windows.csv'
HIER_WINDOWS_REQUIRED = ('row', 'cls', 'well', 'subregion', 'window_idx', 'used')
OUTSIDE_COLUMN = 'outside_reference_box'
NO_INDEX = -1                    # source_subregion / source_window_idx of a level that has none
NOT_USED = 'window not used (flagged or contaminated)'

# Columns of replay_index.csv, in this order (SPEC Block 15).
INDEX_COLUMNS = ('set_id', 'well', 'condition', 'kind', 'batch', 'reliability',
                 'source_subregion', 'source_window_idx', 'vector_idx',
                 'n_sets_sharing', 'sweep_dir', 'topo_idx', 'iter_idx', 'status',
                 'seed_run', 'conn_prob', 'n_neuronal_spikes', 'mean_FR_Hz',
                 'frac_active', 'activity_class', 'npz_relpath')


@dataclass(frozen=True)
class ReplayConfig:
    """Simulator settings of a replay: campaign lcdup15 n01's (launch_LCDUP.sh
    and the fixed block of submit_LCDUP.sh at 58be1e6), with the group and
    the topology count of a replay. Natural units as the sweep's CLI."""
    mode: str = 'Neuronal'
    sweep_group: str = 'all'          # every axis of 'all' is frozen at the vector's value
    conn_rule: str = 'flat'
    conn_periodic: bool = False
    simtime: float = 180.0            # s
    c_max: float = 350.0              # um
    density: float = 1300.0           # neurons / mm^2
    density_astro: float = 0.0
    Nn: int = 115                     # ignored: density is always given
    Na: int = 0
    displ_bias: float = 20.0          # um
    topology_mode: str = 'wallach'
    gj_dist: float = 200.0            # um
    gj_max_dist: float = 150.0        # um
    stoa_cutoff: float = 70.0         # um
    stoa_gate_lo: float = 1.0
    stoa_gate_hi: float = 1.0
    seed_stoa_gate: int = 71
    stoa_sigma: float = 200.0         # um
    seed_device: int = 50
    seed_neuron: int = 39
    seed_synapse: int = 35
    seed_astro: int = 60
    dpi: int = 150
    n_topologies: int = 1             # one topology per vector (D-006)
    n_params_per_worker: int = 1
    # Activity classes of the report (D-004).
    silent_frac_active: float = 0.1
    high_rate_hz: float = 20.0
    saturated_rate_hz: float = 300.0


@dataclass(frozen=True)
class Library:
    """What `plan` reads from the pipeline copy in --lib_dir."""
    lib_dir: str
    n_dims: int
    param_names: List[str]
    nominal: np.ndarray               # (n_dims,) natural units
    log_idx: List[int]                # indices of the log axes (LOG_PARAMS)
    group_idx: List[int]              # resolve_sweep_group(ReplayConfig.sweep_group), sorted
    has_freeze: bool                  # the module defines _apply_freeze


# --------------------------------------------------------------- library ---

# Modules of the pipeline copy that HPC_main_sweep imports from its own folder;
# dropped from sys.modules before an import so that a second library (another
# folder) is never served from the cache of the first.
_LIB_MODULES = ('HPC_main_sweep', 'HPC_single_run', 'ASD_fun_BD_cpp')
LIB_HASHED = ('HPC_main_sweep.py', 'HPC_single_run.py', 'ASD_fun_BD_cpp.py')


def load_library(lib_dir: str, sweep_group: str = 'all') -> Library:
    """Import HPC_main_sweep from lib_dir (prepended to sys.path) and read the
    registry. Refuses (ValueError) unless N_DIMS == N_DIMS_LIB, the last axis
    is APPENDED_AXIS and the module defines _apply_freeze."""
    lib_dir = os.path.realpath(lib_dir)
    path = os.path.join(lib_dir, 'HPC_main_sweep.py')
    if not os.path.isfile(path):
        raise ValueError('library: no HPC_main_sweep.py in %s' % lib_dir)
    for name in _LIB_MODULES:
        sys.modules.pop(name, None)
    sys.path.insert(0, lib_dir)
    mod = importlib.import_module('HPC_main_sweep')
    got = os.path.dirname(os.path.realpath(getattr(mod, '__file__', '') or ''))
    if got != lib_dir:
        raise ValueError('library: HPC_main_sweep was imported from %s, not from %s'
                         % (got, lib_dir))
    problems = []
    n_dims = getattr(mod, 'N_DIMS', None)
    names = list(getattr(mod, 'PARAM_NAMES', []) or [])
    if n_dims != N_DIMS_LIB:
        problems.append('N_DIMS = %r (this driver needs %d, D-006)' % (n_dims, N_DIMS_LIB))
    if not names or names[-1] != APPENDED_AXIS:
        problems.append('last registry axis is %r, not %r'
                        % (names[-1] if names else None, APPENDED_AXIS))
    has_freeze = callable(getattr(mod, '_apply_freeze', None))
    if not has_freeze:
        problems.append('no _apply_freeze: run  python3 apply_freeze_patch.py  in %s' % lib_dir)
    if problems:
        raise ValueError('library %s refused: %s' % (path, '; '.join(problems)))
    nominal = np.array(mod.NOMINAL_PARAMS, dtype=np.float64).copy()
    if nominal.shape != (N_DIMS_LIB,) or len(names) != N_DIMS_LIB:
        raise ValueError('library %s refused: %d names, nominal shape %s'
                         % (path, len(names), nominal.shape))
    group_idx = sorted(int(i) for i in mod.resolve_sweep_group(sweep_group))
    return Library(lib_dir=lib_dir, n_dims=int(n_dims), param_names=names,
                   nominal=nominal, log_idx=sorted(int(i) for i in mod.LOG_PARAMS),
                   group_idx=group_idx, has_freeze=has_freeze)


# ------------------------------------------------------------------ sets ---

_SET_ID_RX = re.compile(r'^w(\d+)_(J|S)(?:__[A-Za-z0-9_.-]+)?$')   # amendment 4: optional __<suffix>
_TEXT_COLUMNS = ('set_id', 'well', 'condition', 'batch', 'reliability',
                 'source_subregion', 'source_window_idx', 'kind')


def params_columns(n: int = N_DIMS_FILE) -> List[str]:
    return ['%s%d' % (PARAMS_PREFIX, j) for j in range(n)]


def theta_columns(n: int = N_DIMS_FILE) -> List[str]:
    return ['%s%d' % (THETA_PREFIX, j) for j in range(n)]


def file_dims(columns: Sequence[str]) -> int:
    """The number n of parameter values a sets file holds: its columns
    params37_* must be params37_0 .. params37_<n-1>, n in N_DIMS_FILES
    (ValueError otherwise). A file without them counts as 37 columns, so that
    the caller names what is missing."""
    have = {c for c in columns if str(c).startswith(PARAMS_PREFIX)}
    n = len(have) if len(have) in N_DIMS_FILES else N_DIMS_FILE
    if have and have != set(params_columns(n)):
        raise ValueError('columns %s*: found %d, expected %s0 .. %s<n-1> with n = %s'
                         % (PARAMS_PREFIX, len(have), PARAMS_PREFIX, PARAMS_PREFIX,
                            ' or '.join(str(x) for x in N_DIMS_FILES)))
    return n


def sets_format(columns: Sequence[str]) -> str:
    """'hier' for a hierarchy's sets file (columns level and node), else 'look'."""
    return 'hier' if {'level', 'node'} <= set(columns) else 'look'


def _int_or_text(s: str):
    try:
        return int(s)
    except ValueError:
        return s


def _numeric_problems(df: pd.DataFrame, sid: pd.Series, n: int, skip_values: bool) -> List[str]:
    """Problems of conn_prob and the n parameter columns: a column that is not
    numeric; then (unless skip_values, or a column failed) a non-finite
    parameter, a conn_prob outside (0, 1]."""
    problems = []
    for c in [CONN_PROB_COLUMN] + params_columns(n):
        if not pd.api.types.is_numeric_dtype(df[c]):
            bad = [sid.iloc[i] for i, v in enumerate(pd.to_numeric(df[c], errors='coerce'))
                   if not np.isfinite(v)]
            problems.append('column %s is not numeric (non-numbers in %s)' % (c, bad))
    if problems or skip_values:
        return problems
    p = df[params_columns(n)].to_numpy(dtype=np.float64)
    for i in np.where(~np.isfinite(p).all(axis=1))[0]:
        cols = [params_columns(n)[j] for j in np.where(~np.isfinite(p[i]))[0]]
        problems.append('%s: non-finite parameter(s) %s' % (sid.iloc[i], cols))
    c = df[CONN_PROB_COLUMN].to_numpy(dtype=np.float64)
    for i in np.where(~(np.isfinite(c) & (c > 0.0) & (c <= 1.0)))[0]:
        problems.append('%s: %s = %r is not in (0, 1]' % (sid.iloc[i], CONN_PROB_COLUMN, c[i]))
    return problems


# -------------------------------------------------- sets: a hierarchy's file ---

# level -> (node label, the columns of hier_windows.csv it names)
_NODE_RX = {'window': (re.compile(r'^row=(\d+)$'), ('row',)),
            'region': (re.compile(r'^well=(\d+);subregion=(\d+)$'), ('well', 'subregion')),
            'well': (re.compile(r'^well=(\d+)$'), ('well',))}
_BOOL = {'true': True, 'false': False, '1': True, '0': False}


def read_hier_windows(path: str) -> pd.DataFrame:
    """hier_windows.csv: one row per recorded window. Returns the columns
    HIER_WINDOWS_REQUIRED, integers as int64 and `used` as bool; ValueError on
    a missing column, a non-integer cell or a repeated `row`."""
    w = pd.read_csv(path, dtype={'used': str})
    missing = [c for c in HIER_WINDOWS_REQUIRED if c not in w.columns]
    if missing:
        raise ValueError('windows file %s: missing columns %s' % (path, missing))
    w = w[list(HIER_WINDOWS_REQUIRED)].copy()
    for c in HIER_WINDOWS_REQUIRED[:-1]:
        v = pd.to_numeric(w[c], errors='coerce')
        if v.isna().any() or (v != np.round(v)).any():
            raise ValueError('windows file %s: column %s has empty or non-integer cells' % (path, c))
        w[c] = v.astype('int64')
    used = [_BOOL.get(str(x).strip().lower()) for x in w['used']]
    if any(x is None for x in used):
        raise ValueError('windows file %s: column used holds values other than True / False' % path)
    w['used'] = pd.Series(used, index=w.index, dtype=bool)
    if w['row'].duplicated().any():
        raise ValueError('windows file %s: repeated rows %s'
                         % (path, sorted(set(w['row'][w['row'].duplicated()]))[:10]))
    return w


def load_hier_sets(csv_path: str, windows_csv: Optional[str] = None,
                   class_names: Optional[Sequence[str]] = None,
                   levels: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Read a hierarchy's sets file (SPEC Block 15, amendment 5) and return it
    in the columns Block 15 uses: one row per set, the levels of `levels` in
    that order (default: file order), file order within a level. windows_csv
    defaults to hier_windows.csv beside the file. ValueError listing every
    problem."""
    df = pd.read_csv(csv_path, float_precision='round_trip',
                     dtype={c: str for c in ('set_id', 'level', 'node', OUTSIDE_COLUMN)})
    n = file_dims(df.columns)
    need = list(HIER_REQUIRED) + [CONN_PROB_COLUMN] + params_columns(n)
    missing = [c for c in need if c not in df.columns]
    if missing:
        raise ValueError('sets file %s: missing columns %s; columns found (%d): %s'
                         % (csv_path, missing, len(df.columns), list(df.columns)))
    if len(df) == 0:
        raise ValueError('sets file %s: no rows' % csv_path)
    windows_csv = windows_csv or os.path.join(os.path.dirname(os.path.realpath(csv_path)),
                                              HIER_WINDOWS_NAME)
    if not os.path.isfile(windows_csv):
        raise ValueError('sets file %s: its windows table %s does not exist (--windows)'
                         % (csv_path, windows_csv))
    win = read_hier_windows(windows_csv)
    problems = []
    for c in ('set_id', 'level', 'node'):
        df[c] = df[c].fillna('').astype(str)
    sid = df['set_id']
    dup = sorted(set(sid[sid.duplicated(keep=False)]))
    if dup:
        problems.append('duplicate set_id: %s' % dup)
    ints = {}
    for c in ('cls', 'n_used', 'n_seeds'):
        v = pd.to_numeric(df[c], errors='coerce')
        if v.isna().any() or (v != np.round(v)).any():
            problems.append('column %s has empty or non-integer cells' % c)
            v = v.fillna(-1)
        ints[c] = v.astype('int64')
    if ints['n_seeds'].nunique() != 1 or int(ints['n_seeds'].iloc[0]) < 1:
        problems.append('n_seeds is not one positive value for every set: %s'
                        % sorted(set(ints['n_seeds'].tolist())))
    names = [str(x) for x in class_names] if class_names else None
    out = {c: [] for c in ('well', 'condition', 'reliability', 'source_subregion',
                           'source_window_idx')}
    for i in range(len(df)):
        lev, node, s = df['level'].iloc[i], df['node'].iloc[i], sid.iloc[i]
        well = sub = wdx = NO_INDEX
        cls, n_used = int(ints['cls'].iloc[i]), int(ints['n_used'].iloc[i])
        rel = ''
        m = _NODE_RX[lev][0].match(node) if lev in _NODE_RX else None
        if s != '%s:%s' % (lev, node):
            problems.append('row %d: set_id %r is not <level>:<node> = %r' % (i, s, '%s:%s' % (lev, node)))
        elif lev not in _NODE_RX:
            problems.append('%s: level %r is not one of %s' % (s, lev, sorted(_NODE_RX)))
        elif m is None:
            problems.append('%s: node %r has not the form of level %s' % (s, node, lev))
        else:
            sel = np.ones(len(win), dtype=bool)
            for c, x in zip(_NODE_RX[lev][1], m.groups()):
                sel &= (win[c] == int(x)).to_numpy()
            mine = win[sel]
            if len(mine) == 0:
                problems.append('%s: no window of it in %s' % (s, windows_csv))
            else:
                well = int(mine['well'].iloc[0])
                if lev in ('window', 'region'):
                    sub = int(mine['subregion'].iloc[0])
                if lev == 'window':
                    wdx = int(mine['window_idx'].iloc[0])
                    rel = '' if n_used else NOT_USED
                if set(mine['cls']) != {cls}:
                    problems.append('%s: cls %d, its windows in %s have %s'
                                    % (s, cls, os.path.basename(windows_csv), sorted(set(mine['cls']))))
                if int(mine['used'].sum()) != n_used:
                    problems.append('%s: n_used %d, %s has %d used window(s) of it: the two files are '
                                    'not of one run' % (s, n_used, os.path.basename(windows_csv),
                                                        int(mine['used'].sum())))
        if names is not None and not 0 <= cls < len(names):
            problems.append('%s: cls %d has no name in --class_names %s' % (s, cls, ','.join(names)))
            cond = 'cls%d' % cls
        else:
            cond = names[cls] if names is not None else 'cls%d' % cls
        for c, x in zip(('well', 'condition', 'reliability', 'source_subregion', 'source_window_idx'),
                        (well, cond, rel, sub, wdx)):
            out[c].append(x)
    problems += _numeric_problems(df, sid, n, bool(problems))
    present = list(dict.fromkeys(df['level']))
    order = [str(x) for x in levels] if levels else present
    if len(set(order)) != len(order) or any(x not in present for x in order):
        problems.append('--levels %s: each must be one of the file\'s levels %s, once'
                        % (','.join(order), ','.join(present)))
    if problems:
        raise ValueError('sets file %s refused (%d problem(s)):\n  %s'
                         % (csv_path, len(problems), '\n  '.join(problems)))
    df = df.copy()
    for c, v in out.items():
        df[c] = v
    df['kind'] = df['level']
    df['batch'] = ''
    df['n_seeds'] = ints['n_seeds']
    if OUTSIDE_COLUMN in df.columns:
        df[OUTSIDE_COLUMN] = df[OUTSIDE_COLUMN].fillna('').astype(str)
    kept = pd.concat([df[df['level'] == x] for x in order]).reset_index(drop=True)
    kept.attrs['n_rows_file'] = len(df)           # the file's rows, whatever `levels` keeps
    return kept


def load_sets(csv_path: str) -> pd.DataFrame:
    """Read the first look's sets file (a hierarchy's: load_hier_sets).
    Requires SETS_REQUIRED, CONN_PROB_COLUMN and
    params37_0 .. params37_36; set_id must be unique and match
    ^w(\\d+)_(J|S)$ with the digits equal to the row's `well`; adds the
    column `kind`. Non-finite parameters or conn_prob outside (0, 1] refuse
    (ValueError naming the set_id). Returns one row per set_id, file order."""
    # float_precision='round_trip': pandas' default float parser is not exact
    # (checked 2026-12-04, pandas 3.0.5), and the vectors must reach the
    # simulator bit for bit.
    df = pd.read_csv(csv_path, float_precision='round_trip',
                     dtype={c: str for c in _TEXT_COLUMNS})
    found = list(df.columns)
    need = list(SETS_REQUIRED) + [CONN_PROB_COLUMN] + params_columns()
    missing = [c for c in need if c not in found]
    if missing:
        raise ValueError('sets file %s: missing columns %s; columns found (%d): %s'
                         % (csv_path, missing, len(found), found))
    if len(df) == 0:
        raise ValueError('sets file %s: no rows' % csv_path)
    for c in ('condition', 'batch', 'reliability', 'source_subregion', 'source_window_idx'):
        df[c] = df[c].fillna('').astype(str)
    problems = []
    sid = df['set_id'].fillna('').astype(str)
    dup = sorted(set(sid[sid.duplicated(keep=False)]))
    if dup:
        problems.append('duplicate set_id: %s' % dup)
    wells, kinds = [], []
    for i, (s, w) in enumerate(zip(sid, df['well'])):
        m = _SET_ID_RX.match(s)
        try:
            w_int = int(str(w).strip())
        except ValueError:
            problems.append('%s (row %d): well %r is not an integer' % (s, i, w))
            w_int = None
        if m is None:
            problems.append('row %d: set_id %r does not match w<well>_<J|S>[__<suffix>]' % (i, s))
            kinds.append('')
        else:
            kinds.append(m.group(2))
            if w_int is not None and int(m.group(1)) != w_int:
                problems.append('%s (row %d): set_id names well %s, column well is %d'
                                % (s, i, m.group(1), w_int))
        wells.append(w_int)
    if 'kind' in df.columns:
        for i, (s, k_file, k) in enumerate(zip(sid, df['kind'].fillna(''), kinds)):
            if k and str(k_file) != k:
                problems.append('%s (row %d): column kind is %r, set_id says %r' % (s, i, k_file, k))
    problems += _numeric_problems(df, sid, N_DIMS_FILE, bool(problems))
    if problems:
        raise ValueError('sets file %s refused (%d problem(s)):\n  %s'
                         % (csv_path, len(problems), '\n  '.join(problems)))
    df = df.copy()
    df['set_id'] = sid
    df['well'] = pd.Series(wells, index=df.index, dtype='int64')
    df['kind'] = kinds
    for c in ('source_subregion', 'source_window_idx'):
        df[c] = [_int_or_text(s) for s in df[c]]
    return df.reset_index(drop=True)


# Tolerances of the consistency checks (SPEC Block 15, amendment 2): each
# check catches a wrong column, order, scale or unit (differences of order 1),
# not the printing precision of the file.
TOL_NOMINAL = 1e-9     # (a) |v - n| <= TOL_NOMINAL max(1, |n|)
TOL_THETA = 1e-5       # (b) |theta - e| <= TOL_THETA max(1, |e|)
TOL_NAMED = 1e-2       # (c) |c - p| <= TOL_NAMED |p|  (p = 0: |c| <= TOL_NAMED_ZERO)
TOL_NAMED_ZERO = 1e-12


def _raw_params(row: pd.Series) -> np.ndarray:
    return np.array([float(row[c]) for c in params_columns(file_dims(row.index))], dtype=np.float64)


def vector_38(row: pd.Series, lib: Library) -> np.ndarray:
    """(38,) float64: the row's params37_* in registry order; a row of 37
    values is completed with the library's nominal value of APPENDED_AXIS, a
    row of 38 is taken whole (amendment 5). An axis outside lib.group_idx
    whose value is within check (a)'s bound of the nominal n
    (|v - n| <= 1e-9 max(1, |n|)) is replaced by n itself, the value the
    simulator uses (amendment 2); a value outside the bound is kept, and
    check_sets_against_library refuses it."""
    raw = _raw_params(row)
    p = np.empty(lib.n_dims, dtype=np.float64)
    p[:raw.size] = raw
    if raw.size < lib.n_dims:
        k = lib.param_names.index(APPENDED_AXIS)
        p[k] = float(lib.nominal[k])
    group = set(lib.group_idx)
    for j in range(lib.n_dims):
        n = float(lib.nominal[j])
        if j not in group and abs(p[j] - n) <= TOL_NOMINAL * max(1.0, abs(n)):
            p[j] = n
    return p


def _named_columns(columns: Sequence[str], names: Sequence[str]) -> Dict[str, str]:
    """{column: registry name} for the physical columns: a column named n or
    starting with n + '_' (and not with 'u_', 'theta37_', 'params37_'); a
    column that several names match goes to the longest."""
    out = {}
    for col in columns:
        if col.startswith(('u_', THETA_PREFIX, PARAMS_PREFIX)):
            continue
        hits = [n for n in names if col == n or col.startswith(n + '_')]
        if hits:
            out[col] = max(hits, key=len)
    return out


def consistency_checks(sets: pd.DataFrame, lib: Library, theta_check: bool = True,
                       named_check: bool = True):
    """(problems, stats) of check_sets_against_library; stats[x] for x in
    'a', 'b', 'c' = {'n_columns': int, 'max_frac': float (largest deviation
    as a fraction of its bound; > 1 is a problem), 'skipped': str}."""
    problems = []
    n_file = file_dims(sets.columns)
    raw = np.array([_raw_params(r) for _, r in sets.iterrows()], dtype=np.float64)
    sids = list(sets['set_id'])
    stats = {x: {'n_columns': 0, 'max_frac': 0.0, 'skipped': ''} for x in 'abc'}

    def note(x, frac):
        f = np.where(np.isfinite(frac), frac, np.inf)
        if f.size:
            stats[x]['max_frac'] = max(stats[x]['max_frac'], float(np.max(f)))
        stats[x]['n_columns'] += 1
        return np.where(f > 1.0)[0]

    group = set(lib.group_idx)
    for j in [j for j in range(n_file) if j not in group]:
        n = float(lib.nominal[j])
        bad = note('a', np.abs(raw[:, j] - n) / (TOL_NOMINAL * max(1.0, abs(n))))
        if len(bad):
            problems.append('axis %s (outside the group, cannot be frozen by value) differs '
                            'from the nominal %r by more than %g max(1, |n|) in %d row(s), e.g. '
                            '%s = %r' % (lib.param_names[j], n, TOL_NOMINAL, len(bad),
                                         sids[bad[0]], float(raw[bad[0], j])))
    present = [c for c in theta_columns(n_file) if c in sets.columns]
    if not theta_check:
        stats['b']['skipped'] = '--no_theta_check'
    elif not present:
        stats['b']['skipped'] = 'no theta37_* columns'
    elif len(present) != n_file:
        problems.append('theta check: %d of %d theta37_* columns present'
                        % (len(present), n_file))
    else:
        log_set = set(lib.log_idx)
        for j, c in enumerate(theta_columns(n_file)):
            th = pd.to_numeric(sets[c], errors='coerce').to_numpy(dtype=np.float64)
            with np.errstate(divide='ignore', invalid='ignore'):
                e = np.log(raw[:, j]) if j in log_set else raw[:, j]
                frac = np.abs(th - e) / (TOL_THETA * np.maximum(1.0, np.abs(e)))
            bad = note('b', frac)
            if len(bad):
                i = bad[0]
                problems.append('theta check: %s (axis %d %s, %s) disagrees with %s%d by more '
                                'than %g max(1, |e|) in %d row(s), e.g. %s: theta %r, expected %r'
                                % (c, j, lib.param_names[j], 'log' if j in log_set else 'linear',
                                   PARAMS_PREFIX, j, TOL_THETA, len(bad), sids[i],
                                   float(th[i]), float(e[i])))
    if not named_check:
        stats['c']['skipped'] = '--no_named_check'
    else:
        vecs = np.array([vector_38(r, lib) for _, r in sets.iterrows()], dtype=np.float64)
        named = _named_columns(list(sets.columns), lib.param_names)
        if not named:
            stats['c']['skipped'] = 'no named columns'
        for col, n in named.items():
            j = lib.param_names.index(n)
            v = pd.to_numeric(sets[col], errors='coerce').to_numpy(dtype=np.float64)
            p = vecs[:, j]
            with np.errstate(divide='ignore', invalid='ignore'):
                frac = np.where(p == 0.0, np.abs(v) / TOL_NAMED_ZERO,
                                np.abs(v - p) / (TOL_NAMED * np.abs(p)))
            bad = note('c', frac)
            if len(bad):
                i = bad[0]
                problems.append('named check: column %s disagrees with axis %d %s by more than '
                                '%g |p| in %d row(s), e.g. %s: %r vs %r'
                                % (col, j, n, TOL_NAMED, len(bad), sids[i], float(v[i]), float(p[i])))
    return problems, stats


def check_sets_against_library(sets: pd.DataFrame, lib: Library,
                               theta_check: bool = True,
                               named_check: bool = True) -> List[str]:
    """Return the list of problems (empty = consistent); never raises for a
    data problem. Tolerances of amendment 2 (each check catches a wrong
    column, order, scale or unit, not the file's printing precision):

    (a) Every axis outside lib.group_idx (DeltaT, VT, gL) must equal the
        library's nominal value n in every row, |v - n| <= 1e-9 max(1, |n|)
        (they cannot be frozen by value; vector_38 then stores n itself).
    (b) theta_check, when the columns theta37_* exist: for each axis j < 37,
        theta37_j must agree with e_j = ln(params37_j) on the library's log
        axes and params37_j on the others, |theta37_j - e_j| <= 1e-5
        max(1, |e_j|). This ties the file's column order and scales to the
        library's registry.
    (c) named_check: for each registry name n, a column named n or starting
        with n + '_' (and not with 'u_', 'theta37_', 'params37_') must agree
        with the vector at the index of n, |c - p| <= 1e-2 |p| (p = 0:
        |c| <= 1e-12); a name with no such column is skipped.
    """
    return consistency_checks(sets, lib, theta_check, named_check)[0]


def distinct_vectors(sets: pd.DataFrame, lib: Library, merge: bool = True) -> List[Dict]:
    """Group the sets by (vector_38, conn_prob), exact equality, in order of
    first appearance. Each item: {'vector_idx': k, 'set_ids': [...],
    'params': [38 floats], 'conn_prob': float}. merge False (amendment 5): one
    item per set, equal vectors included."""
    out: List[Dict] = []
    by_key: Dict[tuple, int] = {}
    for _, row in sets.iterrows():
        p = vector_38(row, lib)
        c = float(row[CONN_PROB_COLUMN])
        key = tuple(float(x) for x in p) + (c,)
        if not merge:
            key = (len(out),) + key          # never seen before: one vector per set
        if key not in by_key:
            by_key[key] = len(out)
            out.append({'vector_idx': len(out), 'set_ids': [],
                        'params': [float(x) for x in p], 'conn_prob': c})
        out[by_key[key]]['set_ids'].append(str(row['set_id']))
    return out


def freeze_spec(params: Sequence[float], lib: Library) -> str:
    """'NAME=VALUE,...' over lib.group_idx in increasing index, VALUE written
    with repr(float(v)) so that float(VALUE) == v exactly."""
    p = list(params)
    if len(p) != lib.n_dims:
        raise ValueError('freeze_spec: %d values for a %d-D registry' % (len(p), lib.n_dims))
    return ','.join('%s=%s' % (lib.param_names[j], repr(float(p[j])))
                    for j in sorted(lib.group_idx))


def sweep_argv(cfg: ReplayConfig, lib_dir: str, out_dir: str, scratch_root: str,
               conn_prob: float, freeze: str, seed_master: int,
               n_seeds: int) -> List[str]:
    """The argument list of HPC_main_sweep.py for one vector (without the
    interpreter and the script path): every option submit_LCDUP.sh passes,
    with --n_workers n_seeds, --n_topologies cfg.n_topologies,
    --conn_prob_lo = --conn_prob_hi = repr(conn_prob), --sweep_group
    cfg.sweep_group, --freeze freeze, --seed_master seed_master, and
    --conn_periodic only when cfg.conn_periodic."""
    c = repr(float(conn_prob))
    argv = [
        '--out_dir', str(out_dir),
        '--lib_dir', str(lib_dir),
        '--scratch_root', str(scratch_root),
        '--n_workers', str(int(n_seeds)),
        '--n_topologies', str(int(cfg.n_topologies)),
        '--n_params_per_worker', str(int(cfg.n_params_per_worker)),
        '--conn_prob_lo', c,
        '--conn_prob_hi', c,
        '--conn_rule', cfg.conn_rule,
        '--simtime', repr(float(cfg.simtime)),
        '--mode', cfg.mode,
        '--sweep_group', cfg.sweep_group,
        '--freeze', freeze,
        '--Nn', str(int(cfg.Nn)),
        '--Na', str(int(cfg.Na)),
        '--density', repr(float(cfg.density)),
        '--density_astro', repr(float(cfg.density_astro)),
        '--c_max', repr(float(cfg.c_max)),
        '--displ_bias', repr(float(cfg.displ_bias)),
        '--topology_mode', cfg.topology_mode,
        '--gj_dist', repr(float(cfg.gj_dist)),
        '--gj_max_dist', repr(float(cfg.gj_max_dist)),
        '--stoa_cutoff', repr(float(cfg.stoa_cutoff)),
        '--stoa_gate_lo', repr(float(cfg.stoa_gate_lo)),
        '--stoa_gate_hi', repr(float(cfg.stoa_gate_hi)),
        '--seed_stoa_gate', str(int(cfg.seed_stoa_gate)),
        '--stoa_sigma', repr(float(cfg.stoa_sigma)),
        '--seed_device', str(int(cfg.seed_device)),
        '--seed_neuron', str(int(cfg.seed_neuron)),
        '--seed_synapse', str(int(cfg.seed_synapse)),
        '--seed_astro', str(int(cfg.seed_astro)),
        '--dpi', str(int(cfg.dpi)),
        '--seed_master', str(int(seed_master)),
    ]
    if cfg.conn_periodic:
        argv.append('--conn_periodic')
    return argv


# ------------------------------------------------------------------ plan ---

def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _native(v):
    """numpy scalars -> Python scalars, for JSON."""
    if isinstance(v, np.generic):
        return v.item()
    return v


def _read_columns(csv_path: str) -> List[str]:
    return list(pd.read_csv(csv_path, nrows=0).columns)


def build_plan(sets_csv: str, lib_dir: str, out_dir: str, tag: str, seed_base: int,
               n_seeds: Optional[int] = None, cfg: Optional[ReplayConfig] = None,
               theta_check: bool = True, named_check: bool = True,
               limit: Optional[int] = None, windows_csv: Optional[str] = None,
               class_names: Optional[Sequence[str]] = None,
               levels: Optional[Sequence[str]] = None) -> Dict:
    """Assemble the plan (schema PLAN_SCHEMA) without writing anything.
    Vector k gets seed_master = seed_base + k and sweep_dir = SWEEP_DIR_FMT % k.
    A non-empty check_sets_against_library() result raises ValueError with
    every problem listed. limit keeps the first `limit` vectors. n_seeds None:
    2 for the first look's file, the file's own n_seeds for a hierarchy's.
    windows_csv, class_names, levels: a hierarchy's file only (amendment 5)."""
    cfg = cfg or ReplayConfig()
    fmt = sets_format(_read_columns(sets_csv))
    if fmt == 'look' and (windows_csv or class_names or levels):
        raise ValueError('--windows, --class_names and --levels are for a hierarchy\'s sets file '
                         '(columns level and node); %s has none' % sets_csv)
    sets = (load_hier_sets(sets_csv, windows_csv, class_names, levels) if fmt == 'hier'
            else load_sets(sets_csv))
    if n_seeds is None:
        n_seeds = int(sets['n_seeds'].iloc[0]) if fmt == 'hier' else 2
    if int(n_seeds) < 1:
        raise ValueError('n_seeds must be >= 1 (got %r)' % n_seeds)
    if int(seed_base) < 0:
        raise ValueError('seed_base must be >= 0 (got %r)' % seed_base)
    if limit is not None and int(limit) < 1:
        raise ValueError('limit must be >= 1 (got %r)' % limit)
    lib = load_library(lib_dir, cfg.sweep_group)
    problems, stats = consistency_checks(sets, lib, theta_check, named_check)
    if problems:
        raise ValueError('plan refused: %d problem(s) between %s and the library %s:\n  %s'
                         % (len(problems), sets_csv, lib.lib_dir, '\n  '.join(problems)))
    vectors = distinct_vectors(sets, lib, merge=(fmt == 'look'))
    if limit is not None:
        vectors = vectors[:int(limit)]
    vec_of = {s: v['vector_idx'] for v in vectors for s in v['set_ids']}
    out_dir = os.path.realpath(out_dir)
    own_seed = {}
    if 'seed_master' in sets.columns:      # amendment 4: a row may carry its seed_master
        for sid, sm in zip(sets['set_id'].astype(str), sets['seed_master']):
            own_seed[sid] = int(sm)
    for v in vectors:
        k = v['vector_idx']
        mine = sorted(set(own_seed[s] for s in v['set_ids'] if s in own_seed))
        if len(mine) > 1:
            raise ValueError('plan refused: the sets %s of one vector carry different seed_master %s'
                             % (v['set_ids'], mine))
        v['seed_master'] = mine[0] if mine else int(seed_base) + k
        v['sweep_dir'] = SWEEP_DIR_FMT % k
        v['freeze'] = freeze_spec(v['params'], lib)
    set_rows = []
    for _, r in sets.iterrows():
        sid = str(r['set_id'])
        if sid not in vec_of:
            continue
        set_rows.append({'set_id': sid, 'well': int(r['well']), 'condition': str(r['condition']),
                         'kind': str(r['kind']), 'batch': str(r['batch']),
                         'reliability': str(r['reliability']),
                         'source_subregion': _native(r['source_subregion']),
                         'source_window_idx': _native(r['source_window_idx']),
                         'vector_idx': int(vec_of[sid])})
    plan = {
        'schema': PLAN_SCHEMA,
        'tag': str(tag),
        'created_utc': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
        'sets_csv': os.path.realpath(sets_csv),
        'sets_csv_sha256': _sha256(sets_csv),
        'lib_dir': lib.lib_dir,
        'lib_sha256': {f: _sha256(os.path.join(lib.lib_dir, f)) for f in LIB_HASHED},
        'n_dims': lib.n_dims,
        'param_names': list(lib.param_names),
        'config': dataclasses.asdict(cfg),
        'n_seeds': int(n_seeds),
        'seed_base': int(seed_base),
        'out_dir': out_dir,
        'n_rows_file': int(sets.attrs.get('n_rows_file', len(sets))),
        'checks': stats,
        'vectors': vectors,
        'sets': set_rows,
    }
    if fmt == 'hier':                       # amendment 5: keys of a hierarchy's plan only
        path = os.path.realpath(windows_csv or os.path.join(
            os.path.dirname(os.path.realpath(sets_csv)), HIER_WINDOWS_NAME))
        ranges: Dict[str, List[int]] = {}
        for st in set_rows:                 # the sets are in level order, one vector each
            k = st['vector_idx']
            r = ranges.setdefault(st['kind'], [k, k])
            r[1] = k + 1
        outside = ({} if OUTSIDE_COLUMN not in sets.columns else
                   {str(a): str(b) for a, b in zip(sets['set_id'], sets[OUTSIDE_COLUMN])
                    if b and str(a) in vec_of})
        plan.update(sets_format=fmt, windows_csv=path, windows_csv_sha256=_sha256(path),
                    merge=False, outside_reference_box=outside, level_ranges=ranges)
    return plan


_PLAN_KEYS = ('schema', 'tag', 'created_utc', 'sets_csv', 'sets_csv_sha256', 'lib_dir',
              'lib_sha256', 'n_dims', 'param_names', 'config', 'n_seeds', 'seed_base',
              'out_dir', 'vectors', 'sets')
_VECTOR_KEYS = ('vector_idx', 'set_ids', 'params', 'conn_prob', 'seed_master', 'sweep_dir', 'freeze')
_SET_KEYS = ('set_id', 'well', 'condition', 'kind', 'batch', 'reliability',
             'source_subregion', 'source_window_idx', 'vector_idx')


def write_plan(plan: Dict, out_dir: str) -> str:
    """Write <out_dir>/replay_plan.json atomically; refuses to overwrite a
    plan that differs. Returns the path."""
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, PLAN_NAME)
    if os.path.exists(path):
        with open(path) as fh:
            old = json.load(fh)
        strip = lambda d: {k: v for k, v in d.items() if k != 'created_utc'}  # noqa: E731
        if strip(old) != strip(json.loads(json.dumps(plan))):
            raise ValueError('%s exists and differs from the new plan: refusing to overwrite '
                             '(choose a new tag or move the old campaign)' % path)
        return path
    tmp = path + '.tmp-%d' % os.getpid()
    with open(tmp, 'w') as fh:
        json.dump(plan, fh, indent=1, allow_nan=False)
        fh.write('\n')
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)
    return path


def read_plan(path: str) -> Dict:
    """Read and validate a plan (schema, required keys)."""
    with open(path) as fh:
        plan = json.load(fh)
    problems = []
    if plan.get('schema') != PLAN_SCHEMA:
        problems.append('schema %r (expected %d)' % (plan.get('schema'), PLAN_SCHEMA))
    problems += ['missing key %r' % k for k in _PLAN_KEYS if k not in plan]
    if not problems:
        n = plan['n_dims']
        if len(plan['param_names']) != n:
            problems.append('%d param_names for n_dims %d' % (len(plan['param_names']), n))
        for i, v in enumerate(plan['vectors']):
            miss = [k for k in _VECTOR_KEYS if k not in v]
            if miss:
                problems.append('vector %d: missing %s' % (i, miss))
                continue
            if v['vector_idx'] != i:
                problems.append('vector %d has vector_idx %r' % (i, v['vector_idx']))
            if len(v['params']) != n:
                problems.append('vector %d: %d params' % (i, len(v['params'])))
        nv = len(plan['vectors'])
        for s in plan['sets']:
            miss = [k for k in _SET_KEYS if k not in s]
            if miss:
                problems.append('set %r: missing %s' % (s.get('set_id'), miss))
            elif not 0 <= s['vector_idx'] < nv:
                problems.append('set %r: vector_idx %r out of range' % (s['set_id'], s['vector_idx']))
        if int(plan['n_seeds']) < 1:
            problems.append('n_seeds %r' % plan['n_seeds'])
    if problems:
        raise ValueError('plan %s invalid: %s' % (path, '; '.join(problems)))
    here = os.path.dirname(os.path.realpath(path))
    if os.path.realpath(plan['out_dir']) != here:
        print('[replay] note: plan written for %s, read from %s: using %s'
              % (plan['out_dir'], here, here))
        plan['out_dir'] = here
    return plan


def plan_summary(plan: Dict) -> List[str]:
    """The lines `plan` prints."""
    vecs = plan['vectors']
    shared = [v['set_ids'] for v in vecs if len(v['set_ids']) > 1]
    wells: Dict[str, set] = {}
    for s in plan['sets']:
        wells.setdefault(s['condition'], set()).add(s['well'])
    if plan.get('merge') is False:             # a hierarchy's plan (amendment 5)
        vector_lines = ['[replay] vectors        : %d (one per set)' % len(vecs)]
    else:
        vector_lines = ['[replay] distinct vectors: %d' % len(vecs),
                        '[replay] shared vectors : %d %s' % (len(shared), ' '.join('+'.join(s) for s in shared))]
    lines = [
        '[replay] tag            : %s' % plan['tag'],
        '[replay] sets file      : %s (%d rows; sha256 %s)'
        % (plan['sets_csv'], plan.get('n_rows_file', len(plan['sets'])), plan['sets_csv_sha256'][:12]),
        '[replay] library        : %s (N_DIMS %d)' % (plan['lib_dir'], plan['n_dims']),
        '[replay] set_ids planned: %d' % len(plan['sets']),
        *vector_lines,
        '[replay] wells per condition: %s'
        % ', '.join('%s %d' % (c, len(w)) for c, w in sorted(wells.items())),
        '[replay] runs           : %d vectors x %d seeds = %d (one topology per vector)'
        % (len(vecs), plan['n_seeds'], len(vecs) * plan['n_seeds']),
        '[replay] seed_master    : %d .. %d'
        % (plan['seed_base'], plan['seed_base'] + max(len(vecs) - 1, 0)),
        '[replay] simulator      : %s, %s s, c_max %s um, density %s /mm^2'
        % (plan['config']['mode'], plan['config']['simtime'], plan['config']['c_max'],
           plan['config']['density']),
    ]
    for x, what in (('a', 'axes outside the group vs nominal'), ('b', 'theta37 vs params37'),
                    ('c', 'named columns vs params37')):
        st = plan.get('checks', {}).get(x)
        if st is None:
            continue
        if st['skipped']:
            lines.append('[replay] check (%s) %-34s: skipped (%s)' % (x, what, st['skipped']))
        else:
            lines.append('[replay] check (%s) %-34s: %d columns, largest deviation %.3g of the bound'
                         % (x, what, st['n_columns'], st['max_frac']))
    if plan.get('sets_format') == 'hier':
        out = plan['outside_reference_box']
        axes: Dict[str, int] = {}
        for a in out.values():
            for x in a.split(';'):
                axes[x] = axes.get(x, 0) + 1
        lines += [
            '[replay] windows table  : %s (sha256 %s)' % (plan['windows_csv'],
                                                          plan['windows_csv_sha256'][:12]),
            '[replay] one run per set: equal vectors are not merged (%d set(s) share theirs)'
            % _n_sharing(vecs),
            '[replay] outside the reference campaign\'s own box, run as given: %d set(s)%s'
            % (len(out), ''.join(' %s %d' % kv for kv in sorted(axes.items()))),
        ]
        lines += ['[replay] range %s=%d:%d' % (k, r[0], r[1])
                  for k, r in plan['level_ranges'].items()]
    lines += [
        '[replay] out            : %s' % plan['out_dir'],
        '[replay] n_vectors=%d' % len(vecs),
    ]
    return lines


def _n_sharing(vectors: Sequence[Dict]) -> int:
    """How many vectors are equal, conn_prob included, to another one."""
    seen: Dict[tuple, int] = {}
    keys = [tuple(v['params']) + (v['conn_prob'],) for v in vectors]
    for k in keys:
        seen[k] = seen.get(k, 0) + 1
    return sum(1 for k in keys if seen[k] > 1)


# ------------------------------------------------------------------- run ---

def _sweep_path(plan: Dict, k: int) -> str:
    return os.path.join(plan['out_dir'], plan['vectors'][k]['sweep_dir'])


def vector_state(plan: Dict, k: int) -> str:
    """'done' when the vector's topo_00000 holds n_seeds sidecars
    iter_*.json; 'absent' when its sweep dir does not exist; 'partial'
    otherwise."""
    d = _sweep_path(plan, k)
    if not os.path.isdir(d):
        return 'absent'
    topo = os.path.join(d, 'topo_00000')
    n = 0
    if os.path.isdir(topo):
        n = sum(1 for f in os.listdir(topo) if f.startswith('iter_') and f.endswith('.json'))
    return 'done' if n == int(plan['n_seeds']) else 'partial'


def _utc_stamp() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')


def run_vector(plan: Dict, k: int, python: str, scratch_root: Optional[str] = None) -> int:
    """Run vector k: skip when 'done' (return 0); rename a 'partial' sweep dir
    to <dir>.partial-<UTC stamp> first; then run
    [python, <lib_dir>/HPC_main_sweep.py] + sweep_argv(...) with stdout and
    stderr in <sweep dir>/replay_sweep.log, then the same script with
    --rebuild_manifest_only. Returns the sweep's exit status."""
    v = plan['vectors'][k]
    d = _sweep_path(plan, k)
    state = vector_state(plan, k)
    if state == 'done':
        print('[replay] vector %d (%s): done, skipped' % (k, v['sweep_dir']), flush=True)
        return 0
    if state == 'partial':
        dest = '%s.partial-%s' % (d, _utc_stamp())
        n = 1
        while os.path.exists(dest):
            n += 1
            dest = '%s.partial-%s-%d' % (d, _utc_stamp(), n)
        os.rename(d, dest)
        print('[replay] vector %d: partial sweep dir renamed to %s' % (k, os.path.basename(dest)),
              flush=True)
    os.makedirs(d)
    scratch = (os.path.join(scratch_root, v['sweep_dir']) if scratch_root
               else os.path.join(d, '_scratch'))
    os.makedirs(scratch, exist_ok=True)
    cfg = ReplayConfig(**plan['config'])
    script = os.path.join(plan['lib_dir'], 'HPC_main_sweep.py')
    argv = sweep_argv(cfg, plan['lib_dir'], d, scratch, v['conn_prob'], v['freeze'],
                      v['seed_master'], plan['n_seeds'])
    env = dict(os.environ)
    env.setdefault('OMP_NUM_THREADS', '1')
    log = os.path.join(d, 'replay_sweep.log')
    t0 = time.time()
    print('[replay] vector %d (%s): sets %s, conn_prob %r, seed_master %d: started'
          % (k, v['sweep_dir'], '+'.join(v['set_ids']), v['conn_prob'], v['seed_master']), flush=True)
    with open(log, 'w') as fh:
        fh.write('# %s %s\n' % (python, ' '.join([script] + argv)))
        fh.flush()
        rc = subprocess.run([python, script] + argv, stdout=fh, stderr=subprocess.STDOUT,
                            cwd=plan['lib_dir'], env=env).returncode
        fh.write('# exit %d\n# %s %s --rebuild_manifest_only --out_dir %s\n' % (rc, python, script, d))
        fh.flush()
        rc2 = subprocess.run([python, script, '--rebuild_manifest_only', '--out_dir', d],
                             stdout=fh, stderr=subprocess.STDOUT, cwd=plan['lib_dir'],
                             env=env).returncode
        fh.write('# rebuild exit %d\n' % rc2)
    print('[replay] vector %d (%s): exit %d, manifest rebuild exit %d, %.0f s, state %s'
          % (k, v['sweep_dir'], rc, rc2, time.time() - t0, vector_state(plan, k)), flush=True)
    return rc


def parse_range(text: str, n: int) -> range:
    """'A:B' -> range(A, B), 0 <= A < B <= n; ValueError otherwise."""
    m = re.match(r'^(\d+):(\d+)$', str(text))
    a, b = (int(m.group(1)), int(m.group(2))) if m else (0, 0)
    if not 0 <= a < b <= n:
        raise ValueError('--range %r: expected A:B with 0 <= A < B <= %d' % (text, n))
    return range(a, b)


def run_all(plan: Dict, jobs: int, python: str, scratch_root: Optional[str] = None,
            indices: Optional[Sequence[int]] = None) -> Dict[int, int]:
    """run_vector for every vector (or those of `indices`), `jobs` at a time
    (each uses n_seeds processes). Returns {vector_idx: exit status}."""
    jobs = max(1, int(jobs))
    out: Dict[int, int] = {}
    todo = range(len(plan['vectors'])) if indices is None else indices
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futs = {pool.submit(run_vector, plan, k, python, scratch_root): k for k in todo}
        for f in as_completed(futs):
            k = futs[f]
            try:
                out[k] = f.result()
            except OSError as exc:    # a file-system error of one vector: the others go on
                print('[replay] vector %d: %s: %s' % (k, type(exc).__name__, exc), flush=True)
                out[k] = 1
    return dict(sorted(out.items()))


# ---------------------------------------------------------------- verify ---

def activity_class(frac_active: float, mean_fr_hz: float, cfg: ReplayConfig) -> str:
    """D-004, in this order: 'silent' (frac_active < 0.1), 'saturated'
    (mean rate >= 300 Hz), 'high' (> 20 Hz), 'active'."""
    fa, fr = float(frac_active), float(mean_fr_hz)
    if not (np.isfinite(fa) and np.isfinite(fr)):
        raise ValueError('activity_class: non-finite frac_active %r or mean rate %r' % (fa, fr))
    if fa < cfg.silent_frac_active:
        return 'silent'
    if fr >= cfg.saturated_rate_hz:
        return 'saturated'
    if fr > cfg.high_rate_hz:
        return 'high'
    return 'active'


def _failed_slots(topo_dir: str) -> Dict[int, Dict]:
    """{iter_idx: the slot's last record} from topo_00000/_failures.jsonl."""
    path = os.path.join(topo_dir, '_failures.jsonl')
    out: Dict[int, Dict] = {}
    if not os.path.isfile(path):
        return out
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                print('[replay] warning: unreadable line in %s' % path)
                continue
            if int(rec.get('topo_idx', 0)) == 0 and 'iter_idx' in rec:
                out[int(rec['iter_idx'])] = rec
    return out


def _num(x):
    """A finite float, or NaN (absent, null, not a number, not finite)."""
    if x is None or isinstance(x, bool):
        return np.nan
    try:
        v = float(x)
    except (TypeError, ValueError):
        return np.nan
    return v if np.isfinite(v) else np.nan


def _int(x):
    """An integer, or None (absent, null, bool, float, text)."""
    if isinstance(x, (int, np.integer)) and not isinstance(x, (bool, np.bool_)):
        return int(x)
    return None


def verify(plan: Dict) -> pd.DataFrame:
    """Read every run back and return the index (INDEX_COLUMNS), one row per
    (set_id, run seed slot s = iter_idx).

    status: 'ok' when iter_<s>.json exists, its 'params' equal the planned
    vector exactly (numpy.array_equal on float64) and its 'conn_prob' equals
    the planned one exactly; 'mismatch' when it exists and either differs;
    'failed' when the slot has a record in _failures.jsonl; 'missing'
    otherwise. Also checks that the run seeds of a vector's 'ok' runs are
    distinct (else 'mismatch')."""
    cfg = ReplayConfig(**plan['config'])
    n_s = int(plan['n_seeds'])
    runs: Dict[int, List[Dict]] = {}
    for v in plan['vectors']:
        k = v['vector_idx']
        topo = os.path.join(plan['out_dir'], v['sweep_dir'], 'topo_00000')
        want = np.asarray(v['params'], dtype=np.float64)
        failed = _failed_slots(topo)
        slots = []
        for s in range(n_s):
            r = {'status': 'missing', 'seed_run': None, 'n_neuronal_spikes': None,
                 'mean_FR_Hz': np.nan, 'frac_active': np.nan, 'activity_class': '',
                 'npz_relpath': '', 'why': ''}
            side = os.path.join(topo, 'iter_%05d.json' % s)
            if os.path.isfile(side):
                try:
                    with open(side) as fh:
                        j = json.load(fh)
                except (OSError, json.JSONDecodeError) as exc:
                    r.update(status='mismatch', why='unreadable sidecar (%s)' % exc)
                    slots.append(r)
                    continue
                got = np.asarray(j.get('params', []), dtype=np.float64)
                c = j.get('conn_prob')
                same_p = got.shape == want.shape and np.array_equal(got, want)
                same_c = c is not None and float(c) == float(v['conn_prob'])
                r.update(seed_run=_int(j.get('seed_run')),
                         n_neuronal_spikes=_int(j.get('n_neuronal_spikes')),
                         mean_FR_Hz=_num(j.get('mean_FR_Hz')), frac_active=_num(j.get('frac_active')))
                # amendment 3 (final check F2): an ok run has every cell filled
                unread = [k for k in ('seed_run', 'n_neuronal_spikes') if r[k] is None]
                unread += [k for k in ('mean_FR_Hz', 'frac_active') if not np.isfinite(r[k])]
                if same_p and same_c and not unread:
                    r['status'] = 'ok'
                else:
                    why = []
                    if unread:
                        why.append('sidecar lacks a finite or integer %s (absent, null or '
                                   'not finite)' % '/'.join(unread))
                    if not same_p:
                        bad = ([plan['param_names'][i] for i in np.where(got != want)[0]]
                               if got.shape == want.shape else ['shape %s' % (got.shape,)])
                        why.append('params differ: %s' % bad)
                    if not same_c:
                        why.append('conn_prob %r != %r' % (c, v['conn_prob']))
                    r.update(status='mismatch', why='; '.join(why))
            elif s in failed:
                r.update(status='failed', seed_run=failed[s].get('seed_run'),
                         why='record in _failures.jsonl (%s)' % failed[s].get('error_type', '?'))
            slots.append(r)
        seeds = [r['seed_run'] for r in slots if r['status'] == 'ok']
        dup = {x for x in seeds if seeds.count(x) > 1}
        for r in slots:
            if r['status'] == 'ok' and r['seed_run'] in dup:
                r.update(status='mismatch', why='seed_run %r shared by two runs' % r['seed_run'])
        for s, r in enumerate(slots):
            if r['status'] == 'ok':
                r['npz_relpath'] = '%s/topo_00000/iter_%05d.npz' % (v['sweep_dir'], s)
                r['activity_class'] = activity_class(r['frac_active'], r['mean_FR_Hz'], cfg)
        runs[k] = slots
    rows = []
    for st in plan['sets']:
        v = plan['vectors'][st['vector_idx']]
        for s, r in enumerate(runs[v['vector_idx']]):
            rows.append({
                'set_id': st['set_id'], 'well': st['well'], 'condition': st['condition'],
                'kind': st['kind'], 'batch': st['batch'], 'reliability': st['reliability'],
                'source_subregion': st['source_subregion'],
                'source_window_idx': st['source_window_idx'],
                'vector_idx': v['vector_idx'], 'n_sets_sharing': len(v['set_ids']),
                'sweep_dir': v['sweep_dir'], 'topo_idx': 0, 'iter_idx': s,
                'status': r['status'], 'seed_run': r['seed_run'], 'conn_prob': v['conn_prob'],
                'n_neuronal_spikes': r['n_neuronal_spikes'], 'mean_FR_Hz': r['mean_FR_Hz'],
                'frac_active': r['frac_active'], 'activity_class': r['activity_class'],
                'npz_relpath': r['npz_relpath'], '_why': r['why']})
    df = pd.DataFrame(rows, columns=list(INDEX_COLUMNS) + ['_why'])
    for c in ('seed_run', 'n_neuronal_spikes'):
        df[c] = pd.array([None if x is None or pd.isna(x) else int(x) for x in df[c]], dtype='Int64')
    for c in ('well', 'vector_idx', 'n_sets_sharing', 'topo_idx', 'iter_idx'):
        df[c] = df[c].astype('int64')
    for c in ('conn_prob', 'mean_FR_Hz', 'frac_active'):
        df[c] = df[c].astype('float64')
    df.attrs['why'] = list(df.pop('_why'))
    return df


STATUSES = ('ok', 'mismatch', 'failed', 'missing')
CLASSES = ('silent', 'active', 'high', 'saturated')


def report_lines(plan: Dict, index: pd.DataFrame) -> List[str]:
    why = index.attrs.get('why', [''] * len(index))
    lines = ['replay report: %s' % plan['tag'],
             'plan    : %s' % os.path.join(plan['out_dir'], PLAN_NAME),
             'written : %s' % _utc_stamp(),
             '%d set_ids, %d vectors, %d seeds per vector' % (len(plan['sets']), len(plan['vectors']),
                                                               plan['n_seeds']),
             '']
    for v in plan['vectors']:
        k = v['vector_idx']
        sub = index[index['vector_idx'] == k].drop_duplicates('iter_idx')
        lines.append('vector %d  %s  conn_prob %r  seed_master %d  sets %s'
                     % (k, v['sweep_dir'], v['conn_prob'], v['seed_master'], ' '.join(v['set_ids'])))
        for i, r in sub.iterrows():
            fr = '' if pd.isna(r['mean_FR_Hz']) else '%.4g Hz' % r['mean_FR_Hz']
            fa = '' if pd.isna(r['frac_active']) else '%.3f' % r['frac_active']
            lines.append('    run %d  %-8s  seed_run %-11s  mean_FR %-11s  frac_active %-6s  %s%s'
                         % (r['iter_idx'], r['status'],
                            '' if pd.isna(r['seed_run']) else str(int(r['seed_run'])),
                            fr, fa, r['activity_class'], ('  (%s)' % why[i]) if why[i] else ''))
    runs = index.drop_duplicates(['vector_idx', 'iter_idx'])
    lines += ['', 'runs per status (%d planned runs):' % len(runs)]
    for st in STATUSES:
        lines.append('    %-9s %d' % (st, int((runs['status'] == st).sum())))
    ok = runs[runs['status'] == 'ok']
    lines += ['ok runs per activity class (D-004):']
    for c in CLASSES:
        lines.append('    %-9s %d' % (c, int((ok['activity_class'] == c).sum())))
    lines.append('index rows (set_id x run): %d, status ok: %d'
                 % (len(index), int((index['status'] == 'ok').sum())))
    return lines


def write_outputs(plan: Dict, index: pd.DataFrame) -> None:
    """Write replay_index.csv and replay_report.txt (per vector: set_ids,
    status of each run, mean_FR_Hz, frac_active, activity class; then the
    counts per status and per class) in the plan's out_dir."""
    out = plan['out_dir']
    tmp = os.path.join(out, INDEX_NAME + '.tmp')
    index[list(INDEX_COLUMNS)].to_csv(tmp, index=False)
    os.replace(tmp, os.path.join(out, INDEX_NAME))
    tmp = os.path.join(out, REPORT_NAME + '.tmp')
    with open(tmp, 'w') as fh:
        fh.write('\n'.join(report_lines(plan, index)) + '\n')
    os.replace(tmp, os.path.join(out, REPORT_NAME))


# ------------------------------------------------------------------- CLI ---

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog='replay_sets.py',
                                description='Simulate prescribed parameter vectors (SPEC Block 15).')
    sub = p.add_subparsers(dest='cmd', required=True)
    d = ReplayConfig()
    a = sub.add_parser('plan', help='check the sets file against the library and write the plan')
    a.add_argument('--sets', required=True, help='the sets file (CSV)')
    a.add_argument('--lib_dir', required=True, help='the freeze-patched 38-D pipeline copy')
    a.add_argument('--out', required=True, help='campaign folder (gets replay_plan.json)')
    a.add_argument('--tag', required=True)
    a.add_argument('--seed_base', type=int, required=True,
                   help='vector k runs with --seed_master seed_base + k (from seed_alloc.py)')
    a.add_argument('--n_seeds', type=int, default=None,
                   help='runs per vector, one topology (default 2; a hierarchy\'s file: its n_seeds)')
    a.add_argument('--windows', default=None,
                   help='a hierarchy\'s file: its hier_windows.csv (default: beside --sets)')
    a.add_argument('--class_names', default=None, metavar='A,B,...',
                   help='a hierarchy\'s file: the condition written for cls 0, 1, ...')
    a.add_argument('--levels', default=None, metavar='L1,L2,...',
                   help='a hierarchy\'s file: the levels to run, in this order (default: all, file order)')
    a.add_argument('--simtime', type=float, default=d.simtime, help='s (default %(default)s)')
    a.add_argument('--c_max', type=float, default=d.c_max, help='um (default %(default)s)')
    a.add_argument('--density', type=float, default=d.density,
                   help='neurons/mm^2 (default %(default)s)')
    a.add_argument('--limit', type=int, default=None, help='keep the first N vectors')
    a.add_argument('--dry', action='store_true', help='print the summary, write nothing')
    a.add_argument('--no_theta_check', action='store_true')
    a.add_argument('--no_named_check', action='store_true')
    r = sub.add_parser('run', help='run the planned vectors (a vector already done is skipped)')
    r.add_argument('--plan', required=True)
    g = r.add_mutually_exclusive_group(required=True)
    g.add_argument('--index', type=int, help='run vector K only')
    g.add_argument('--all', action='store_true', help='run every vector')
    g.add_argument('--range', metavar='A:B', help='run the vectors A <= k < B')
    r.add_argument('--jobs', type=int, default=1, help='vectors at once (each uses n_seeds cores)')
    r.add_argument('--python', default=sys.executable, help='interpreter for the sweep')
    r.add_argument('--scratch_root', default=None, help='Brian2 build folders (default: per sweep dir)')
    v = sub.add_parser('verify', help='read every run back; write the index and the report')
    v.add_argument('--plan', required=True)
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    if args.cmd == 'plan':
        cfg = dataclasses.replace(ReplayConfig(), simtime=float(args.simtime),
                                  c_max=float(args.c_max), density=float(args.density))
        try:
            split = lambda t: [x.strip() for x in t.split(',')] if t else None  # noqa: E731
            plan = build_plan(args.sets, args.lib_dir, args.out, args.tag, args.seed_base,
                              n_seeds=args.n_seeds, cfg=cfg,
                              theta_check=not args.no_theta_check,
                              named_check=not args.no_named_check, limit=args.limit,
                              windows_csv=args.windows, class_names=split(args.class_names),
                              levels=split(args.levels))
        except ValueError as exc:
            print('[replay] plan REFUSED: %s' % exc, file=sys.stderr)
            return 1
        for line in plan_summary(plan):
            print(line)
        if args.dry:
            print('[replay] --dry: nothing written')
            return 0
        try:
            path = write_plan(plan, args.out)
        except ValueError as exc:
            print('[replay] plan REFUSED: %s' % exc, file=sys.stderr)
            return 1
        print('[replay] plan written: %s' % path)
        return 0
    try:
        plan = read_plan(args.plan)
    except (OSError, ValueError) as exc:
        print('[replay] cannot read the plan: %s' % exc, file=sys.stderr)
        return 1
    if args.cmd == 'run':
        if args.all:
            res = run_all(plan, args.jobs, args.python, args.scratch_root)
        elif args.range is not None:
            try:
                todo = parse_range(args.range, len(plan['vectors']))
            except ValueError as exc:
                print('[replay] %s' % exc, file=sys.stderr)
                return 1
            res = run_all(plan, args.jobs, args.python, args.scratch_root, indices=todo)
        else:
            if not 0 <= args.index < len(plan['vectors']):
                print('[replay] --index %d out of range (0..%d)'
                      % (args.index, len(plan['vectors']) - 1), file=sys.stderr)
                return 1
            res = {args.index: run_vector(plan, args.index, args.python, args.scratch_root)}
        bad = {k: rc for k, rc in res.items() if rc != 0}
        print('[replay] run: %d vector(s), %d with a non-zero sweep exit %s'
              % (len(res), len(bad), sorted(bad.items()) if bad else ''))
        return 1 if bad else 0
    index = verify(plan)
    write_outputs(plan, index)
    runs = index.drop_duplicates(['vector_idx', 'iter_idx'])
    counts = {st: int((runs['status'] == st).sum()) for st in STATUSES}
    lines = report_lines(plan, index)
    for line in lines[-12:]:
        print(line)
    n_ok = counts['ok']
    print('[replay] verify: %d of %d planned runs ok (%s); %s, %s'
          % (n_ok, len(runs), ', '.join('%s %d' % kv for kv in counts.items()),
             os.path.join(plan['out_dir'], INDEX_NAME), REPORT_NAME))
    return 0 if n_ok == len(runs) and len(runs) > 0 else 1


if __name__ == '__main__':
    raise SystemExit(main())
