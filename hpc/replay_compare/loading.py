"""Loaders of the replay comparison (SPEC Block 16): the replay index, the
simulated runs and the recorded windows. Reading and validation only.

Times leave this module as float64 seconds from the window start, channels
as int64 (SpikeWindow, containers.py). Pure ASCII, LF line endings.
"""
from __future__ import annotations

import json
import math
import os
import warnings
from typing import List, Mapping, Optional

import numpy as np
import pandas as pd

from containers import RecordedWindow, SimRun, SpikeWindow

# Columns of <campaign>/replay_index.csv (written by replay_sets.py verify,
# SPEC Block 15) that this module requires.
INDEX_COLUMNS = ('set_id', 'well', 'condition', 'kind', 'reliability',
                 'source_subregion', 'source_window_idx', 'vector_idx',
                 'sweep_dir', 'topo_idx', 'iter_idx', 'status', 'seed_run',
                 'conn_prob', 'mean_FR_Hz', 'frac_active', 'npz_relpath')
# Columns of <recordings>/recorded_windows_index.csv (SPEC Block 16).
RECORDED_COLUMNS = ('well', 'condition', 'subregion', 'window_idx', 'file')

INDEX_NAME = 'replay_index.csv'
RECORDED_INDEX_NAME = 'recorded_windows_index.csv'
TOPOLOGY_META_NAME = 'topology_meta.json'

# Typing of replay_index.csv (the docstring of read_replay_index).
_INDEX_STR = ('status', 'set_id', 'condition', 'kind', 'reliability',
              'sweep_dir', 'npz_relpath')
_INDEX_INT = ('well', 'source_subregion', 'source_window_idx', 'vector_idx',
              'topo_idx', 'iter_idx')            # int64, always filled
_INDEX_FLOAT = ('conn_prob', 'mean_FR_Hz', 'frac_active')
_RECORDED_INT = ('well', 'subregion', 'window_idx')
_RECORDED_STR = ('condition', 'file')


# --------------------------------------------------------------- helpers ---

def _require_columns(df: pd.DataFrame, required, path: str) -> None:
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError('%s: missing column(s) %s' % (path, ', '.join(missing)))


def _int_column(s: pd.Series, name: str, path: str) -> pd.Series:
    """int64 column; an empty, non-numeric or non-integral cell is a ValueError."""
    v = pd.to_numeric(s, errors='coerce')
    bad = v.isna() | (v != np.round(v))
    if bool(bad.any()):
        rows = [int(i) for i in np.flatnonzero(bad.to_numpy())[:5]]
        raise ValueError('%s: column %s has empty or non-integer cells (rows %s)'
                         % (path, name, rows))
    return v.astype(np.int64)


def _nullable_int_column(s: pd.Series, name: str, path: str) -> pd.Series:
    """pandas nullable Int64: pd.NA for an empty cell; a non-integer cell is a
    ValueError. Parsed from the text with int(), exact over the int64 range."""
    vals = []
    bad = []
    for i, v in enumerate(s.tolist()):
        if v is None or (isinstance(v, float) and math.isnan(v)) or str(v).strip() == '':
            vals.append(pd.NA)
            continue
        txt = str(v).strip()
        try:
            vals.append(int(txt))
        except ValueError:
            try:
                f = float(txt)
            except ValueError:
                f = float('nan')
            if math.isfinite(f) and f == round(f) and abs(f) < 2.0 ** 53:
                vals.append(int(f))
            else:
                bad.append(i)
    if bad:
        raise ValueError('%s: column %s has non-integer cells (rows %s)'
                         % (path, name, bad[:5]))
    return pd.array(vals, dtype='Int64')


def _as_int(v, name: str) -> int:
    """A row value as int; NaN, None or a non-integral float is a ValueError."""
    if isinstance(v, (bool, np.bool_)):
        raise ValueError('%s: expected an integer, got %r' % (name, v))
    if isinstance(v, (int, np.integer)):
        return int(v)
    try:
        f = float(v)
    except (TypeError, ValueError):
        raise ValueError('%s: expected an integer, got %r' % (name, v)) from None
    if not math.isfinite(f) or f != round(f):
        raise ValueError('%s: expected an integer, got %r' % (name, v))
    return int(round(f))


def _as_float(v, name: str) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        raise ValueError('%s: expected a number, got %r' % (name, v)) from None


def _as_str(v) -> str:
    """A row value as str; None and NaN (an empty CSV cell) give ''."""
    if v is None:
        return ''
    if isinstance(v, float) and math.isnan(v):
        return ''
    return str(v)


def _spikes(t_raw, ch_raw, n_channels: int, duration_s: float, what: str,
            drop_late: bool) -> SpikeWindow:
    """Validate (t, ch) and build a SpikeWindow (t float64, ch int64).

    drop_late True (simulated runs): t >= duration_s is dropped and counted in
    a warning. False (recorded windows): it is a ValueError. Negative or
    non-finite t, a non-integer ch dtype, ch outside [0, n_channels) and
    unequal lengths are always a ValueError.
    """
    t = np.asarray(t_raw)
    ch = np.asarray(ch_raw)
    if t.ndim != 1 or ch.ndim != 1 or t.shape != ch.shape:
        raise ValueError('%s: times and channels must be 1-D of equal length, got %r and %r'
                         % (what, t.shape, ch.shape))
    if t.size and not np.issubdtype(t.dtype, np.floating):
        raise ValueError('%s: spike times must be floating point, got %s' % (what, t.dtype))
    if ch.size and not np.issubdtype(ch.dtype, np.integer):
        raise ValueError('%s: channels must be integers, got %s' % (what, ch.dtype))
    t = t.astype(np.float64)                      # float32 -> float64 is exact
    ch = ch.astype(np.int64)
    if not np.all(np.isfinite(t)):
        raise ValueError('%s: %d non-finite spike times'
                         % (what, int(np.count_nonzero(~np.isfinite(t)))))
    if np.any(t < 0.0):
        raise ValueError('%s: %d spike times < 0' % (what, int(np.count_nonzero(t < 0.0))))
    late = t >= duration_s
    n_late = int(np.count_nonzero(late))
    if n_late:
        if not drop_late:
            raise ValueError('%s: %d spike times >= duration_s = %r s (max %r)'
                             % (what, n_late, duration_s, float(t.max())))
        warnings.warn('%s: %d spike(s) at t >= duration_s = %r s dropped'
                      % (what, n_late, duration_s), stacklevel=3)
        t = t[~late]
        ch = ch[~late]
    if ch.size and (int(ch.min()) < 0 or int(ch.max()) >= n_channels):
        raise ValueError('%s: channel outside [0, %d): min %d, max %d'
                         % (what, n_channels, int(ch.min()), int(ch.max())))
    return SpikeWindow(t=t, ch=ch, n_channels=int(n_channels),
                       duration_s=float(duration_s), label=what)


def _scalar(d, key: str, path: str):
    if key not in d.files:
        raise ValueError('%s: key %r missing' % (path, key))
    a = np.asarray(d[key])
    if a.size != 1:
        raise ValueError('%s: %r must be a scalar, got shape %r' % (path, key, a.shape))
    return a.reshape(()).item()


def _array(d, key: str, path: str) -> np.ndarray:
    if key not in d.files:
        raise ValueError('%s: key %r missing' % (path, key))
    return np.asarray(d[key])


# ------------------------------------------------------------ simulation ---

def read_replay_index(campaign_dir: str) -> pd.DataFrame:
    """Read <campaign_dir>/replay_index.csv. Every column of INDEX_COLUMNS
    must be present (ValueError naming the missing ones). All rows are
    returned, whatever their status [amendment 1, 2026-12-04]:
    'well', 'source_subregion', 'source_window_idx', 'vector_idx',
    'topo_idx' and 'iter_idx' as int64 (always filled, ValueError
    otherwise); 'seed_run' as the pandas nullable Int64 (pd.NA where the
    cell is empty); 'conn_prob', 'mean_FR_Hz' and 'frac_active' as float64
    (NaN where empty); 'status', 'set_id', 'condition', 'kind',
    'reliability', 'sweep_dir' and 'npz_relpath' as str ('' for an empty
    cell). A row with status 'ok' must have 'seed_run', 'mean_FR_Hz',
    'frac_active' and 'npz_relpath' filled (ValueError naming the rows
    otherwise); rows of any other status may have them empty and are
    returned as they are."""
    path = os.path.join(campaign_dir, INDEX_NAME)
    dtypes = {c: str for c in _INDEX_STR}
    dtypes['seed_run'] = str            # parsed exactly below (int64 range)
    df = pd.read_csv(path, dtype=dtypes)
    _require_columns(df, INDEX_COLUMNS, path)
    for c in _INDEX_STR:
        df[c] = df[c].fillna('').astype(str)
    for c in _INDEX_INT:
        df[c] = _int_column(df[c], c, path)
    df['seed_run'] = _nullable_int_column(df['seed_run'], 'seed_run', path)
    for c in _INDEX_FLOAT:
        df[c] = pd.to_numeric(df[c], errors='raise').astype(np.float64)
    ok = (df['status'] == 'ok').to_numpy()
    empty = (df['seed_run'].isna().to_numpy() | df['mean_FR_Hz'].isna().to_numpy()
             | df['frac_active'].isna().to_numpy() | (df['npz_relpath'] == '').to_numpy())
    bad = np.flatnonzero(ok & empty)
    if bad.size:
        raise ValueError('%s: rows with status ok and an empty seed_run, mean_FR_Hz, '
                         'frac_active or npz_relpath: %s'
                         % (path, [int(i) for i in bad[:20]]))
    return df


def mea_path(mea_dir: str, sweep_dir: str, topo_idx: int, iter_idx: int) -> str:
    """<mea_dir>/<sweep_dir>/topo_%05d/mea_iter_%05d.npz."""
    return os.path.join(mea_dir, str(sweep_dir), 'topo_%05d' % int(topo_idx),
                        'mea_iter_%05d.npz' % int(iter_idx))


def load_sim_run(row: Mapping, campaign_dir: str, mea_dir: Optional[str]) -> SimRun:
    """Load one run whose index row has status 'ok' (else ValueError).

    neurons: from <campaign_dir>/<npz_relpath> (spk_N_t float32 s, spk_N_i
    int32); n_channels = 'Nn' and duration_s = 'simtime_s' of the
    topology_meta.json beside it. electrodes: from mea_path(...) (det_t
    float32 s, det_ch int32; n_channels = rows of electrode_centers;
    duration_s as above, NOT the file's 'simtime'); None when mea_dir is
    None or the file does not exist. The MEA file's seed_run must equal
    the row's (ValueError otherwise). Times are converted to float64;
    spikes with t >= duration_s are dropped and counted in a warning.
    """
    status = _as_str(row['status'])
    set_id = _as_str(row['set_id'])
    if status != 'ok':
        raise ValueError('set %s, iter %r: status %r, not ok'
                         % (set_id, row.get('iter_idx'), status))
    relpath = _as_str(row['npz_relpath'])
    if not relpath:
        raise ValueError('set %s: empty npz_relpath in an ok row' % set_id)
    sweep_dir = _as_str(row['sweep_dir'])
    topo_idx = _as_int(row['topo_idx'], 'topo_idx')
    iter_idx = _as_int(row['iter_idx'], 'iter_idx')
    seed_run = _as_int(row['seed_run'], 'seed_run')

    npz = os.path.join(campaign_dir, relpath)
    meta_path = os.path.join(os.path.dirname(npz), TOPOLOGY_META_NAME)
    with open(meta_path, 'r') as fh:
        meta = json.load(fh)
    if 'Nn' not in meta or 'simtime_s' not in meta:
        raise ValueError('%s: needs keys Nn and simtime_s' % meta_path)
    n_neurons = _as_int(meta['Nn'], 'Nn of %s' % meta_path)
    duration_s = _as_float(meta['simtime_s'], 'simtime_s of %s' % meta_path)
    if n_neurons < 1 or not math.isfinite(duration_s) or duration_s <= 0.0:
        raise ValueError('%s: Nn = %r, simtime_s = %r' % (meta_path, n_neurons, duration_s))

    tag = '%s %s/iter_%05d' % (set_id, sweep_dir, iter_idx)
    with np.load(npz, allow_pickle=False) as d:
        neurons = _spikes(_array(d, 'spk_N_t', npz), _array(d, 'spk_N_i', npz),
                          n_neurons, duration_s, '%s neurons' % tag, drop_late=True)

    electrodes: Optional[SpikeWindow] = None
    if mea_dir is not None:
        mpath = mea_path(mea_dir, sweep_dir, topo_idx, iter_idx)
        if os.path.isfile(mpath):
            with np.load(mpath, allow_pickle=False) as d:
                mea_seed = _scalar(d, 'seed_run', mpath)
                if _as_int(mea_seed, 'seed_run of %s' % mpath) != seed_run:
                    raise ValueError('%s: seed_run %r differs from the index row\'s %r'
                                     % (mpath, mea_seed, seed_run))
                centers = _array(d, 'electrode_centers', mpath)
                if centers.ndim != 2 or centers.shape[0] < 1:
                    raise ValueError('%s: electrode_centers must be (n_e, 2), got %r'
                                     % (mpath, centers.shape))
                electrodes = _spikes(_array(d, 'det_t', mpath), _array(d, 'det_ch', mpath),
                                     int(centers.shape[0]), duration_s,
                                     '%s virtual MEA' % tag, drop_late=True)

    return SimRun(set_id=set_id,
                  well=_as_int(row['well'], 'well'),
                  condition=_as_str(row['condition']),
                  kind=_as_str(row['kind']),
                  reliability=_as_str(row['reliability']),
                  source_subregion=_as_int(row['source_subregion'], 'source_subregion'),
                  source_window_idx=_as_int(row['source_window_idx'], 'source_window_idx'),
                  vector_idx=_as_int(row['vector_idx'], 'vector_idx'),
                  sweep_dir=sweep_dir, topo_idx=topo_idx, iter_idx=iter_idx,
                  seed_run=seed_run,
                  conn_prob=_as_float(row['conn_prob'], 'conn_prob'),
                  mean_FR_Hz=_as_float(row['mean_FR_Hz'], 'mean_FR_Hz'),
                  frac_active=_as_float(row['frac_active'], 'frac_active'),
                  neurons=neurons, electrodes=electrodes)


def load_sim_runs(index: pd.DataFrame, campaign_dir: str,
                  mea_dir: Optional[str]) -> List[SimRun]:
    """load_sim_run for every row with status 'ok', in index order."""
    _require_columns(index, INDEX_COLUMNS, 'index')
    ok = index[index['status'] == 'ok']
    return [load_sim_run(r._asdict(), campaign_dir, mea_dir)
            for r in ok.itertuples(index=False)]


# ------------------------------------------------------------- recording ---

def read_recorded_index(rec_dir: str) -> pd.DataFrame:
    """Read <rec_dir>/recorded_windows_index.csv; every column of
    RECORDED_COLUMNS must be present; (well, subregion, window_idx) must
    be unique (ValueError otherwise)."""
    path = os.path.join(rec_dir, RECORDED_INDEX_NAME)
    df = pd.read_csv(path, dtype={c: str for c in _RECORDED_STR})
    _require_columns(df, RECORDED_COLUMNS, path)
    for c in _RECORDED_STR:
        df[c] = df[c].fillna('').astype(str)
    for c in _RECORDED_INT:
        df[c] = _int_column(df[c], c, path)
    dup = df.duplicated(subset=['well', 'subregion', 'window_idx'], keep=False)
    if bool(dup.any()):
        keys = df.loc[dup, ['well', 'subregion', 'window_idx']].drop_duplicates()
        raise ValueError('%s: (well, subregion, window_idx) not unique: %s'
                         % (path, [tuple(int(x) for x in k) for k in keys.to_numpy()]))
    return df


def load_recorded_window(row: Mapping, rec_dir: str) -> RecordedWindow:
    """Load <rec_dir>/<file>: npz with det_t (M,) s from the window start,
    det_ch (M,) integer slot in [0, n_electrodes), and the scalars
    duration_s and n_electrodes. det_t outside [0, duration_s), det_ch
    outside [0, n_electrodes) or unequal lengths raise ValueError."""
    fname = _as_str(row['file'])
    if not fname:
        raise ValueError('recorded window row with an empty file: %r' % (dict(row),))
    path = os.path.join(rec_dir, fname)
    well = _as_int(row['well'], 'well')
    subregion = _as_int(row['subregion'], 'subregion')
    window_idx = _as_int(row['window_idx'], 'window_idx')
    with np.load(path, allow_pickle=False) as d:
        duration_s = _as_float(_scalar(d, 'duration_s', path), 'duration_s of %s' % path)
        n_e = _as_int(_scalar(d, 'n_electrodes', path), 'n_electrodes of %s' % path)
        if not math.isfinite(duration_s) or duration_s <= 0.0 or n_e < 1:
            raise ValueError('%s: duration_s = %r, n_electrodes = %r' % (path, duration_s, n_e))
        what = 'well %d sub %d win %d' % (well, subregion, window_idx)
        spikes = _spikes(_array(d, 'det_t', path), _array(d, 'det_ch', path), n_e,
                         duration_s, what, drop_late=False)
    return RecordedWindow(well=well, condition=_as_str(row['condition']),
                          subregion=subregion, window_idx=window_idx, spikes=spikes)
