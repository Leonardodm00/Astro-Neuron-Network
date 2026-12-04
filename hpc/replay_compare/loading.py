"""Loaders of the replay comparison (SPEC Block 16): the replay index, the
simulated runs and the recorded windows. Reading and validation only."""
from __future__ import annotations

from typing import List, Mapping, Optional

import pandas as pd

from containers import RecordedWindow, SimRun

# Columns of <campaign>/replay_index.csv (written by replay_sets.py verify,
# SPEC Block 15) that this module requires.
INDEX_COLUMNS = ('set_id', 'well', 'condition', 'kind', 'reliability',
                 'source_subregion', 'source_window_idx', 'vector_idx',
                 'sweep_dir', 'topo_idx', 'iter_idx', 'status', 'seed_run',
                 'conn_prob', 'mean_FR_Hz', 'frac_active', 'npz_relpath')
# Columns of <recordings>/recorded_windows_index.csv (SPEC Block 16).
RECORDED_COLUMNS = ('well', 'condition', 'subregion', 'window_idx', 'file')


def read_replay_index(campaign_dir: str) -> pd.DataFrame:
    """Read <campaign_dir>/replay_index.csv. Every column of INDEX_COLUMNS
    must be present (ValueError naming the missing ones). All rows are
    returned, whatever their status; integer columns as int64, 'status',
    'set_id', 'condition', 'kind', 'reliability', 'sweep_dir' and
    'npz_relpath' as str ('' for an empty cell)."""
    raise NotImplementedError


def mea_path(mea_dir: str, sweep_dir: str, topo_idx: int, iter_idx: int) -> str:
    """<mea_dir>/<sweep_dir>/topo_%05d/mea_iter_%05d.npz."""
    raise NotImplementedError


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
    raise NotImplementedError


def load_sim_runs(index: pd.DataFrame, campaign_dir: str,
                  mea_dir: Optional[str]) -> List[SimRun]:
    """load_sim_run for every row with status 'ok', in index order."""
    raise NotImplementedError


def read_recorded_index(rec_dir: str) -> pd.DataFrame:
    """Read <rec_dir>/recorded_windows_index.csv; every column of
    RECORDED_COLUMNS must be present; (well, subregion, window_idx) must
    be unique (ValueError otherwise)."""
    raise NotImplementedError


def load_recorded_window(row: Mapping, rec_dir: str) -> RecordedWindow:
    """Load <rec_dir>/<file>: npz with det_t (M,) s from the window start,
    det_ch (M,) integer slot in [0, n_electrodes), and the scalars
    duration_s and n_electrodes. det_t outside [0, duration_s), det_ch
    outside [0, n_electrodes) or unequal lengths raise ValueError."""
    raise NotImplementedError
