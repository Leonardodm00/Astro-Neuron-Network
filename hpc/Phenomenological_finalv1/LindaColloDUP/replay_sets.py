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

Usage (inside the LindaColloDUP folder, after APPLY_LCDUP.txt steps 0-5a, in
the brian_final environment; normally through launch_replay.sh):
    python replay_sets.py plan   --sets CSV --lib_dir . --out DIR --tag TAG --seed_base N
    python replay_sets.py run    --plan DIR/replay_plan.json --all --jobs J
    python replay_sets.py verify --plan DIR/replay_plan.json
Exit status: 0 = done; 1 = refused or a planned run is not 'ok'.

Pure ASCII, LF line endings (hpc-python-compat).
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

PLAN_SCHEMA = 1
PLAN_NAME = 'replay_plan.json'
INDEX_NAME = 'replay_index.csv'
REPORT_NAME = 'replay_report.txt'
SWEEP_DIR_FMT = 'sweep_replay_task%04d'
N_DIMS_FILE = 37                 # columns params37_0 .. params37_36 of the sets file
N_DIMS_LIB = 38                  # the registry this driver accepts (D-006)
APPENDED_AXIS = 'g_sic'          # registry index 37, appended at the library's nominal value

# Columns the sets file must have (the handoff of 2026-12-04, section 1.1).
SETS_REQUIRED = ('set_id', 'well', 'condition', 'batch', 'reliability',
                 'source_subregion', 'source_window_idx')
CONN_PROB_COLUMN = 'conn_prob_1'
PARAMS_PREFIX = 'params37_'
THETA_PREFIX = 'theta37_'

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


def load_library(lib_dir: str, sweep_group: str = 'all') -> Library:
    """Import HPC_main_sweep from lib_dir (prepended to sys.path) and read the
    registry. Refuses (ValueError) unless N_DIMS == N_DIMS_LIB, the last axis
    is APPENDED_AXIS and the module defines _apply_freeze."""
    raise NotImplementedError


def load_sets(csv_path: str) -> pd.DataFrame:
    """Read the sets file. Requires SETS_REQUIRED, CONN_PROB_COLUMN and
    params37_0 .. params37_36; set_id must be unique and match
    ^w(\\d+)_(J|S)$ with the digits equal to the row's `well`; adds the
    column `kind`. Non-finite parameters or conn_prob outside (0, 1] refuse
    (ValueError naming the set_id). Returns one row per set_id, file order."""
    raise NotImplementedError


def vector_38(row: pd.Series, lib: Library) -> np.ndarray:
    """(38,) float64: params37_0..36 of the row in registry order, then the
    library's nominal value of APPENDED_AXIS."""
    raise NotImplementedError


def check_sets_against_library(sets: pd.DataFrame, lib: Library,
                               theta_check: bool = True,
                               named_check: bool = True) -> List[str]:
    """Return the list of problems (empty = consistent); never raises for a
    data problem.

    (a) Every axis outside lib.group_idx (DeltaT, VT, gL) must equal the
        library's nominal value in every row (they cannot be frozen by value).
    (b) theta_check, when the columns theta37_* exist: for each axis j < 37,
        theta37_j must equal ln(params37_j) on the library's log axes and
        params37_j on the others, to rtol 1e-9 (atol 1e-12). This ties the
        file's column order and scales to the library's registry.
    (c) named_check: for each registry name n, a column named n or starting
        with n + '_' (and not with 'u_', 'theta37_', 'params37_') must equal
        params37 at the index of n to rtol 1e-6; a name with no such column
        is skipped.
    """
    raise NotImplementedError


def distinct_vectors(sets: pd.DataFrame, lib: Library) -> List[Dict]:
    """Group the sets by (vector_38, conn_prob), exact equality, in order of
    first appearance. Each item: {'vector_idx': k, 'set_ids': [...],
    'params': [38 floats], 'conn_prob': float}."""
    raise NotImplementedError


def freeze_spec(params: Sequence[float], lib: Library) -> str:
    """'NAME=VALUE,...' over lib.group_idx in increasing index, VALUE written
    with repr(float(v)) so that float(VALUE) == v exactly."""
    raise NotImplementedError


def sweep_argv(cfg: ReplayConfig, lib_dir: str, out_dir: str, scratch_root: str,
               conn_prob: float, freeze: str, seed_master: int,
               n_seeds: int) -> List[str]:
    """The argument list of HPC_main_sweep.py for one vector (without the
    interpreter and the script path): every option submit_LCDUP.sh passes,
    with --n_workers n_seeds, --n_topologies cfg.n_topologies,
    --conn_prob_lo = --conn_prob_hi = repr(conn_prob), --sweep_group
    cfg.sweep_group, --freeze freeze, --seed_master seed_master, and
    --conn_periodic only when cfg.conn_periodic."""
    raise NotImplementedError


def build_plan(sets_csv: str, lib_dir: str, out_dir: str, tag: str, seed_base: int,
               n_seeds: int = 2, cfg: Optional[ReplayConfig] = None,
               theta_check: bool = True, named_check: bool = True,
               limit: Optional[int] = None) -> Dict:
    """Assemble the plan (schema PLAN_SCHEMA) without writing anything.
    Vector k gets seed_master = seed_base + k and sweep_dir = SWEEP_DIR_FMT % k.
    A non-empty check_sets_against_library() result raises ValueError with
    every problem listed. limit keeps the first `limit` vectors."""
    raise NotImplementedError


def write_plan(plan: Dict, out_dir: str) -> str:
    """Write <out_dir>/replay_plan.json atomically; refuses to overwrite a
    plan that differs. Returns the path."""
    raise NotImplementedError


def read_plan(path: str) -> Dict:
    """Read and validate a plan (schema, required keys)."""
    raise NotImplementedError


def vector_state(plan: Dict, k: int) -> str:
    """'done' when the vector's topo_00000 holds n_seeds sidecars
    iter_*.json; 'absent' when its sweep dir does not exist; 'partial'
    otherwise."""
    raise NotImplementedError


def run_vector(plan: Dict, k: int, python: str, scratch_root: Optional[str] = None) -> int:
    """Run vector k: skip when 'done' (return 0); rename a 'partial' sweep dir
    to <dir>.partial-<UTC stamp> first; then run
    [python, <lib_dir>/HPC_main_sweep.py] + sweep_argv(...) with stdout and
    stderr in <sweep dir>/replay_sweep.log, then the same script with
    --rebuild_manifest_only. Returns the sweep's exit status."""
    raise NotImplementedError


def run_all(plan: Dict, jobs: int, python: str, scratch_root: Optional[str] = None) -> Dict[int, int]:
    """run_vector for every vector, `jobs` at a time (each uses n_seeds
    processes). Returns {vector_idx: exit status}."""
    raise NotImplementedError


def activity_class(frac_active: float, mean_fr_hz: float, cfg: ReplayConfig) -> str:
    """D-004, in this order: 'silent' (frac_active < 0.1), 'saturated'
    (mean rate >= 300 Hz), 'high' (> 20 Hz), 'active'."""
    raise NotImplementedError


def verify(plan: Dict) -> pd.DataFrame:
    """Read every run back and return the index (INDEX_COLUMNS), one row per
    (set_id, run seed slot s = iter_idx).

    status: 'ok' when iter_<s>.json exists, its 'params' equal the planned
    vector exactly (numpy.array_equal on float64) and its 'conn_prob' equals
    the planned one exactly; 'mismatch' when it exists and either differs;
    'failed' when the slot has a record in _failures.jsonl; 'missing'
    otherwise. Also checks that the run seeds of a vector's 'ok' runs are
    distinct (else 'mismatch')."""
    raise NotImplementedError


def write_outputs(plan: Dict, index: pd.DataFrame) -> None:
    """Write replay_index.csv and replay_report.txt (per vector: set_ids,
    status of each run, mean_FR_Hz, frac_active, activity class; then the
    counts per status and per class) in the plan's out_dir."""
    raise NotImplementedError


def build_parser() -> argparse.ArgumentParser:
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> int:
    raise NotImplementedError


if __name__ == '__main__':
    raise SystemExit(main())
