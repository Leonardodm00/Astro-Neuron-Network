"""Smoke test for replay_sets -- Block 15 in specs/SPEC.md.

The replay of prescribed parameter vectors: plan (sets file + library ->
replay_plan.json), run (one sweep per vector, a point prior: every axis of
the group 'all' frozen by value, conn_prob_lo = conn_prob_hi), verify (every
run read back: ok / mismatch / failed / missing), and the two job scripts.
No numerical algorithm: the oracles are exactness (float repr round trips,
the sidecars' params bit for bit), the reference files of Block 4, the
invariants of the plan, the refusals and the job scripts under stubs.

Everything is built inside temporary folders: a scratch copy of the root
pipeline (the 7 files of hpc/Phenomenological_finalv1/) with this package's
freeze and box patches applied, a synthetic sets file built as the handoff of
2026-12-04 describes it (60 rows = 30 wells x kind J, S; J = S in 4 wells),
a stub sweep script (writes the sidecars it is asked for) and stub qsub,
module and conda. Nothing is written outside a temporary folder.

Checks
    test_known_answer   round trip: float(repr(v)) == v for 1,000 random
                        float64; freeze_spec parsed back == the vector
    test_reference      ReplayConfig == the constants of submit_LCDUP.sh and
                        the defaults of launch_LCDUP.sh; every sweep_argv
                        option declared by the patched sweep's build_parser()
                        and parsed to the same value; option set == ARGS
    test_reference_thresholds  [amendment 3] the D-004 thresholds of ReplayConfig
                        == campaign_inspect.InspectConfig's (skipped when that
                        file is not in the parent folder)
    test_convergence    skipped: not a discretisation
    test_invariants     synthetic sets: 56 distinct vectors, every set_id in
                        one vector, seed_master = seed_base + k, the plan's
                        JSON round trip exact; write_plan's refusal
    test_contract       verify on a fabricated tree: ok / mismatch (last bit)
                        / failed / missing, a shared seed_run, the column
                        order, the CSV round trip, the activity classes at
                        their thresholds, the exit status and last line
    test_determinism    no randomness in the code under test: two plans
                        from the same inputs are equal (created_utc aside)
    test_edge_cases     refusals: 37-D or unpatched library; DeltaT off the
                        nominal; theta columns swapped; a named column off;
                        duplicate set_id; set_id vs well; conn_prob 0, > 1;
                        NaN; a missing column (the message lists the columns)
    test_tolerances     [amendment 2] 6-digit theta and named columns accepted;
                        a named column x 1000 and a log-axis theta holding the
                        natural value refused; DeltaT off by 1e-12 accepted
                        (the plan stores the nominal), by 1e-6 refused; the
                        summary's three deviation lines
    test_run_stub       run with a stub sweep: skip when done, rename a
                        partial sweep folder and run it again
    test_job_scripts    bash -n; ASCII and zero CR bytes; the launcher's
                        DRYRUN with a stub qsub (one qsub line, nothing
                        submitted, no plan) and its real path (plan, one
                        qsub, refusal of an existing tag, of a wrong
                        REFRACTORY_CLAMP); the job with SKIP_CONDA=1 and a
                        stub sweep ends with "[replay] verify:"; the job's
                        activation block under a conda stand-in that
                        overwrites the job's variable names
    test_sim            --sim only (Brian2, a C++ compiler): the real
                        patched sweep, C_MAX 120 um, SIMTIME 2 s, 2 vectors x
                        2 seeds: verify exits 0, every row ok, params exact,
                        two different seed_run per vector

Run (in hpc/Phenomenological_finalv1/LindaColloDUP/ of a clone; it builds
its own patched scratch copy of the root pipeline)
    python3 smoke_test_replay.py          # about 30 s
    python3 smoke_test_replay.py --sim    # adds the compiled run, 1-2 min
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.

Keep this file pure ASCII so it survives transfer to the cluster.
"""
from __future__ import annotations

import atexit
import importlib.metadata
import io
import json
import math
import os
import platform
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
import traceback
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose, assert_array_equal  # noqa: F401

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent                          # hpc/Phenomenological_finalv1
sys.path.insert(0, str(HERE))
import replay_sets as R                     # noqa: E402

SEED = 12345
REPORT_PACKAGES = ("numpy", "pandas", "brian2")
ARTIFACT_DIR = Path(__file__).resolve().parent / "artifacts"
_SAVED_ARTIFACTS = []
RUN_SIM = "--sim" in sys.argv

PIPELINE_FILES = ("HPC_main_sweep.py", "HPC_single_run.py", "ASD_fun_BD_cpp.py",
                  "aggregate_sweep.py", "burst_metrics.py", "burst_plots.py",
                  "synapse_pdist.csv")
PACKAGE_FILES = ("apply_freeze_patch.py", "apply_box_patch.py", "seed_alloc.py",
                 "replay_sets.py", "launch_replay.sh", "submit_replay.sh")
# The 13 free axes of campaign n01 (Block 4); the synthetic vectors vary
# these and hold every other axis at its nominal value, as the handoff's do.
FREE13 = ("Sigma", "gbarA", "delta_gA", "tauA", "U_0_ar", "U_max", "U_0_sr",
          "Omega_f_sr", "Omega_f_ar", "Omega_d", "g_ampa", "g_nmda", "x0")
UNIT_TOKEN = {"mV": "mV", "nS": "nS", "ms": "ms", "(dimensionless)": "1",
              "1/ms": "per_ms", "1/s": "per_s"}

_TMP = Path(tempfile.mkdtemp(prefix="replay_smoke_"))
atexit.register(shutil.rmtree, _TMP, True)
_CACHE = {}


# --------------------------------------------------------------- helpers ---

def make_rng(seed: int = SEED) -> np.random.Generator:
    return np.random.default_rng(seed)


def check_close(name, actual, expected, rtol=1e-12, atol=0.0):
    actual = np.asarray(actual)
    expected = np.asarray(expected)
    try:
        assert_allclose(actual, expected, rtol=rtol, atol=atol, err_msg=name)
    except AssertionError:
        ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
        safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", name)
        path = ARTIFACT_DIR / f"{safe_name}.npz"
        np.savez(path, actual=actual, expected=expected)
        _SAVED_ARTIFACTS.append(path)
        raise


def observed_order(h, err):
    h = np.asarray(h, dtype=float)
    err = np.asarray(err, dtype=float)
    if np.any(err <= 0.0):
        raise ValueError("observed_order needs strictly positive errors")
    slope, _intercept = np.polyfit(np.log(h), np.log(err), 1)
    return float(slope)


def build_folder(dest: Path, freeze: bool = True) -> Path:
    """A LindaColloDUP-like folder: the root pipeline's 7 files, this
    package's files, the freeze and box patches applied (freeze=False:
    neither)."""
    dest.mkdir(parents=True)
    for f in PIPELINE_FILES:
        shutil.copy(ROOT / f, dest / f)
    for f in PACKAGE_FILES:
        shutil.copy(HERE / f, dest / f)
    if freeze:
        for patch in ("apply_freeze_patch.py", "apply_box_patch.py"):
            r = subprocess.run([sys.executable, patch], cwd=str(dest),
                               capture_output=True, text=True)
            assert r.returncode == 0, "%s failed: %s" % (patch, r.stdout + r.stderr)
    return dest


def lib_folder() -> Path:
    if "lib" not in _CACHE:
        _CACHE["lib"] = build_folder(_TMP / "lcdup")
    return _CACHE["lib"]


def library():
    if "L" not in _CACHE:
        _CACHE["L"] = R.load_library(str(lib_folder()))
        _CACHE["bounds"] = np.array(sys.modules["HPC_main_sweep"].PARAM_BOUNDS, dtype=float)
        _CACHE["units"] = list(sys.modules["HPC_main_sweep"].PARAM_UNITS)
        _CACHE["S"] = sys.modules["HPC_main_sweep"]        # the real patched module
    return _CACHE["L"]


def make_sets(lib, n_wells=30, n_same=4, seed=SEED) -> pd.DataFrame:
    """The synthetic sets file (the handoff of 2026-12-04, section 1.1)."""
    rng = make_rng(seed)
    bounds = _CACHE["bounds"]
    units = _CACHE["units"]
    names = lib.param_names
    log = set(lib.log_idx)
    wells = [3 + 2 * i for i in range(n_wells)]
    same = set(wells[1:1 + n_same])
    rows = []
    for w in wells:
        cond = "control" if w % 4 == 1 else "DUP"
        base = None
        for kind in ("J", "S"):
            if kind == "S" and w in same:
                p, c, u = base
            else:
                p = lib.nominal[:R.N_DIMS_FILE].copy()
                u = {}
                for n in FREE13:
                    j = names.index(n)
                    lo, hi = bounds[j]
                    uu = float(rng.random())
                    u[n] = uu
                    p[j] = (math.exp(math.log(lo) + uu * (math.log(hi) - math.log(lo)))
                            if j in log else lo + uu * (hi - lo))
                uc = float(rng.random())
                u["conn_prob"] = uc
                c = 0.01 + uc * (0.4 - 0.01)
                base = (p, c, u)
            row = {"set_id": "w%d_%s" % (w, kind), "well": w, "condition": cond,
                   "batch": "b%d" % (1 + w % 3),
                   "reliability": ("unreliable: control wells bad (D-171)" if w % 5 == 0
                                   else "ok, two windows"),
                   "source_subregion": int(w % 4),
                   "source_window_idx": int(w % 7)}
            for n in FREE13 + ("conn_prob",):
                row["u_" + n] = u[n]
            for n in FREE13:
                j = names.index(n)
                row["%s_%s" % (n, UNIT_TOKEN.get(units[j], "x"))] = float("%.7g" % p[j])
            row[R.CONN_PROB_COLUMN] = c
            for j in range(R.N_DIMS_FILE):
                row["theta37_%d" % j] = math.log(p[j]) if j in log else p[j]
            for j in range(R.N_DIMS_FILE):
                row["params37_%d" % j] = p[j]
            rows.append(row)
    return pd.DataFrame(rows)


def write_sets(df: pd.DataFrame, path: Path) -> Path:
    df.to_csv(path, index=False)
    return path


def sets_file(name="sets.csv", **kw) -> Path:
    key = ("sets", name, tuple(sorted(kw.items())))
    if key not in _CACHE:
        lib = library()
        _CACHE[key] = write_sets(make_sets(lib, **kw), _TMP / name)
    return _CACHE[key]


def expect_refusal(fn, needle, what):
    try:
        fn()
    except ValueError as exc:
        assert needle in str(exc), "%s: refused, but the message lacks %r:\n%s" % (what, needle, exc)
        return str(exc)
    raise AssertionError("%s: not refused" % what)


# A stub of HPC_main_sweep.py: importable as a library (the registry of the
# real patched copy, written as literals) and runnable as a sweep that writes
# the sidecars it is asked for. STUB_CALLS logs every call; STUB_FAIL_SLOT=s
# writes a failure record for slot s instead of its sidecar; STUB_PARTIAL=1
# writes slot 0 only and exits 1.
STUB_SWEEP = r'''
import argparse, json, os, sys
import numpy as np
N_DIMS = @N_DIMS@
PARAM_NAMES = @NAMES@
NOMINAL_PARAMS = np.array(@NOMINAL@, dtype=np.float64)
LOG_PARAMS = set(@LOG@)
_GROUP = @GROUP@
OPTIONS = @OPTIONS@
def resolve_sweep_group(name):
    return sorted(_GROUP)
@FREEZE_DEF@
def build_parser():
    p = argparse.ArgumentParser()
    for o in OPTIONS:
        if o in ('--conn_periodic', '--rebuild_manifest_only'):
            p.add_argument(o, action='store_true')
        else:
            p.add_argument(o, default=None)
    return p
def main():
    a = build_parser().parse_args()
    with open(os.environ['STUB_CALLS'], 'a') as fh:
        fh.write(json.dumps(sys.argv[1:]) + '\n')
    os.makedirs(a.out_dir, exist_ok=True)
    if a.rebuild_manifest_only:
        json.dump({'stub': True}, open(os.path.join(a.out_dir, 'manifest.json'), 'w'))
        return 0
    p = NOMINAL_PARAMS.copy()
    for item in a.freeze.split(','):
        n, _, v = item.partition('=')
        p[PARAM_NAMES.index(n)] = float(v)
    c = float(a.conn_prob_lo)
    assert float(a.conn_prob_hi) == c
    json.dump({'_resolved_seed_master': int(a.seed_master), 'freeze': a.freeze},
              open(os.path.join(a.out_dir, 'job_args.json'), 'w'))
    topo = os.path.join(a.out_dir, 'topo_00000')
    os.makedirs(topo, exist_ok=True)
    fail = int(os.environ.get('STUB_FAIL_SLOT', '-1'))
    n = int(a.n_workers)
    if os.environ.get('STUB_PARTIAL') == '1':
        n = 1
    for s in range(n):
        if s == fail:
            with open(os.path.join(topo, '_failures.jsonl'), 'a') as fh:
                fh.write(json.dumps({'topo_idx': 0, 'iter_idx': s, 'error_type': 'Stub'}) + '\n')
            continue
        np.savez(os.path.join(topo, 'iter_%05d.npz' % s), params=p, conn_prob=c)
        json.dump({'topo_idx': 0, 'iter_idx': s, 'params': p.tolist(), 'conn_prob': c,
                   'seed_run': int(a.seed_master) * 10 + s, 'n_neuronal_spikes': 7 * (s + 1),
                   'mean_FR_Hz': 1.5 + s, 'frac_active': 0.5,
                   'npz_relpath': 'topo_00000/iter_%05d.npz' % s},
                  open(os.path.join(topo, 'iter_%05d.json' % s), 'w'))
    return 1 if os.environ.get('STUB_PARTIAL') == '1' else 0
if __name__ == '__main__':
    sys.exit(main())
'''

FREEZE_DEF = "def _apply_freeze(spec, active_idx):\n    return []\n"


def stub_lib(dest: Path, n_dims: int = 38, freeze: bool = True) -> Path:
    """A library folder whose HPC_main_sweep.py is the stub above."""
    lib = library()
    sweep_opts = sorted({o for act in _CACHE["S"].build_parser()._actions
                         for o in act.option_strings if o.startswith("--") and o != "--help"})
    names = list(lib.param_names[:n_dims])
    nominal = [float(x) for x in lib.nominal[:n_dims]]
    group = [j for j in lib.group_idx if j < n_dims]
    src = (STUB_SWEEP.replace("@N_DIMS@", str(n_dims)).replace("@NAMES@", repr(names))
           .replace("@NOMINAL@", repr(nominal)).replace("@LOG@", repr(sorted(lib.log_idx)))
           .replace("@GROUP@", repr(group)).replace("@OPTIONS@", repr(sweep_opts))
           .replace("@FREEZE_DEF@", FREEZE_DEF if freeze else ""))
    dest.mkdir(parents=True)
    (dest / "HPC_main_sweep.py").write_text(src)
    (dest / "HPC_single_run.py").write_text("# stub\n")
    (dest / "ASD_fun_BD_cpp.py").write_text("# stub\n")
    return dest


def small_sets(path: Path, n_vectors: int, shared: bool = True) -> Path:
    """The first wells of the synthetic file: w3 (J = S when shared) and
    the next ones, n_vectors distinct vectors."""
    df = make_sets(library())
    keep = ["w3_J", "w5_J", "w5_S"] if shared else []
    df = df[df["set_id"].isin(keep) | (df["well"] >= 11)]
    df = df[~df["set_id"].isin(["w5_S"])] if not shared else df
    out = []
    vec = set()
    for _, r in df.iterrows():
        key = tuple(r[["params37_%d" % j for j in range(37)]]) + (r["conn_prob_1"],)
        if key not in vec and len(vec) == n_vectors:
            continue
        vec.add(key)
        out.append(r)
    return write_sets(pd.DataFrame(out), path)


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    rng = make_rng()
    v = np.concatenate([rng.random(400),
                        rng.standard_normal(300) * np.exp(rng.uniform(-30, 30, 300)),
                        rng.uniform(1e-6, 1e3, 300)])
    assert v.shape == (1000,) and v.dtype == np.float64
    back = np.array([float(repr(float(x))) for x in v])
    assert_array_equal(back, v, err_msg="float(repr(v)) != v")
    assert np.array_equal(back.view(np.int64), v.view(np.int64)), "bit patterns differ"
    lib = library()
    for _, row in make_sets(lib).iterrows():
        p = R.vector_38(row, lib)
        spec = R.freeze_spec(p, lib)
        q = lib.nominal.copy()
        names = []
        for item in spec.split(","):
            n, _, val = item.partition("=")
            names.append(n)
            q[lib.param_names.index(n)] = float(val)
        assert names == [lib.param_names[j] for j in sorted(lib.group_idx)], names
        assert np.array_equal(q, p), "freeze_spec parsed back differs for %s" % row["set_id"]
        assert np.array_equal(q.view(np.int64), p.view(np.int64))


def _shell_assignments(text: str):
    """NAME=value and NAME="${NAME:-value}" lines of a shell script."""
    out = {}
    for m in re.finditer(r'^\s*([A-Z_][A-Z0-9_]*)=("\$\{\1:-([^}]*)\}"|"([^"$]*)"|([^\s#"$]+))',
                         text, re.M):
        val = m.group(3) if m.group(3) is not None else (
            m.group(4) if m.group(4) is not None else m.group(5))
        out.setdefault(m.group(1), val)
    return out


def test_reference():
    sub = (HERE / "submit_LCDUP.sh").read_text()
    lau = (HERE / "launch_LCDUP.sh").read_text()
    s = _shell_assignments(sub)
    la = _shell_assignments(lau)
    cfg = R.ReplayConfig()
    pairs = [("NN", "Nn", int), ("NA", "Na", int), ("DISPL_BIAS", "displ_bias", float),
             ("TOPOLOGY_MODE", "topology_mode", str), ("GJ_DIST", "gj_dist", float),
             ("GJ_MAX_DIST", "gj_max_dist", float), ("STOA_CUTOFF", "stoa_cutoff", float),
             ("STOA_SIGMA", "stoa_sigma", float), ("SEED_STOA_GATE", "seed_stoa_gate", int),
             ("SEED_DEVICE", "seed_device", int), ("SEED_NEURON", "seed_neuron", int),
             ("SEED_SYNAPSE", "seed_synapse", int), ("SEED_ASTRO", "seed_astro", int),
             ("DPI", "dpi", int)]
    for var, field, typ in pairs:
        assert var in s, "submit_LCDUP.sh: %s not found" % var
        assert typ(s[var]) == getattr(cfg, field), (var, s[var], getattr(cfg, field))
    for var, field, typ in [("C_MAX", "c_max", float), ("SIMTIME", "simtime", float),
                            ("RHO_TOTAL", "density", float), ("MODE", "mode", str),
                            ("CONN_RULE", "conn_rule", str)]:
        assert var in la, "launch_LCDUP.sh: %s not found" % var
        assert typ(la[var]) == getattr(cfg, field), (var, la[var], getattr(cfg, field))
    assert float(la["ASTRO_FRAC"]) == 0.0 and cfg.density_astro == 0.0
    assert la["CONN_PERIODIC"] == "0" and cfg.conn_periodic is False
    assert float(la["STOA_GATE_LO"]) == cfg.stoa_gate_lo == 1.0
    assert float(la["STOA_GATE_HI"]) == cfg.stoa_gate_hi == 1.0
    # every option of sweep_argv is declared by the patched sweep and parses
    lib = library()
    parser = _CACHE["S"].build_parser()
    declared = {o for act in parser._actions for o in act.option_strings}
    row = make_sets(lib).iloc[0]
    p = R.vector_38(row, lib)
    c = float(row[R.CONN_PROB_COLUMN])
    freeze = R.freeze_spec(p, lib)
    for periodic in (False, True):
        cfg2 = R.ReplayConfig(conn_periodic=periodic)
        argv = R.sweep_argv(cfg2, "/lib", "/out", "/scr", c, freeze, 1234, 2)
        opts = [a for a in argv if a.startswith("--")]
        assert len(opts) == len(set(opts)), "repeated option"
        undeclared = sorted(set(opts) - declared)
        assert not undeclared, "not declared by build_parser: %s" % undeclared
        ns = parser.parse_args(argv)
        assert float(ns.conn_prob_lo) == c and float(ns.conn_prob_hi) == c
        assert ns.freeze == freeze and int(ns.seed_master) == 1234 and int(ns.n_workers) == 2
        assert int(ns.n_topologies) == 1 and int(ns.n_params_per_worker) == 1
        assert ns.sweep_group == "all" and ns.mode == "Neuronal" and ns.conn_rule == "flat"
        assert float(ns.simtime) == 180.0 and float(ns.c_max) == 350.0 and float(ns.density) == 1300.0
        assert bool(ns.conn_periodic) is periodic
        if periodic:
            block = re.search(r"^ARGS=\((.*?)^\)", sub, re.M | re.S).group(1)
            ref = set(re.findall(r"(--[A-Za-z_]+)", block))
            ref |= set(re.findall(r"ARGS\+=\((--[A-Za-z_]+)", sub))
            assert set(opts) == ref, ("option sets differ: only in sweep_argv %s, only in ARGS %s"
                                      % (sorted(set(opts) - ref), sorted(ref - set(opts))))
        else:
            assert "--conn_periodic" not in opts


def test_reference_thresholds():
    """[amendment 3, final check F3] D-004's thresholds are defined in
    ReplayConfig and in campaign_inspect.InspectConfig: pinned equal."""
    path = ROOT / "campaign_inspect.py"
    if not path.is_file():
        raise unittest.SkipTest("no campaign_inspect.py in the parent folder %s" % ROOT)
    import importlib.util
    spec = importlib.util.spec_from_file_location("_ci_for_replay", str(path))
    ci = importlib.util.module_from_spec(spec)
    sys.modules["_ci_for_replay"] = ci         # dataclasses resolve the module by name
    spec.loader.exec_module(ci)
    ic, rc = ci.InspectConfig(), R.ReplayConfig()
    pairs = [("a_min", "silent_frac_active"), ("r_high_hz", "high_rate_hz"),
             ("r_sat_hz", "saturated_rate_hz")]
    for a, b in pairs:
        assert getattr(ic, a) == getattr(rc, b), (a, getattr(ic, a), b, getattr(rc, b))


def test_convergence():
    raise unittest.SkipTest("not a discretisation")


def test_invariants():
    lib = library()
    sets_csv = sets_file()
    df = R.load_sets(str(sets_csv))
    assert len(df) == 60 and df["set_id"].is_unique
    assert list(df["kind"]).count("J") == 30
    vecs = R.distinct_vectors(df, lib)
    assert len(vecs) == 56, len(vecs)
    ids = [s for v in vecs for s in v["set_ids"]]
    assert sorted(ids) == sorted(df["set_id"]) and len(ids) == len(set(ids)), "set_id coverage"
    shared = [v["set_ids"] for v in vecs if len(v["set_ids"]) > 1]
    assert len(shared) == 4 and all(len(x) == 2 and x[0][:-1] == x[1][:-1] for x in shared), shared
    seed_base = 987654
    out = _TMP / "inv_out"
    plan = R.build_plan(str(sets_csv), str(lib_folder()), str(out), "inv", seed_base)
    assert [v["vector_idx"] for v in plan["vectors"]] == list(range(56))
    for v in plan["vectors"]:
        assert v["seed_master"] == seed_base + v["vector_idx"]
        assert v["sweep_dir"] == "sweep_replay_task%04d" % v["vector_idx"]
        assert len(v["params"]) == 38 and v["params"][37] == lib.nominal[37]
    assert len(plan["sets"]) == 60 and plan["n_seeds"] == 2 and plan["n_dims"] == 38
    for st in plan["sets"]:
        assert st["set_id"] in plan["vectors"][st["vector_idx"]]["set_ids"]
    # each row's vector, bit for bit, is its file row
    for _, row in df.iterrows():
        k = [st for st in plan["sets"] if st["set_id"] == row["set_id"]][0]["vector_idx"]
        assert np.array_equal(np.array(plan["vectors"][k]["params"][:37]),
                              row[R.params_columns()].to_numpy(dtype=np.float64))
        assert plan["vectors"][k]["conn_prob"] == row[R.CONN_PROB_COLUMN]
    path = R.write_plan(plan, str(out))
    back = R.read_plan(path)
    for a, b in zip(plan["vectors"], back["vectors"]):
        pa, pb = np.array(a["params"]), np.array(b["params"])
        assert np.array_equal(pa.view(np.int64), pb.view(np.int64)), "params not bit for bit"
        assert a["conn_prob"] == b["conn_prob"] and a["freeze"] == b["freeze"]
    assert back == json.loads(json.dumps(plan)), "plan JSON round trip"
    for k in ("tag", "created_utc", "sets_csv", "sets_csv_sha256", "lib_dir", "lib_sha256",
              "n_dims", "param_names", "config", "n_seeds", "seed_base", "vectors", "sets"):
        assert k in back, k
    assert set(back["lib_sha256"]) == {"HPC_main_sweep.py", "HPC_single_run.py", "ASD_fun_BD_cpp.py"}
    assert R.write_plan(dict(plan, created_utc="2000-01-01T00:00:00Z"), str(out)) == path
    expect_refusal(lambda: R.write_plan(dict(plan, seed_base=1), str(out)),
                   "differs", "write_plan over a different plan")
    # --limit keeps the first vectors and their sets
    p3 = R.build_plan(str(sets_csv), str(lib_folder()), str(out), "inv", seed_base, limit=3)
    assert len(p3["vectors"]) == 3 and {s["vector_idx"] for s in p3["sets"]} == {0, 1, 2}


def _fabricate(out: Path, plan: dict, slots: dict):
    """slots[(k, s)] = None (missing) | 'failed' | dict of sidecar fields."""
    for (k, s), spec in slots.items():
        v = plan["vectors"][k]
        topo = out / v["sweep_dir"] / "topo_00000"
        topo.mkdir(parents=True, exist_ok=True)
        if spec is None:
            continue
        if spec == "failed":
            with open(topo / "_failures.jsonl", "a") as fh:
                fh.write(json.dumps({"topo_idx": 0, "iter_idx": s, "error_type": "X",
                                     "seed_run": 5550 + s}) + "\n")
            continue
        side = {"topo_idx": 0, "iter_idx": s, "params": list(v["params"]),
                "conn_prob": v["conn_prob"], "seed_run": 1000 * k + s,
                "n_neuronal_spikes": 10, "mean_FR_Hz": 2.0, "frac_active": 0.5}
        side.update(spec)
        (topo / ("iter_%05d.json" % s)).write_text(json.dumps(side))


def test_contract():
    cfg = R.ReplayConfig()
    for fa, fr, want in [(0.0999, 1000.0, "silent"), (0.1, 300.0, "saturated"),
                         (0.1, 299.999, "high"), (0.1, np.nextafter(20.0, 21.0), "high"),
                         (0.1, 20.0, "active"), (1.0, 0.0, "active"), (0.0, 0.0, "silent")]:
        got = R.activity_class(fa, fr, cfg)
        assert got == want, (fa, fr, got, want)
    expect_refusal(lambda: R.activity_class(float("nan"), 1.0, cfg), "non-finite", "NaN class")
    lib = library()
    out = _TMP / "contract_out"
    sets = small_sets(_TMP / "contract_sets.csv", 5)
    plan = R.build_plan(str(sets), str(lib_folder()), str(out), "contract", 50)
    R.write_plan(plan, str(out))
    n_sets = len(plan["sets"])
    assert len(plan["vectors"]) == 5 and n_sets == 7, (len(plan["vectors"]), n_sets)
    p1 = list(plan["vectors"][1]["params"])
    p1[4] = float(np.nextafter(p1[4], np.inf))             # one parameter, last bit
    c4 = float(np.nextafter(plan["vectors"][4]["conn_prob"], 1.0))
    _fabricate(out, plan, {
        (0, 0): {"frac_active": 0.05, "mean_FR_Hz": 900.0}, (0, 1): {"mean_FR_Hz": 300.0},
        (1, 0): {"params": p1}, (1, 1): "failed",
        (2, 0): None, (2, 1): {"mean_FR_Hz": 25.0},
        (3, 0): {"seed_run": 77}, (3, 1): {"seed_run": 77},
        (4, 0): {"conn_prob": c4}, (4, 1): {},
    })
    idx = R.verify(plan)
    assert tuple(idx.columns) == R.INDEX_COLUMNS, list(idx.columns)
    assert len(idx) == n_sets * 2
    st = {(int(r.vector_idx), int(r.iter_idx)): r.status for r in idx.itertuples()}
    want = {(0, 0): "ok", (0, 1): "ok", (1, 0): "mismatch", (1, 1): "failed",
            (2, 0): "missing", (2, 1): "ok", (3, 0): "mismatch", (3, 1): "mismatch",
            (4, 0): "mismatch", (4, 1): "ok"}
    assert st == want, {k: (st.get(k), w) for k, w in want.items() if st.get(k) != w}
    cls = {(int(r.vector_idx), int(r.iter_idx)): r.activity_class for r in idx.itertuples()}
    assert cls[(0, 0)] == "silent" and cls[(0, 1)] == "saturated" and cls[(2, 1)] == "high"
    assert cls[(4, 1)] == "active" and cls[(1, 0)] == "" and cls[(2, 0)] == ""
    for r in idx.itertuples():
        if r.status == "ok":
            assert r.npz_relpath == "%s/topo_00000/iter_%05d.npz" % (r.sweep_dir, r.iter_idx)
        else:
            assert r.npz_relpath == "", r
        assert r.topo_idx == 0
        assert r.n_sets_sharing == len(plan["vectors"][r.vector_idx]["set_ids"])
        assert r.conn_prob == plan["vectors"][r.vector_idx]["conn_prob"]
    assert sorted(idx["n_sets_sharing"].unique()) == [1, 2]
    # [amendment 3] a sidecar whose mean_FR_Hz is null, NaN or absent -> mismatch
    for how in ("null", "nan", "absent"):
        o3 = _TMP / ("contract_fr_%s" % how)
        p3 = R.build_plan(str(sets), str(lib_folder()), str(o3), "fr", 50)
        R.write_plan(p3, str(o3))
        _fabricate(o3, p3, {(k, s): {} for k in range(5) for s in range(2)})
        side = o3 / p3["vectors"][2]["sweep_dir"] / "topo_00000" / "iter_00001.json"
        d3 = json.loads(side.read_text())
        if how == "absent":
            del d3["mean_FR_Hz"]
            side.write_text(json.dumps(d3))
        else:
            d3["mean_FR_Hz"] = None if how == "null" else float("nan")
            side.write_text(json.dumps(d3))        # NaN: Python's json writes NaN
        rc3, text3 = _main(["verify", "--plan", str(o3 / R.PLAN_NAME)])
        assert rc3 == 1, (how, rc3)
        assert text3.strip().splitlines()[-1].startswith("[replay] verify: 9 of 10"), text3[-300:]
        c3 = pd.read_csv(o3 / R.INDEX_NAME, dtype=str, keep_default_na=False)
        row = c3[(c3["vector_idx"] == "2") & (c3["iter_idx"] == "1")].iloc[0]
        assert row["status"] == "mismatch", (how, row["status"])
        assert row["mean_FR_Hz"] == "" and row["activity_class"] == "" and row["npz_relpath"] == ""
        assert row["seed_run"] == "2001" and row["frac_active"] == "0.5" and row["n_neuronal_spikes"] == "10"
        okr = c3[c3["status"] == "ok"]
        assert len(okr) > 0 and (okr[list(R.INDEX_COLUMNS)] != "").all().all(), how
        assert "mean_FR_Hz" in (o3 / R.REPORT_NAME).read_text()
    for bad in ({"seed_run": None}, {"n_neuronal_spikes": 10.0}, {"frac_active": "x"}):
        o4 = _TMP / ("contract_bad_%s" % list(bad)[0])
        p4 = R.build_plan(str(sets), str(lib_folder()), str(o4), "bad", 50)
        _fabricate(o4, p4, {(0, 0): bad})
        i4 = R.verify(p4)
        st4 = i4[(i4["vector_idx"] == 0) & (i4["iter_idx"] == 0)]["status"]
        assert len(st4) > 0 and (st4 == "mismatch").all(), (bad, list(st4))
    rc, text = _main(["verify", "--plan", str(out / R.PLAN_NAME)])
    assert rc == 1, rc
    assert text.strip().splitlines()[-1].startswith("[replay] verify:"), text[-300:]
    csv = pd.read_csv(out / R.INDEX_NAME, float_precision="round_trip", keep_default_na=False,
                      dtype={"npz_relpath": str, "activity_class": str})
    assert tuple(csv.columns) == R.INDEX_COLUMNS
    assert np.array_equal(csv["conn_prob"].to_numpy(dtype=float), idx["conn_prob"].to_numpy())
    assert list(csv["status"]) == list(idx["status"])
    assert list(csv["seed_run"].astype(str)) == ["" if pd.isna(x) else str(int(x)) for x in idx["seed_run"]]
    # the cells of one row of each status after a CSV round trip (amendment 1)
    raw = pd.read_csv(out / R.INDEX_NAME, float_precision="round_trip")
    assert raw["seed_run"].dtype == np.float64 or str(raw["seed_run"].dtype).startswith("int"), raw.dtypes
    for c in ("well", "vector_idx", "n_sets_sharing", "topo_idx", "iter_idx", "source_window_idx",
              "source_subregion"):
        assert raw[c].dtype == np.int64, (c, raw[c].dtype)
    lines = (out / R.INDEX_NAME).read_text().splitlines()
    assert "nan" not in "\n".join(lines).lower() and "None" not in "\n".join(lines) and "<NA>" not in "\n".join(lines)
    cells = {(int(r["vector_idx"]), int(r["iter_idx"])): r
             for _, r in pd.read_csv(out / R.INDEX_NAME, dtype=str, keep_default_na=False).iterrows()}
    always = R.INDEX_COLUMNS[:R.INDEX_COLUMNS.index("iter_idx") + 1] + ("status", "conn_prob")
    for key, filled, empty in [
            ((0, 1), R.INDEX_COLUMNS, ()),
            ((1, 0), ("seed_run", "n_neuronal_spikes", "mean_FR_Hz", "frac_active"),
             ("activity_class", "npz_relpath")),
            ((1, 1), ("seed_run",), ("n_neuronal_spikes", "mean_FR_Hz", "frac_active",
                                     "activity_class", "npz_relpath")),
            ((2, 0), (), ("seed_run", "n_neuronal_spikes", "mean_FR_Hz", "frac_active",
                          "activity_class", "npz_relpath"))]:
        row = cells[key]
        for c in always + tuple(filled):
            assert row[c] != "", ("%s %s: %s empty" % (key, row["status"], c))
        for c in empty:
            assert row[c] == "", ("%s %s: %s = %r, expected empty" % (key, row["status"], c, row[c]))
    assert cells[(1, 1)]["seed_run"] == "5551" and cells[(0, 1)]["seed_run"] == "1"
    assert cells[(1, 0)]["n_neuronal_spikes"] == "10" and cells[(1, 0)]["mean_FR_Hz"] == "2.0"
    assert float(cells[(2, 0)]["conn_prob"]) == plan["vectors"][2]["conn_prob"]
    rep = (out / R.REPORT_NAME).read_text()
    for needle in ("runs per status", "ok runs per activity class", "mismatch  ", "params differ"):
        assert needle in rep, needle
    # every run ok -> exit 0
    out2 = _TMP / "contract_ok"
    plan2 = R.build_plan(str(sets), str(lib_folder()), str(out2), "contract2", 50)
    R.write_plan(plan2, str(out2))
    _fabricate(out2, plan2, {(k, s): {} for k in range(5) for s in range(2)})
    rc, text = _main(["verify", "--plan", str(out2 / R.PLAN_NAME)])
    assert rc == 0, text
    assert text.strip().splitlines()[-1].startswith("[replay] verify: 10 of 10"), text[-300:]


def _main(argv):
    """replay_sets.main with stdout captured."""
    buf = io.StringIO()
    old = sys.stdout
    sys.stdout = buf
    try:
        rc = R.main(argv)
    finally:
        sys.stdout = old
    return rc, buf.getvalue()


def test_determinism():
    lib = library()
    del lib
    a = R.build_plan(str(sets_file()), str(lib_folder()), str(_TMP / "det"), "det", 5)
    b = R.build_plan(str(sets_file()), str(lib_folder()), str(_TMP / "det"), "det", 5)
    a.pop("created_utc")
    b.pop("created_utc")
    assert json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def test_edge_cases():
    lib = library()
    good = make_sets(lib)
    folder = str(lib_folder())

    def plan_of(df, name, **kw):
        path = write_sets(df, _TMP / ("edge_%s.csv" % name))
        return lambda: R.build_plan(str(path), folder, str(_TMP / "edge_out"), "edge", 0, **kw)

    # libraries
    expect_refusal(lambda: R.load_library(str(stub_lib(_TMP / "lib37", n_dims=37))),
                   "N_DIMS = 37", "37-D library")
    unp = build_folder(_TMP / "unpatched", freeze=False)
    expect_refusal(lambda: R.load_library(str(unp)), "_apply_freeze", "unpatched library")
    library_again = R.load_library(folder)            # the cache is not poisoned
    assert library_again.n_dims == 38 and library_again.has_freeze
    # axes outside the group
    for j, name in ((12, "DeltaT"), (13, "VT"), (30, "gL")):
        df = good.copy()
        df.loc[3, "params37_%d" % j] = df.loc[3, "params37_%d" % j] + 0.5
        df.loc[3, "theta37_%d" % j] = df.loc[3, "params37_%d" % j]
        expect_refusal(plan_of(df, name), "axis %s (outside the group" % name, "%s off nominal" % name)
    # theta columns swapped
    df = good.copy()
    df[["theta37_1", "theta37_4"]] = df[["theta37_4", "theta37_1"]].to_numpy()
    msg = expect_refusal(plan_of(df, "swap"), "theta check: theta37_1", "theta swap")
    assert "theta37_4" in msg
    df2 = good.copy()
    df2[["theta37_1", "theta37_4"]] = df2[["theta37_4", "theta37_1"]].to_numpy()
    R.build_plan(str(write_sets(df2, _TMP / "edge_swap2.csv")), folder, str(_TMP / "edge_out"),
                 "edge", 0, theta_check=False)          # --no_theta_check lets it through
    # a named column inconsistent
    df = good.copy()
    df["Sigma_mV"] = df["Sigma_mV"] * 1000.0
    expect_refusal(plan_of(df, "named"), "named check: column Sigma_mV", "named column")
    R.build_plan(str(_TMP / "edge_named.csv"), folder, str(_TMP / "edge_out"), "edge", 0,
                 named_check=False)
    # load_sets refusals
    df = good.copy()
    df.loc[1, "set_id"] = df.loc[0, "set_id"]
    df.loc[1, "well"] = df.loc[0, "well"]
    expect_refusal(plan_of(df, "dup"), "duplicate set_id", "duplicate set_id")
    df = good.copy()
    df.loc[0, "well"] = 999
    expect_refusal(plan_of(df, "well"), "set_id names well 3, column well is 999", "set_id vs well")
    df = good.copy()
    df.loc[0, "set_id"] = "w3_X"
    expect_refusal(plan_of(df, "kind"), "does not match", "bad kind")
    for val, tag in ((0.0, "zero"), (1.5, "big"), (-0.1, "neg")):
        df = good.copy()
        df.loc[2, R.CONN_PROB_COLUMN] = val
        expect_refusal(plan_of(df, "c" + tag), "is not in (0, 1]", "conn_prob %r" % val)
    df = good.copy()
    df.loc[2, R.CONN_PROB_COLUMN] = 1.0                  # the closed end is allowed
    df.loc[2, "u_conn_prob"] = 1.0
    R.build_plan(str(write_sets(df, _TMP / "edge_cone.csv")), folder, str(_TMP / "edge_out"), "edge", 0)
    df = good.copy()
    df.loc[5, "params37_3"] = np.nan
    msg = expect_refusal(plan_of(df, "nan"), "non-finite parameter", "NaN parameter")
    assert df.loc[5, "set_id"] in msg
    df = good.copy()
    df.loc[5, R.CONN_PROB_COLUMN] = np.nan
    expect_refusal(plan_of(df, "cnan"), "is not in (0, 1]", "NaN conn_prob")
    df = good.drop(columns=["params37_20"])
    msg = expect_refusal(plan_of(df, "miss"), "missing columns ['params37_20']", "missing column")
    assert "columns found" in msg and "theta37_20" in msg
    # the CLI refuses with exit 1 and lists the problems on stderr
    df = good.copy()
    df["Sigma_mV"] = df["Sigma_mV"] * 1000.0
    df.loc[0, "params37_12"] = 2.5
    path = write_sets(df, _TMP / "edge_cli.csv")
    err = io.StringIO()
    old = sys.stderr
    sys.stderr = err
    try:
        rc = R.main(["plan", "--sets", str(path), "--lib_dir", folder, "--out",
                     str(_TMP / "edge_cli_out"), "--tag", "x", "--seed_base", "0"])
    finally:
        sys.stderr = old
    assert rc == 1 and "REFUSED" in err.getvalue()
    assert "DeltaT" in err.getvalue() and "Sigma_mV" in err.getvalue(), err.getvalue()
    assert not (_TMP / "edge_cli_out").exists()


def test_tolerances():
    """[amendment 2] the three checks catch a wrong column, scale or unit,
    not the printing precision of the file."""
    lib = library()
    good = make_sets(lib)
    folder = str(lib_folder())
    out = str(_TMP / "tol_out")

    def plan_of(df, name, **kw):
        path = write_sets(df, _TMP / ("tol_%s.csv" % name))
        return R.build_plan(str(path), folder, out, "tol", 0, **kw)

    # theta37 and the named columns rounded to 6 significant digits: accepted
    df = good.copy()
    six = [c for c in df.columns if c.startswith("theta37_")]
    six += [c for c in R._named_columns(list(df.columns), lib.param_names)]
    assert "Sigma_mV" in six and len(six) == 37 + 13, len(six)
    for c in six:
        df[c] = [float("%.6g" % x) for x in df[c]]
    assert not df["theta37_1"].equals(good["theta37_1"]), "rounding changed nothing"
    plan = plan_of(df, "six")
    ch = plan["checks"]
    # (a): DeltaT, VT, gL and, since SPEC Block 29 (2026-12-22), I_bias are in no sweep group
    assert {lib.param_names[j] for j in range(37) if j not in lib.group_idx} == {"DeltaT", "VT", "gL", "I_bias"}
    assert ch["a"]["n_columns"] == 4 and ch["b"]["n_columns"] == 37 and ch["c"]["n_columns"] == 13, ch
    assert 0.0 < ch["b"]["max_frac"] <= 1.0 and 0.0 < ch["c"]["max_frac"] <= 1.0, ch
    assert ch["a"]["max_frac"] == 0.0, ch
    lines = R.plan_summary(plan)
    chk = [x for x in lines if x.startswith("[replay] check (")]
    assert len(chk) == 3 and all("largest deviation" in x for x in chk), chk
    assert "4 columns" in chk[0] and "37 columns" in chk[1] and "13 columns" in chk[2], chk
    # the vectors are the file's params, untouched by the rounding of the other columns
    p0 = [v for v in plan["vectors"] if "w3_J" in v["set_ids"]][0]["params"]
    assert np.array_equal(np.array(p0[:37]), good.loc[0, R.params_columns()].to_numpy(dtype=float))
    # --dry prints the same lines through the CLI
    rc, text = _main(["plan", "--sets", str(_TMP / "tol_six.csv"), "--lib_dir", folder, "--out", out,
                      "--tag", "tol", "--seed_base", "0", "--dry"])
    assert rc == 0 and text.count("[replay] check (") == 3, text
    assert not os.path.exists(os.path.join(out, R.PLAN_NAME))
    # a named column in another unit (x 1000): refused
    df = good.copy()
    df["tauA_ms"] = df["tauA_ms"] * 1000.0
    expect_refusal(lambda: plan_of(df, "unit"), "named check: column tauA_ms", "named x 1000")
    # a named column 0.5 % off: accepted (inside 1e-2)
    df = good.copy()
    df["tauA_ms"] = df["tauA_ms"] * 1.005
    plan_of(df, "halfpct")
    # the theta of a log axis holding the natural value: refused
    j = lib.param_names.index("gbarA")
    assert j in lib.log_idx
    df = good.copy()
    df["theta37_%d" % j] = df["params37_%d" % j]
    expect_refusal(lambda: plan_of(df, "natural"), "theta check: theta37_%d" % j, "natural theta")
    # DeltaT off the nominal by 1 part in 1e12: accepted, the plan stores the nominal
    k = lib.param_names.index("DeltaT")
    n = float(lib.nominal[k])
    df = good.copy()
    df["params37_%d" % k] = n * (1.0 + 1e-12)
    df["theta37_%d" % k] = df["params37_%d" % k]
    assert (df["params37_%d" % k] != n).all()
    plan = plan_of(df, "dt12")
    assert all(v["params"][k] == n for v in plan["vectors"]), "nominal not stored"
    assert all(float(item.split("=")[1]) == v["params"][lib.param_names.index(item.split("=")[0])]
               for v in plan["vectors"] for item in v["freeze"].split(","))
    assert len(plan["vectors"]) == 56
    assert 0.0 < plan["checks"]["a"]["max_frac"] <= 1.0, plan["checks"]["a"]
    # only one of a J = S pair off by 1e-12: still one vector
    df = good.copy()
    shared = [v["set_ids"] for v in plan["vectors"] if len(v["set_ids"]) == 2][0]
    i = int(df.index[df["set_id"] == shared[1]][0])
    df.loc[i, "params37_%d" % k] = n * (1.0 + 1e-12)
    df.loc[i, "theta37_%d" % k] = df.loc[i, "params37_%d" % k]
    assert len(plan_of(df, "dt12one")["vectors"]) == 56
    # by 1 part in 1e6: refused
    df = good.copy()
    df["params37_%d" % k] = n * (1.0 + 1e-6)
    df["theta37_%d" % k] = df["params37_%d" % k]
    expect_refusal(lambda: plan_of(df, "dt6"), "axis DeltaT (outside the group", "DeltaT 1e-6")


def test_run_stub():
    lib_dir = stub_lib(_TMP / "stublib_run")
    out = _TMP / "run_out"
    sets = small_sets(_TMP / "run_sets.csv", 2)
    calls = _TMP / "run_calls.log"
    os.environ["STUB_CALLS"] = str(calls)
    try:
        rc, text = _main(["plan", "--sets", str(sets), "--lib_dir", str(lib_dir), "--out", str(out),
                          "--tag", "run", "--seed_base", "100"])
        assert rc == 0, text
        assert "[replay] distinct vectors: 2" in text and "[replay] n_vectors=2" in text, text
        plan_path = str(out / R.PLAN_NAME)
        plan = R.read_plan(plan_path)
        assert [R.vector_state(plan, k) for k in (0, 1)] == ["absent", "absent"]
        rc, text = _main(["run", "--plan", plan_path, "--all", "--jobs", "2",
                          "--python", sys.executable])
        assert rc == 0, text
        assert [R.vector_state(plan, k) for k in (0, 1)] == ["done", "done"]
        n1 = len(calls.read_text().splitlines())
        assert n1 == 4, n1                       # sweep + manifest rebuild per vector
        first = [json.loads(x) for x in calls.read_text().splitlines()][0]
        assert "--rebuild_manifest_only" not in first
        for k in (0, 1):
            d = out / plan["vectors"][k]["sweep_dir"]
            assert (d / "replay_sweep.log").is_file() and (d / "manifest.json").is_file()
        # skip when done
        rc, text = _main(["run", "--plan", plan_path, "--all", "--jobs", "1"])
        assert rc == 0 and text.count("done, skipped") == 2, text
        assert len(calls.read_text().splitlines()) == n1, "a done vector was run again"
        # rename when partial, then run again
        d1 = out / plan["vectors"][1]["sweep_dir"]
        (d1 / "topo_00000" / "iter_00001.json").unlink()
        assert R.vector_state(plan, 1) == "partial"
        rc, text = _main(["run", "--plan", plan_path, "--index", "1"])
        assert rc == 0, text
        renamed = [p for p in out.iterdir() if p.name.startswith(d1.name + ".partial-")]
        assert len(renamed) == 1, [p.name for p in out.iterdir()]
        assert re.match(r"^sweep_replay_task0001\.partial-\d{8}T\d{6}Z$", renamed[0].name), renamed[0].name
        assert not (renamed[0] / "topo_00000" / "iter_00001.json").exists()
        assert R.vector_state(plan, 1) == "done"
        assert len(calls.read_text().splitlines()) == n1 + 2
        # a sweep that stops early leaves a partial folder and a non-zero exit
        os.environ["STUB_PARTIAL"] = "1"
        shutil.rmtree(out / plan["vectors"][0]["sweep_dir"])
        rc, text = _main(["run", "--plan", plan_path, "--index", "0"])
        assert rc == 1 and R.vector_state(plan, 0) == "partial", text
        del os.environ["STUB_PARTIAL"]
        rc, text = _main(["run", "--plan", plan_path, "--all"])
        assert rc == 0 and R.vector_state(plan, 0) == "done", text
        rc, text = _main(["verify", "--plan", plan_path])
        assert rc == 0 and text.strip().splitlines()[-1].startswith("[replay] verify: 4 of 4"), text
        idx = pd.read_csv(out / R.INDEX_NAME, keep_default_na=False)
        assert len(idx) == 3 * 2 and set(idx["status"]) == {"ok"}
    finally:
        os.environ.pop("STUB_CALLS", None)
        os.environ.pop("STUB_PARTIAL", None)


def _check_bytes(path: Path):
    data = path.read_bytes()
    assert b"\r" not in data, "%s: CR bytes" % path.name
    bad = [i for i, b in enumerate(data) if b > 127]
    assert not bad, "%s: non-ASCII bytes at %s" % (path.name, bad[:5])


def _clamp_state(folder: Path) -> str:
    for line in (folder / "ASD_fun_BD_cpp.py").read_text().splitlines():
        if re.match(r"^\s*dV/dt\s*=", line):
            return "yes" if re.search(r":\s*volt\s*\(unless refractory\)\s*$", line) else "no"
    raise AssertionError("no dV/dt line")


def _stub_bin(tmp: Path) -> Path:
    b = tmp / "stubbin"
    b.mkdir()
    q = b / "qsub"
    q.write_text('#!/bin/sh\nprintf \'%s\\n\' "$*" >> "$QSUB_LOG"\necho 4242.stub\n')
    q.chmod(0o755)
    return b


def test_job_scripts():
    if shutil.which("bash") is None:
        raise unittest.SkipTest("bash not available")
    for f in ("launch_replay.sh", "submit_replay.sh"):
        r = subprocess.run(["bash", "-n", str(HERE / f)], capture_output=True, text=True)
        assert r.returncode == 0, "%s: %s" % (f, r.stderr)
        _check_bytes(HERE / f)
    for f in ("replay_sets.py", "smoke_test_replay.py"):
        _check_bytes(HERE / f)
    text = (HERE / "submit_replay.sh").read_text()
    for needle in ("#PBS -N replay_sets", "#PBS -k eo", "export ROADMAP_STAGE=I15",
                   'export ROADMAP_N_TASKS="1"',
                   'ROADMAP_SCRIPT="hpc/Phenomenological_finalv1/LindaColloDUP/submit_replay.sh"',
                   "/../../../specs/roadmap/hpc_status.sh"):
        assert needle in text, needle
    tmp = _TMP / "jobs"
    tmp.mkdir()
    folder = build_folder(tmp / "LindaColloDUP")
    scan = tmp / "ANN"
    scan.mkdir()
    sets = sets_file()
    clamp = _clamp_state(folder)
    qlog = tmp / "qsub.log"
    base_env = {k: v for k, v in os.environ.items() if not k.startswith(("PBS_", "BASH_FUNC_"))}
    base_env.update({"PATH": str(_stub_bin(tmp)) + os.pathsep + os.environ.get("PATH", "/usr/bin:/bin"),
                     "QSUB_LOG": str(qlog), "SEED_SCAN_TREE": str(scan), "SETS_CSV": str(sets),
                     "REFRACTORY_CLAMP": clamp, "REPLAY_TAG": "smoke1"})

    def launch(**extra):
        env = dict(base_env)
        env.update(extra)
        return subprocess.run(["bash", str(folder / "launch_replay.sh")], env=env, cwd=str(tmp),
                              capture_output=True, text=True, timeout=300)

    camp = folder / "campaign_replay_smoke1"
    dry = launch(DRYRUN="1")
    assert dry.returncode == 0, dry.stdout + dry.stderr
    q_lines = [x for x in dry.stdout.splitlines() if "qsub " in x]
    assert len(q_lines) == 1, dry.stdout
    assert "-q cpu" in q_lines[0] and "ncpus=48" in q_lines[0] and "walltime=12:00:00" in q_lines[0]
    assert "JOBS=24" in q_lines[0], q_lines[0]
    assert "[replay] distinct vectors: 56" in dry.stdout, dry.stdout
    assert not qlog.exists(), "DRYRUN called qsub"
    assert not camp.exists(), "DRYRUN wrote the campaign folder"
    ledger = (folder / "artifacts" / "seed_ledger.tsv").read_text()
    assert "DRYRUN-not-submitted" in ledger and "56" in ledger, ledger
    assert dry.stdout.count("[replay] check (") == 3, dry.stdout
    assert "plan options" not in dry.stdout
    off = make_sets(library())
    off["Sigma_mV"] = off["Sigma_mV"] * 1000.0
    off_csv = write_sets(off, tmp / "off_named.csv")
    ref = launch(DRYRUN="1", SETS_CSV=str(off_csv))
    assert ref.returncode == 4 and "named check: column Sigma_mV" in ref.stderr, ref.stderr
    extra = launch(DRYRUN="1", SETS_CSV=str(off_csv), PLAN_EXTRA="--no_named_check --n_seeds 2")
    assert extra.returncode == 0, extra.stdout + extra.stderr
    assert "plan options    : --no_named_check --n_seeds 2" in extra.stdout, extra.stdout
    assert "skipped (--no_named_check)" in extra.stdout, extra.stdout
    bad = launch(DRYRUN="1", REFRACTORY_CLAMP=("no" if clamp == "yes" else "yes"))
    assert bad.returncode == 4 and "REFRACTORY_CLAMP" in bad.stderr, bad.stderr
    unset = launch(DRYRUN="1", REFRACTORY_CLAMP="")
    assert unset.returncode == 3, unset.stderr
    real = launch(LIMIT="2", N_SEEDS="2", NCPUS="4")
    assert real.returncode == 0, real.stdout + real.stderr
    calls = qlog.read_text().splitlines()
    assert len(calls) == 1, calls
    assert "JOBS=2" in calls[0] and str(folder / "submit_replay.sh") in calls[0], calls[0]
    plan = R.read_plan(str(camp / R.PLAN_NAME))
    assert len(plan["vectors"]) == 2 and plan["tag"] == "smoke1"
    base = plan["seed_base"]
    assert "[%d, %d)" % (base, base + 2) in real.stdout, real.stdout
    assert any(p.name.startswith("PROVENANCE_") for p in camp.iterdir())
    again = launch(LIMIT="2")
    assert again.returncode == 4 and "already exists" in again.stderr, again.stderr
    assert len(qlog.read_text().splitlines()) == 1

    # the job, SKIP_CONDA=1, on a plan whose library is the stub sweep
    lib_dir = stub_lib(tmp / "stublib")
    out = tmp / "campaign_replay_job"
    small = small_sets(tmp / "job_sets.csv", 2)
    plan = R.build_plan(str(small), str(lib_dir), str(out), "job", 10)
    R.write_plan(plan, str(out))
    job_env = {k: v for k, v in base_env.items()}
    job_env.update({"REPO_DIR": str(folder), "PLAN": str(out / R.PLAN_NAME), "JOBS": "2",
                    "SKIP_CONDA": "1", "STUB_CALLS": str(tmp / "job_calls.log")})
    job_env.pop("TMPDIR", None)
    d = subprocess.run(["bash", str(folder / "submit_replay.sh")], env=dict(job_env, DRYRUN="1"),
                       capture_output=True, text=True, timeout=120)
    assert d.returncode == 0 and "[dry run]" in d.stdout, d.stdout + d.stderr
    assert not (out / plan["vectors"][0]["sweep_dir"]).exists()
    r = subprocess.run(["bash", str(folder / "submit_replay.sh")], env=job_env,
                       capture_output=True, text=True, timeout=300)
    last = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else ""
    assert r.returncode == 0 and last.startswith("[replay] verify:"), r.stdout[-2000:] + r.stderr
    assert (out / R.INDEX_NAME).is_file()
    none = subprocess.run(["bash", str(folder / "submit_replay.sh")],
                          env={k: v for k, v in job_env.items() if k != "PLAN"},
                          capture_output=True, text=True, timeout=60)
    assert none.returncode == 2 and "PLAN" in none.stderr, none.stderr

    # the activation block under a conda stand-in that overwrites the job's names
    fake = tmp / "fakeconda"
    (fake / "bin").mkdir(parents=True)
    (fake / "etc" / "profile.d").mkdir(parents=True)
    envd = tmp / "fakeenv"
    (envd / "bin").mkdir(parents=True)
    os.symlink(sys.executable, envd / "bin" / "python")
    (fake / "etc" / "profile.d" / "conda.sh").write_text(FAKE_CONDA_SH.replace("@ENV@", str(envd)))
    cb = fake / "bin" / "conda"
    cb.write_text('#!/bin/sh\n[ "$1" = info ] && [ "$2" = --base ] && echo "%s"\n' % fake)
    mb = fake / "bin" / "module"
    mb.write_text("#!/bin/sh\nexit 0\n")
    for p in (cb, mb):
        p.chmod(0o755)
    out2 = tmp / "campaign_replay_job2"
    plan2 = R.build_plan(str(small), str(lib_dir), str(out2), "job2", 20)
    R.write_plan(plan2, str(out2))
    env2 = {k: v for k, v in job_env.items()
            if not k.startswith(("CONDA", "SKIP_CONDA", "BUILD", "HOST"))}
    env2.update({"PLAN": str(out2 / R.PLAN_NAME),
                 "PATH": str(fake / "bin") + os.pathsep + "/usr/bin" + os.pathsep + "/bin"})
    r2 = subprocess.run(["bash", str(folder / "submit_replay.sh")], env=env2,
                        capture_output=True, text=True, timeout=300)
    last2 = r2.stdout.strip().splitlines()[-1] if r2.stdout.strip() else ""
    assert r2.returncode == 0 and last2.startswith("[replay] verify: 4 of 4"), r2.stdout[-2000:] + r2.stderr
    assert "[env] %s" % (envd / "bin" / "python") in r2.stdout, r2.stdout[:800]


# A stand-in for `module` and conda: `conda activate` exports CONDA_PREFIX and
# overwrites every name the job reads or could read after the activation, as
# conda's own activation scripts can (BUILD and HOST on davinci, Block 14).
FAKE_CONDA_SH = r"""
conda() {
    case "$1" in
        activate)
            export CONDA_PREFIX="@ENV@"
            export BUILD=x86_64-conda-linux-gnu HOST=x86_64-conda-linux-gnu
            PLAN=/nonexistent/plan.json; JOBS=99; REPO_DIR=/nonexistent; DRYRUN=1
            SKIP_CONDA=0; TMPDIR=/nonexistent; PY=/bin/false; EXIT_CODE=99; RC=99
            SCRATCH=/nonexistent; CONDA_ENV=nothing
            ;;
        deactivate) : ;;
    esac
}
"""


def test_sim():
    if not RUN_SIM:
        raise unittest.SkipTest("compiled run: pass --sim (Brian2 and a C++ compiler)")
    if shutil.which("g++") is None and shutil.which("c++") is None:
        raise unittest.SkipTest("no C++ compiler")
    lib = library()
    folder = lib_folder()
    out = _TMP / "sim_out"
    sets = small_sets(_TMP / "sim_sets.csv", 2)
    rc, text = _main(["plan", "--sets", str(sets), "--lib_dir", str(folder), "--out", str(out),
                      "--tag", "sim", "--seed_base", "424242", "--c_max", "120", "--simtime", "2"])
    assert rc == 0, text
    plan_path = str(out / R.PLAN_NAME)
    t0 = time.time()
    rc, text = _main(["run", "--plan", plan_path, "--all", "--jobs", "1",
                      "--python", sys.executable, "--scratch_root", str(_TMP / "sim_scratch")])
    dt = time.time() - t0
    plan = R.read_plan(plan_path)
    if rc != 0:
        logs = [(out / v["sweep_dir"] / "replay_sweep.log") for v in plan["vectors"]]
        tails = "\n".join(p.read_text()[-1500:] for p in logs if p.exists())
        raise AssertionError("run exit %d:\n%s\n%s" % (rc, text, tails))
    rc, text = _main(["verify", "--plan", plan_path])
    assert rc == 0, text
    idx = R.verify(plan)
    assert len(idx) == 3 * 2 and set(idx["status"]) == {"ok"}, idx[["set_id", "status"]]
    for v in plan["vectors"]:
        want = np.array(v["params"], dtype=np.float64)
        seeds = []
        for s in range(2):
            j = json.loads((out / v["sweep_dir"] / "topo_00000" / ("iter_%05d.json" % s)).read_text())
            z = np.load(out / v["sweep_dir"] / "topo_00000" / ("iter_%05d.npz" % s))
            assert np.array_equal(np.asarray(j["params"], dtype=np.float64), want)
            assert np.array_equal(z["params"], want), "npz params differ"
            assert float(z["conn_prob"]) == v["conn_prob"] and j["conn_prob"] == v["conn_prob"]
            seeds.append(int(j["seed_run"]))
        assert seeds[0] != seeds[1], seeds
        spk = [np.load(out / v["sweep_dir"] / "topo_00000" / ("iter_%05d.npz" % s))["spk_N_t"]
               for s in range(2)]
        print("    [sim] vector %d: spikes %d and %d, spike trains identical: %s"
              % (v["vector_idx"], len(spk[0]), len(spk[1]),
                 len(spk[0]) == len(spk[1]) and np.array_equal(spk[0], spk[1])))
        ja = json.loads((out / v["sweep_dir"] / "job_args.json").read_text())
        assert ja["_resolved_seed_master"] == v["seed_master"] and ja["freeze"] == v["freeze"]
        assert ja["_active_param_names"] == [], ja["_active_param_names"]
    print("    [sim] 2 vectors x 2 seeds in %.0f s; seed_run %s; mean_FR_Hz %s"
          % (dt, list(idx.drop_duplicates(["vector_idx", "iter_idx"])["seed_run"]),
             [round(x, 3) for x in idx.drop_duplicates(["vector_idx", "iter_idx"])["mean_FR_Hz"]]))
    assert lib.n_dims == 38


# ---------------------------------------------------------------- runner ---

def _environment():
    parts = [f"python {platform.python_version()}"]
    for package in REPORT_PACKAGES:
        try:
            parts.append(f"{package} {importlib.metadata.version(package)}")
        except importlib.metadata.PackageNotFoundError:
            parts.append(f"{package} (not installed)")
    parts.append(platform.platform())
    parts.append(f"seed {SEED}")
    parts.append("--sim" if RUN_SIM else "no --sim")
    return " | ".join(parts)


def main():
    checks = [(name, obj) for name, obj in globals().items()
              if name.startswith("test_") and callable(obj)]
    print(f"== {Path(__file__).name}")
    print(_environment())

    results = []
    for name, func in checks:
        start = time.perf_counter()
        try:
            func()
            status, detail = "PASS", ""
        except unittest.SkipTest as exc:
            status, detail = "SKIP", str(exc)
        except NotImplementedError as exc:
            status, detail = "TODO", str(exc)
        except AssertionError as exc:
            status, detail = "FAIL", str(exc) or traceback.format_exc()
        except Exception:  # unexpected errors are reported, never hidden
            status, detail = "ERROR", traceback.format_exc()
        results.append((name, status, time.perf_counter() - start, detail))

    width = max([len(name) for name, _, _, _ in results] + [4])
    for name, status, seconds, detail in results:
        lines = detail.strip().splitlines()
        headline = lines[0] if lines else ""
        print(f"{status:<5}  {name:<{width}}  {seconds:8.3f}s  {headline}".rstrip())

    for name, status, _seconds, detail in results:
        if status in ("FAIL", "ERROR"):
            print(f"\n---- {status}: {name}\n{detail.strip()}")

    counts = {s: sum(1 for r in results if r[1] == s)
              for s in ("PASS", "FAIL", "ERROR", "TODO", "SKIP")}
    print("\n-- " + ", ".join(f"{n} {s.lower()}" for s, n in counts.items()))
    for path in _SAVED_ARTIFACTS:
        print(f"-- arrays from a failed comparison: {path}")
    failed = counts["FAIL"] + counts["ERROR"] + counts["TODO"]
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
