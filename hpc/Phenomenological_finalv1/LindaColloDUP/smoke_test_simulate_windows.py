#!/usr/bin/env python3
"""Smoke test for simulate_windows -- Block 19 in specs/SPEC.md.

The replay chain in one command: simulate_windows.sh (login node: the replay
launcher of Block 15, then ONE post-processing job submitted with
-W depend=afterany:<replay job id>) and submit_windows_post.sh (the PBS job:
verify, the virtual MEA on every replayed run, Figures A and B). Bash only,
no numerical algorithm: the oracles are the command lines the scripts build,
the files they write or leave alone, their exit status and their last line.

Everything runs inside temporary folders: a scratch copy of the repository's
hpc/ layout (the root pipeline's 7 files in Phenomenological_finalv1/, the
LindaColloDUP package with the freeze and box patches applied, as Block 15's
test builds it; "MEA Traces/" and "replay_compare/" either as stub programs
that record their arguments and write the expected files, or, with --sim,
as copies of the real ones), a synthetic sets file, a stub qsub (records
its arguments, prints a job id) and a stand-in for module and conda. No
tracked file is modified; nothing is left in the worktree.

Checks
    test_scripts         bash -n on both scripts; zero CR bytes and pure
                         ASCII in the three files; the PBS header, the
                         roadmap marker (stage I16, one task)
    test_dry_run         DRYRUN=1: the launcher's dry-run qsub line and a
                         second one holding -W depend=afterany:<replay job id>;
                         qsub called zero times; no windows_post.env written
    test_launch          a real launch: qsub called exactly twice, the second
                         call holding -W depend=afterany:<the id the stub
                         returned for the first>, REPO_DIR= and POST_ENV=; the
                         env file holds the eight keys, MEA_ARGS with its
                         spaces and FIG_ARGS (with an '=') as given; the
                         printed "stop all: qdel <id1> <id2>"
    test_refusals        without REFRACTORY_CLAMP: exit 3 (the launcher's
                         status), qsub zero times; a RECORDINGS folder without
                         its index: exit 2 before the launcher runs
    test_prepare         PREPARE=1 on a folder without pipeline files copies
                         the 7 files and applies the two patches; on a folder
                         that has them it changes no byte of them
    test_job             submit_windows_post.sh, SKIP_CONDA=1, on a fabricated
                         campaign (a real plan of replay_sets.py, fabricated
                         sidecars) with stub process_campaign.py,
                         eap_template_library.py and make_replay_figures.py:
                         the MEA program called once per sweep folder that
                         holds runs, MEA_ARGS split into words; [amendment 5]
                         a sweep_replay_task0000.partial-<UTC> folder holding
                         runs is not passed to it, its MEA files not counted; a second run
                         calls it zero times; a failing sweep is named, d = 1,
                         exit 1; a run missing: exit 1; no ok run: exit 3; a
                         figure failure: exit 3; a missing variable or key:
                         exit 2; DRYRUN=1 runs nothing; the last line's form
    test_job_conda       the job's real activation block through a module and
                         conda stand-in whose activation overwrites the job's
                         variable names: the same result as with SKIP_CONDA=1
    test_convergence     skipped: not a discretisation
    test_sim             --sim only (Brian2, a C++ compiler): a real launch
                         with the stub qsub (2 vectors x 2 seeds, C_MAX 120,
                         SIMTIME 2), the replay job submit_replay.sh and then
                         submit_windows_post.sh run with the variables qsub
                         received, SKIP_CONDA=1, the real programs: 4
                         mea_iter files, the Figure A and B files and
                         replay_ifr_stats.csv, last line 4 of 4 runs ok and 0
                         failed MEA runs, exit 0

Run (in hpc/Phenomenological_finalv1/LindaColloDUP/ of a clone, python3 with
numpy, pandas and brian2; --sim also scipy, matplotlib and a C++ compiler)
    python3 smoke_test_simulate_windows.py          # about 1 min
    python3 smoke_test_simulate_windows.py --sim    # adds the compiled chain, a few min
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.

Keep this file pure ASCII so it survives transfer to the cluster.
"""
from __future__ import annotations

import atexit
import hashlib
import importlib.metadata
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent              # .../LindaColloDUP
ROOT = HERE.parent                                  # hpc/Phenomenological_finalv1
HPC = ROOT.parent                                   # hpc/
SEED = 12345
REPORT_PACKAGES = ("numpy", "pandas", "brian2", "scipy", "matplotlib")
RUN_SIM = "--sim" in sys.argv

PIPELINE_FILES = ("HPC_main_sweep.py", "HPC_single_run.py", "ASD_fun_BD_cpp.py",
                  "aggregate_sweep.py", "burst_metrics.py", "burst_plots.py",
                  "synapse_pdist.csv")
PACKAGE_FILES = ("apply_freeze_patch.py", "apply_box_patch.py", "seed_alloc.py",
                 "replay_sets.py", "launch_replay.sh", "submit_replay.sh",
                 "simulate_windows.sh", "submit_windows_post.sh")
SCRIPTS = ("simulate_windows.sh", "submit_windows_post.sh")
# The 13 free axes of campaign n01 (Block 4), as Block 15's test varies them.
FREE13 = ("Sigma", "gbarA", "delta_gA", "tauA", "U_0_ar", "U_max", "U_0_sr",
          "Omega_f_sr", "Omega_f_ar", "Omega_d", "g_ampa", "g_nmda", "x0")
MEA_DEFAULT = "--n_side 3 --pitch 60 --edge 25 --fs 10110.09"
FIG_ARGS = "--t_skip 2 --zoom_start=0.5"
ENV_KEYS = ("PLAN", "CAMPAIGN", "CONDA_ENV", "POST_NCPUS", "RECORDINGS", "MEA_ARGS",
            "FIG_ARGS", "MEA_DIR")
LAST_LINE = re.compile(r"^\[windows\] done: (\d+) of (\d+) planned runs ok, (\d+) MEA files, "
                       r"(\d+) sweep folder\(s\) with a failed MEA run, figures in (\S.*)$")

_TMP = Path(tempfile.mkdtemp(prefix="windows_smoke_"))
atexit.register(shutil.rmtree, _TMP, True)
_CACHE = {}

sys.dont_write_bytecode = True                      # leave no __pycache__ in the clone
sys.path.insert(0, str(HERE))
import replay_sets as R                             # noqa: E402


# --------------------------------------------------------------- helpers ---

def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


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


STUB_MEA = r'''
import argparse, glob, json, os, sys
p = argparse.ArgumentParser()
for o in ('--campaign', '--out', '--library', '--workers'):
    p.add_argument(o)
a, rest = p.parse_known_args()
with open(os.environ['STUB_MEA_CALLS'], 'a') as fh:
    fh.write(json.dumps(sys.argv[1:]) + '\n')
name = os.path.basename(os.path.normpath(a.campaign))
if name in os.environ.get('STUB_MEA_FAIL', '').split(','):
    print('stub MEA: failing on purpose for ' + name)
    sys.exit(1)
assert os.path.isfile(a.library), a.library
n = 0
for it in sorted(glob.glob(os.path.join(a.campaign, 'topo_*', 'iter_*.npz'))):
    td = os.path.join(a.out, os.path.basename(os.path.dirname(it)))
    os.makedirs(td, exist_ok=True)
    with open(os.path.join(td, 'mea_' + os.path.basename(it)), 'wb') as fh:
        fh.write(b'stub')
    n += 1
with open(os.path.join(a.out, 'mea_manifest.json'), 'w') as fh:
    json.dump({'stub': True, 'total_done': n}, fh)
print('[mea] stub: %d iters' % n)
'''

STUB_LIB = r'''
import argparse, json, os, sys
p = argparse.ArgumentParser()
p.add_argument('--out', default='eap_library.npz')
a = p.parse_args()
with open(os.environ['STUB_LIB_CALLS'], 'a') as fh:
    fh.write(json.dumps(sys.argv[1:]) + '\n')
with open(a.out, 'wb') as fh:
    fh.write(b'stub library')
print('[eap] stub library -> ' + a.out)
'''

STUB_FIG = r'''
import argparse, json, os, sys
p = argparse.ArgumentParser()
for o in ('--campaign', '--out', '--mea', '--recordings'):
    p.add_argument(o)
a, rest = p.parse_known_args()
with open(os.environ['STUB_FIG_CALLS'], 'a') as fh:
    fh.write(json.dumps(sys.argv[1:]) + '\n')
if os.environ.get('STUB_FIG_FAIL') == '1':
    sys.exit(1)
os.makedirs(a.out, exist_ok=True)
for f in ('figA_w3_J_full.png', 'figA_w3_J_zoom.png', 'figB_DUP.png', 'replay_ifr_stats.csv'):
    with open(os.path.join(a.out, f), 'w') as fh:
        fh.write('stub\n')
print('[figures] wrote stub files in ' + a.out)
'''


def build_tree(dest: Path, pipeline: bool = True, real_programs: bool = False) -> Path:
    """A scratch copy of the repository's hpc/ layout. Returns the
    LindaColloDUP folder. pipeline: copy the 7 pipeline files into it and run
    the freeze and box patches (as smoke_test_replay.build_folder does);
    real_programs: copy hpc/MEA Traces/ and hpc/replay_compare/, else write
    stub programs at their paths."""
    pf = dest / "hpc" / "Phenomenological_finalv1"
    lcd = pf / "LindaColloDUP"
    lcd.mkdir(parents=True)
    for f in PIPELINE_FILES:
        shutil.copy(ROOT / f, pf / f)
    for f in PACKAGE_FILES:
        shutil.copy(HERE / f, lcd / f)
    if pipeline:
        for f in PIPELINE_FILES:
            shutil.copy(ROOT / f, lcd / f)
        for patch in ("apply_freeze_patch.py", "apply_box_patch.py"):
            r = subprocess.run([sys.executable, patch], cwd=str(lcd), capture_output=True, text=True)
            assert r.returncode == 0, "%s failed: %s" % (patch, r.stdout + r.stderr)
    mea = dest / "hpc" / "MEA Traces"
    fig = dest / "hpc" / "replay_compare"
    if real_programs:
        ign = shutil.ignore_patterns("__pycache__", "*.pyc")
        shutil.copytree(HPC / "MEA Traces", mea, ignore=ign)
        shutil.copytree(HPC / "replay_compare", fig, ignore=ign)
    else:
        mea.mkdir(parents=True)
        fig.mkdir(parents=True)
        (mea / "process_campaign.py").write_text(STUB_MEA)
        (mea / "eap_template_library.py").write_text(STUB_LIB)
        (fig / "make_replay_figures.py").write_text(STUB_FIG)
    return lcd


def lib_folder() -> Path:
    if "lcd" not in _CACHE:
        _CACHE["lcd"] = build_tree(_TMP / "base")
    return _CACHE["lcd"]


def library():
    if "L" not in _CACHE:
        _CACHE["L"] = R.load_library(str(lib_folder()))
        _CACHE["bounds"] = np.array(sys.modules["HPC_main_sweep"].PARAM_BOUNDS, dtype=float)
    return _CACHE["L"]


def make_sets(path: Path, n_wells: int = 3, seed: int = SEED) -> Path:
    """A synthetic sets file in the handoff's format (SPEC Block 15): wells
    3, 5, ..., kinds J and S, distinct vectors (2 per well); the 13 free axes
    of n01 drawn in their boxes, every other axis at its nominal value; no
    theta37 or named columns (checks (b) and (c) are then skipped)."""
    lib = library()
    bounds = _CACHE["bounds"]
    rng = np.random.default_rng(seed)
    log = set(lib.log_idx)
    rows = []
    for i in range(n_wells):
        w = 3 + 2 * i
        for kind in ("J", "S"):
            p = np.array(lib.nominal[:R.N_DIMS_FILE], dtype=np.float64)
            for n in FREE13:
                j = lib.param_names.index(n)
                lo, hi = bounds[j]
                u = float(rng.random())
                p[j] = (float(np.exp(np.log(lo) + u * (np.log(hi) - np.log(lo))))
                        if j in log else lo + u * (hi - lo))
            row = {"set_id": "w%d_%s" % (w, kind), "well": w,
                   "condition": "control" if w % 4 == 1 else "DUP",
                   "batch": "b1", "reliability": "ok, two windows",
                   "source_subregion": w % 4, "source_window_idx": w % 7,
                   R.CONN_PROB_COLUMN: 0.05 + 0.3 * float(rng.random())}
            for j in range(R.N_DIMS_FILE):
                row["params37_%d" % j] = float(p[j])
            rows.append(row)
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def stub_bin(tmp: Path) -> Path:
    """A stub qsub: appends its argv (JSON) to $QSUB_LOG, prints <1000+n>.stub."""
    b = tmp / "stubbin"
    b.mkdir(parents=True)
    q = b / "qsub"
    q.write_text("#!%s\nimport json, os, sys\nlog = os.environ['QSUB_LOG']\n"
                 "n = sum(1 for _ in open(log)) if os.path.exists(log) else 0\n"
                 "open(log, 'a').write(json.dumps(sys.argv[1:]) + '\\n')\n"
                 "print('%%d.stub' %% (1001 + n))\n" % sys.executable)
    q.chmod(0o755)
    return b


def qsub_calls(log: Path):
    if not log.exists():
        return []
    return [json.loads(x) for x in log.read_text().splitlines() if x.strip()]


def base_env(tmp: Path, folder: Path, sets: Path) -> dict:
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("PBS_", "BASH_FUNC_")) and k not in
           ("DRYRUN", "PREPARE", "RECORDINGS", "MEA_ARGS", "FIG_ARGS", "REFRACTORY_CLAMP",
            "LIMIT", "PLAN_EXTRA", "SEED_BASE_OVERRIDE", "REPLAY_TAG", "SETS_CSV")}
    scan = tmp / "ANN"
    scan.mkdir(exist_ok=True)
    env.update({"PATH": str(stub_bin(tmp)) + os.pathsep + os.environ.get("PATH", "/usr/bin:/bin"),
                "QSUB_LOG": str(tmp / "qsub.log"), "SEED_SCAN_TREE": str(scan),
                "SETS_CSV": str(sets),
                "REFRACTORY_CLAMP": _clamp_state(folder if (folder / "ASD_fun_BD_cpp.py").exists()
                                                 else ROOT)})
    return env


def run_sw(folder: Path, env: dict, **extra):
    e = dict(env)
    e.update(extra)
    e = {k: v for k, v in e.items() if v is not None}
    return subprocess.run(["bash", str(folder / "simulate_windows.sh")], env=e, cwd=str(folder.parent),
                          capture_output=True, text=True, timeout=600)


def run_job(folder: Path, env: dict, timeout=600, **extra):
    e = dict(env)
    e.update(extra)
    e = {k: v for k, v in e.items() if v is not None}
    return subprocess.run(["bash", str(folder / "submit_windows_post.sh")], env=e,
                          capture_output=True, text=True, timeout=timeout)


def last_line(text: str) -> str:
    lines = text.strip().splitlines()
    return lines[-1] if lines else ""


def v_vars(argv) -> dict:
    """The -v list of a recorded qsub call as a dict (no ',' in the values)."""
    v = argv[argv.index("-v") + 1]
    return dict(item.split("=", 1) for item in v.split(","))


def read_env_file(path: Path) -> dict:
    out = {}
    for line in path.read_text().splitlines():
        k, _, v = line.partition("=")
        assert k not in out, "key %s twice" % k
        out[k] = v
    return out


def fabricate_campaign(folder: Path, name: str, n_wells: int = 2, sidecars: bool = True,
                       drop=()) -> Path:
    """A replay campaign: a real plan (replay_sets.py plan) and, per planned
    run, a sidecar that verify reads as ok (params, conn_prob, an integer
    seed_run and n_neuronal_spikes, finite rates) beside an iter npz. drop:
    (vector_idx, s) slots left without any file."""
    camp = folder / name
    sets = make_sets(_TMP / ("sets_%s.csv" % name), n_wells=n_wells)
    r = subprocess.run([sys.executable, str(folder / "replay_sets.py"), "plan", "--sets", str(sets),
                        "--lib_dir", str(folder), "--out", str(camp), "--tag", name,
                        "--seed_base", "100", "--n_seeds", "2", "--simtime", "2", "--c_max", "120"],
                       capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stdout + r.stderr
    plan = R.read_plan(str(camp / R.PLAN_NAME))
    for v in plan["vectors"]:
        topo = camp / v["sweep_dir"] / "topo_00000"
        topo.mkdir(parents=True)
        if not sidecars:
            continue
        for s in range(2):
            if (v["vector_idx"], s) in drop:
                continue
            np.savez(topo / ("iter_%05d.npz" % s), params=np.array(v["params"]))
            (topo / ("iter_%05d.json" % s)).write_text(json.dumps({
                "topo_idx": 0, "iter_idx": s, "params": v["params"], "conn_prob": v["conn_prob"],
                "seed_run": int(v["seed_master"]) * 10 + s, "n_neuronal_spikes": 5 + s,
                "mean_FR_Hz": 1.0 + s, "frac_active": 0.5}))
    return camp


def write_env_file(camp: Path, recordings: str = "", mea_args: str = MEA_DEFAULT,
                   fig_args: str = FIG_ARGS, ncpus: int = 2, skip=()) -> Path:
    vals = {"PLAN": str(camp / R.PLAN_NAME), "CAMPAIGN": str(camp), "CONDA_ENV": "brian_final",
            "POST_NCPUS": str(ncpus), "RECORDINGS": recordings, "MEA_ARGS": mea_args,
            "FIG_ARGS": fig_args, "MEA_DIR": str(camp / "mea")}
    path = camp / "windows_post.env"
    path.write_text("".join("%s=%s\n" % (k, vals[k]) for k in ENV_KEYS if k not in skip))
    return path


def job_env(tmp: Path, folder: Path, post_env: Path) -> dict:
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("PBS_", "BASH_FUNC_")) and k not in ("DRYRUN", "TMPDIR")}
    env.update({"REPO_DIR": str(folder), "POST_ENV": str(post_env), "SKIP_CONDA": "1",
                "STUB_MEA_CALLS": str(tmp / "mea_calls.log"),
                "STUB_LIB_CALLS": str(tmp / "lib_calls.log"),
                "STUB_FIG_CALLS": str(tmp / "fig_calls.log")})
    return env


def calls(path: Path):
    if not path.exists():
        return []
    return [json.loads(x) for x in path.read_text().splitlines() if x.strip()]


def reset_calls(tmp: Path):
    for n in ("mea_calls.log", "lib_calls.log", "fig_calls.log"):
        p = tmp / n
        if p.exists():
            p.unlink()


# ---------------------------------------------------------------- checks ---

def test_scripts():
    if shutil.which("bash") is None:
        raise unittest.SkipTest("bash not available")
    for f in SCRIPTS:
        r = subprocess.run(["bash", "-n", str(HERE / f)], capture_output=True, text=True)
        assert r.returncode == 0, "%s: %s" % (f, r.stderr)
    for f in SCRIPTS + ("smoke_test_simulate_windows.py",):
        _check_bytes(HERE / f)
    text = (HERE / "submit_windows_post.sh").read_text()
    for needle in ("#PBS -N windows_post", "#PBS -k eo", "export ROADMAP_STAGE=I16",
                   'export ROADMAP_N_TASKS="1"',
                   'ROADMAP_SCRIPT="hpc/Phenomenological_finalv1/LindaColloDUP/submit_windows_post.sh"',
                   "/../../../specs/roadmap/hpc_status.sh", 'WP_PY="${CONDA_PREFIX:-}/bin/python"'):
        assert needle in text, needle
    assert text.splitlines()[0] == "#!/bin/bash"
    assert (HERE / "simulate_windows.sh").read_text().splitlines()[0] == "#!/bin/bash"


def _launch_setup(name: str):
    tmp = _TMP / name
    folder = build_tree(tmp)
    sets = make_sets(tmp / "sets.csv")
    return tmp, folder, base_env(tmp, folder, sets)


def test_dry_run():
    tmp, folder, env = _launch_setup("dry")
    r = run_sw(folder, env, DRYRUN="1", REPLAY_TAG="dry1")
    out = r.stdout
    assert r.returncode == 0, out + r.stderr
    q = [x for x in out.splitlines() if "[dry run] qsub " in x]
    assert len(q) == 2, q
    assert "ncpus=48,walltime=12:00:00" in q[0] and "submit_replay.sh" in q[0], q[0]
    assert "-W depend=afterany:<replay job id>" in q[1], q[1]
    assert "-q cpu -l select=1:ncpus=24,walltime=04:00:00" in q[1], q[1]
    assert ('REPO_DIR=%s,POST_ENV=%s/campaign_replay_dry1/windows_post.env' % (folder, folder)) in q[1], q[1]
    assert str(folder / "submit_windows_post.sh") in q[1]
    assert "  MEA_ARGS=%s" % MEA_DEFAULT in out, out
    assert qsub_calls(tmp / "qsub.log") == [], "DRYRUN called qsub"
    found = list(tmp.rglob("windows_post.env"))
    assert not found, found
    assert not (folder / "campaign_replay_dry1").exists()


def test_launch():
    tmp, folder, env = _launch_setup("launch")
    r = run_sw(folder, env, REPLAY_TAG="real1", LIMIT="2", NCPUS="4", N_SEEDS="2",
               POST_NCPUS="6", POST_WALLTIME="01:30:00", POST_QUEUE="cpuq", FIG_ARGS=FIG_ARGS)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr
    c = qsub_calls(tmp / "qsub.log")
    assert len(c) == 2, c
    first, second = c
    assert "submit_replay.sh" in first[-1]
    assert second[second.index("-W") + 1] == "depend=afterany:1001.stub", second
    assert second[:4] == ["-q", "cpuq", "-l", "select=1:ncpus=6,walltime=01:30:00"], second
    camp = folder / "campaign_replay_real1"
    vv = v_vars(second)
    assert set(vv) == {"REPO_DIR", "POST_ENV"}, vv
    assert vv["REPO_DIR"] == str(folder) and vv["POST_ENV"] == str(camp / "windows_post.env"), vv
    assert second[-1] == str(folder / "submit_windows_post.sh"), second
    envf = read_env_file(camp / "windows_post.env")
    assert tuple(envf) == ENV_KEYS, list(envf)
    assert envf["MEA_ARGS"] == MEA_DEFAULT and envf["FIG_ARGS"] == FIG_ARGS, envf
    assert envf["PLAN"] == str(camp / R.PLAN_NAME) and (camp / R.PLAN_NAME).is_file()
    assert envf["CAMPAIGN"] == str(camp) and envf["MEA_DIR"] == str(camp / "mea"), envf
    assert envf["POST_NCPUS"] == "6" and envf["CONDA_ENV"] == "brian_final" and envf["RECORDINGS"] == ""
    assert "stop all: qdel 1001.stub 1002.stub" in r.stdout, r.stdout[-1500:]
    assert "stop    : qdel 1001.stub" in r.stdout


def test_refusals():
    tmp, folder, env = _launch_setup("refuse")
    r = run_sw(folder, env, REFRACTORY_CLAMP=None, REPLAY_TAG="r1")
    assert r.returncode == 3, (r.returncode, r.stdout[-1500:], r.stderr)
    assert "REFRACTORY_CLAMP" in r.stderr
    assert qsub_calls(tmp / "qsub.log") == []
    rec = tmp / "recordings_without_index"
    rec.mkdir()
    ledger = folder / "artifacts" / "seed_ledger.tsv"
    before = ledger.read_bytes() if ledger.exists() else None
    r = run_sw(folder, env, RECORDINGS=str(rec), REPLAY_TAG="r2")
    assert r.returncode == 2 and "recorded_windows_index.csv" in r.stderr, (r.returncode, r.stderr)
    assert "step 1 of 2" not in r.stdout and "Replay campaign" not in r.stdout, r.stdout
    after = ledger.read_bytes() if ledger.exists() else None
    assert before == after, "the launcher ran (the seed ledger changed)"
    assert qsub_calls(tmp / "qsub.log") == []
    (rec / "recorded_windows_index.csv").write_text("well,condition,subregion,window_idx,file\n")
    r = run_sw(folder, env, RECORDINGS=str(rec), REPLAY_TAG="r3", DRYRUN="1")
    assert r.returncode == 0 and "  RECORDINGS=%s" % rec in r.stdout, r.stdout[-1500:] + r.stderr


def test_prepare():
    tmp = _TMP / "prepare"
    folder = build_tree(tmp, pipeline=False)
    sets = make_sets(tmp / "sets.csv")
    for f in PIPELINE_FILES:
        assert not (folder / f).exists()
    env = base_env(tmp, folder, sets)
    r = run_sw(folder, env, PREPARE="1", DRYRUN="1", REPLAY_TAG="p1")
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr
    parent = folder.parent
    for f in PIPELINE_FILES:
        assert (folder / f).is_file(), f
        if f != "HPC_main_sweep.py":
            assert _sha(folder / f) == _sha(parent / f), "%s differs from the parent's" % f
    sweep = (folder / "HPC_main_sweep.py").read_text()
    assert "def _apply_freeze(" in sweep, "freeze patch not applied"
    assert "[LindaColloDUP box 2026-10-30]" in sweep, "box patch not applied"
    for patch in ("apply_freeze_patch.py", "apply_box_patch.py"):
        c = subprocess.run([sys.executable, patch, "--check"], cwd=str(folder), capture_output=True, text=True)
        assert c.returncode == 0, c.stdout + c.stderr
    assert r.stdout.count("[prepare] copied ") == 7, r.stdout
    before = {f: _sha(folder / f) for f in PIPELINE_FILES}
    mtimes = {f: (folder / f).stat().st_mtime_ns for f in PIPELINE_FILES}
    r2 = run_sw(folder, env, PREPARE="1", DRYRUN="1", REPLAY_TAG="p2")
    assert r2.returncode == 0, r2.stdout[-2000:] + r2.stderr
    assert "HPC_main_sweep.py exists: nothing copied" in r2.stdout, r2.stdout
    assert {f: _sha(folder / f) for f in PIPELINE_FILES} == before
    assert {f: (folder / f).stat().st_mtime_ns for f in PIPELINE_FILES} == mtimes
    # a folder that holds some pipeline files but not HPC_main_sweep.py: those are kept
    tmp3 = _TMP / "prepare3"
    f3 = build_tree(tmp3, pipeline=False)
    (f3 / "ASD_fun_BD_cpp.py").write_text("# a local copy\n" + (ROOT / "ASD_fun_BD_cpp.py").read_text())
    own = _sha(f3 / "ASD_fun_BD_cpp.py")
    env3 = base_env(tmp3, f3, sets)
    r3 = run_sw(f3, env3, PREPARE="1", DRYRUN="1", REPLAY_TAG="p3")
    assert r3.returncode == 0, r3.stdout[-2000:] + r3.stderr
    assert _sha(f3 / "ASD_fun_BD_cpp.py") == own and "ASD_fun_BD_cpp.py exists here: kept" in r3.stdout


def _job_folder():
    if "job" not in _CACHE:
        tmp = _TMP / "job"
        _CACHE["job"] = (tmp, build_tree(tmp))
    return _CACHE["job"]


def test_job():
    tmp, folder = _job_folder()
    camp = fabricate_campaign(folder, "campaign_replay_jobA", n_wells=2)      # 4 vectors x 2
    rec = tmp / "rec"
    rec.mkdir()
    (rec / "recorded_windows_index.csv").write_text("well,condition,subregion,window_idx,file\n")
    post = write_env_file(camp, recordings=str(rec))
    env = job_env(tmp, folder, post)
    # [amendment 5] a folder Block 15 renamed .partial-<UTC>, holding runs, and
    # MEA files under that name: never processed, never counted
    part = "sweep_replay_task0000.partial-20261204T101010Z"
    shutil.copytree(camp / "sweep_replay_task0000", camp / part)
    (camp / "mea" / part / "topo_00000").mkdir(parents=True)
    (camp / "mea" / part / "topo_00000" / "mea_iter_00000.npz").write_bytes(b"stale")

    d = run_job(folder, env, DRYRUN="1")
    assert d.returncode == 0 and "[dry run]" in d.stdout, d.stdout + d.stderr
    assert not calls(tmp / "mea_calls.log") and not (camp / "mea" / "eap_library.npz").exists()

    r = run_job(folder, env)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr
    m = LAST_LINE.match(last_line(r.stdout))
    assert m, last_line(r.stdout)
    a, b, c, dd = (int(x) for x in m.groups()[:4])
    assert (a, b, c, dd) == (8, 8, 8, 0), m.groups()
    fig_dir = Path(m.group(5))
    assert fig_dir.parent == camp and fig_dir.name.startswith("replay_figures_"), fig_dir
    mc = calls(tmp / "mea_calls.log")
    sweeps = sorted(p.name for p in camp.glob("sweep_replay_task*") if ".partial-" not in p.name)
    assert len(mc) == 4 == len(sweeps), mc
    assert sorted(Path(x[x.index("--campaign") + 1]).name for x in mc) == sweeps
    assert not any(".partial-" in a for x in mc for a in x), mc
    for x in mc:
        name = Path(x[x.index("--campaign") + 1]).name
        assert x[x.index("--out") + 1] == str(camp / "mea" / name), x
        assert x[x.index("--library") + 1] == str(camp / "mea" / "eap_library.npz"), x
        assert x[x.index("--workers") + 1] == "1", x
        assert x[-8:] == MEA_DEFAULT.split(), x                   # split into words
        assert (camp / "mea" / (name + ".log")).is_file()
    assert len(calls(tmp / "lib_calls.log")) == 1
    fc = calls(tmp / "fig_calls.log")
    assert len(fc) == 1, fc
    assert fc[0] == ["--campaign", str(camp), "--mea", str(camp / "mea"), "--out", str(fig_dir),
                     "--recordings", str(rec)] + FIG_ARGS.split(), fc[0]
    assert (camp / R.INDEX_NAME).is_file() and (camp / R.REPORT_NAME).is_file()
    assert len(list((camp / "mea").glob("sweep_replay_task*/topo_00000/mea_iter_*.npz"))) == 9   # 8 + the stale one
    assert "%s: not a sweep_replay_task<digits> folder, ignored" % part in r.stdout, r.stdout

    # a second run: every sweep has its MEA files -> zero MEA calls, library kept
    reset_calls(tmp)
    r2 = run_job(folder, env)
    assert r2.returncode == 0, r2.stdout[-2000:] + r2.stderr
    assert calls(tmp / "mea_calls.log") == [] and calls(tmp / "lib_calls.log") == []
    assert LAST_LINE.match(last_line(r2.stdout)).groups()[:4] == ("8", "8", "8", "0")

    # a failing sweep is named; d = 1; exit 1; the others are processed
    reset_calls(tmp)
    campB = fabricate_campaign(folder, "campaign_replay_jobB", n_wells=1)     # 2 vectors x 2
    envB = job_env(tmp, folder, write_env_file(campB, ncpus=1))
    r3 = run_job(folder, envB, STUB_MEA_FAIL="sweep_replay_task0001")
    assert r3.returncode == 1, (r3.returncode, r3.stdout[-2000:], r3.stderr)
    assert "FAILED MEA run: sweep_replay_task0001" in r3.stdout, r3.stdout
    m3 = LAST_LINE.match(last_line(r3.stdout))
    assert m3 and m3.groups()[:4] == ("4", "4", "2", "1"), last_line(r3.stdout)
    assert len(calls(tmp / "mea_calls.log")) == 2

    # a planned run missing: a < b -> exit 1
    reset_calls(tmp)
    campC = fabricate_campaign(folder, "campaign_replay_jobC", n_wells=1, drop=[(1, 1)])
    r4 = run_job(folder, job_env(tmp, folder, write_env_file(campC)))
    assert r4.returncode == 1, (r4.returncode, r4.stdout[-2000:], r4.stderr)
    assert LAST_LINE.match(last_line(r4.stdout)).groups()[:4] == ("3", "4", "3", "0"), last_line(r4.stdout)

    # no ok run: exit 3, no MEA call, no figure
    reset_calls(tmp)
    campD = fabricate_campaign(folder, "campaign_replay_jobD", n_wells=1, sidecars=False)
    r5 = run_job(folder, job_env(tmp, folder, write_env_file(campD)))
    assert r5.returncode == 3, (r5.returncode, r5.stdout[-2000:], r5.stderr)
    assert calls(tmp / "mea_calls.log") == [] and calls(tmp / "fig_calls.log") == []
    assert "0 of 4 planned runs ok" in r5.stdout

    # a figure failure: exit 3
    reset_calls(tmp)
    r6 = run_job(folder, envB, STUB_FIG_FAIL="1")
    assert r6.returncode == 3, (r6.returncode, r6.stdout[-2000:])
    assert len(calls(tmp / "fig_calls.log")) == 1

    # refused starts: exit 2
    r7 = run_job(folder, env, POST_ENV=None)
    assert r7.returncode == 2 and "POST_ENV" in r7.stderr, r7.stderr
    r8 = run_job(folder, job_env(tmp, folder, write_env_file(campD, skip=("FIG_ARGS",))))
    assert r8.returncode == 2 and "FIG_ARGS" in r8.stderr, r8.stderr
    r9 = run_job(folder, job_env(tmp, folder, write_env_file(campD, recordings=str(tmp / "nowhere"))))
    assert r9.returncode == 2 and "recorded_windows_index.csv" in r9.stderr, r9.stderr

    # a value holding '=' and spaces reaches the program as it was written
    reset_calls(tmp)
    envE = job_env(tmp, folder, write_env_file(campB, fig_args="--only w3_J  --zoom_start=0.25"))
    r10 = run_job(folder, envE)
    assert r10.returncode == 0, r10.stdout[-1500:]           # every MEA file exists by now: d = 0
    assert calls(tmp / "fig_calls.log")[0][-3:] == ["--only", "w3_J", "--zoom_start=0.25"]


FAKE_CONDA_SH = r"""
conda() {
    case "$1" in
        activate)
            export CONDA_PREFIX="@ENV@"
            export BUILD=x86_64-conda-linux-gnu HOST=x86_64-conda-linux-gnu
            REPO_DIR=/nonexistent; POST_ENV=/nonexistent/windows_post.env; PLAN=/nonexistent/plan.json
            CAMPAIGN=/nonexistent; MEA_DIR=/nonexistent; MEA_ARGS="--bogus 1"; FIG_ARGS="--bogus 2"
            RECORDINGS=/nonexistent; POST_NCPUS=999; CONDA_ENV=nothing; DRYRUN=1; SKIP_CONDA=0
            TMPDIR=/nonexistent; PY=/bin/false; EXIT=99; RC=99; LIB=/nonexistent
            ;;
        deactivate) : ;;
    esac
}
"""


def test_job_conda():
    tmp, folder = _job_folder()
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
    results = []
    for mode in ("skip", "conda"):
        reset_calls(tmp)
        camp = fabricate_campaign(folder, "campaign_replay_cond_%s" % mode, n_wells=1)
        env = job_env(tmp, folder, write_env_file(camp))
        if mode == "conda":
            env = {k: v for k, v in env.items()
                   if not k.startswith(("CONDA", "SKIP_CONDA", "BUILD", "HOST"))}
            env["PATH"] = str(fake / "bin") + os.pathsep + "/usr/bin" + os.pathsep + "/bin"
        r = run_job(folder, env)
        assert r.returncode == 0, (mode, r.returncode, r.stdout[-2500:], r.stderr)
        if mode == "conda":
            assert "[env] %s" % (envd / "bin" / "python") in r.stdout, r.stdout[:1500]
        mc = calls(tmp / "mea_calls.log")
        groups = LAST_LINE.match(last_line(r.stdout)).groups()[:4]
        results.append((groups, len(mc), sorted(x[-8:] == MEA_DEFAULT.split() for x in mc),
                        len(calls(tmp / "fig_calls.log"))))
    assert results[0] == results[1], results
    assert results[0][0] == ("4", "4", "4", "0") and results[0][1] == 2, results


def test_convergence():
    raise unittest.SkipTest("not a discretisation: no numerical algorithm in this block")


def test_sim():
    if not RUN_SIM:
        raise unittest.SkipTest("compiled chain: pass --sim (Brian2, scipy, matplotlib and a C++ compiler)")
    if shutil.which("g++") is None and shutil.which("c++") is None:
        raise unittest.SkipTest("no C++ compiler")
    for mod in ("brian2", "scipy", "matplotlib"):
        try:
            __import__(mod)
        except ImportError:
            raise unittest.SkipTest("%s not importable" % mod)
    tmp = _TMP / "sim"
    folder = build_tree(tmp, real_programs=True)
    sets = make_sets(tmp / "sets.csv")
    env = base_env(tmp, folder, sets)
    t0 = time.time()
    r = run_sw(folder, env, REPLAY_TAG="sim1", LIMIT="2", N_SEEDS="2", NCPUS="2",
               SIMTIME="2", C_MAX="120", POST_NCPUS="2")
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr
    c = qsub_calls(tmp / "qsub.log")
    assert len(c) == 2, c
    camp = folder / "campaign_replay_sim1"
    renv = {k: v for k, v in os.environ.items()
            if not k.startswith(("PBS_", "BASH_FUNC_")) and k not in ("DRYRUN", "TMPDIR")}
    renv.update(v_vars(c[0]))
    renv["SKIP_CONDA"] = "1"
    rr = subprocess.run(["bash", c[0][-1]], env=renv, capture_output=True, text=True, timeout=1800)
    t1 = time.time()
    assert rr.returncode == 0, rr.stdout[-3000:] + rr.stderr[-2000:]
    assert last_line(rr.stdout).startswith("[replay] verify: 4 of 4"), last_line(rr.stdout)
    penv = {k: v for k, v in os.environ.items()
            if not k.startswith(("PBS_", "BASH_FUNC_")) and k not in ("DRYRUN", "TMPDIR")}
    penv.update(v_vars(c[1]))
    penv["SKIP_CONDA"] = "1"
    rp = subprocess.run(["bash", c[1][-1]], env=penv, capture_output=True, text=True, timeout=1800)
    t2 = time.time()
    assert rp.returncode == 0, rp.stdout[-4000:] + rp.stderr[-2000:]
    m = LAST_LINE.match(last_line(rp.stdout))
    assert m and m.groups()[:4] == ("4", "4", "4", "0"), last_line(rp.stdout)
    mea = sorted((camp / "mea").glob("sweep_replay_task*/topo_00000/mea_iter_*.npz"))
    assert len(mea) == 4, mea
    assert (camp / "mea" / "eap_library.npz").is_file()
    fig = Path(m.group(5))
    plan = R.read_plan(str(camp / R.PLAN_NAME))
    set_ids = [s["set_id"] for s in plan["sets"]]
    for sid in set_ids:
        for span in ("full", "zoom"):
            hits = list(fig.glob("figA_%s_%s.*" % (sid, span)))
            assert len(hits) == 1 and hits[0].stat().st_size > 0, (sid, span, sorted(p.name for p in fig.iterdir()))
    conds = sorted({s["condition"] for s in plan["sets"]})
    for cond in conds:
        assert list(fig.glob("figB_%s.*" % cond)), (cond, sorted(p.name for p in fig.iterdir()))
    stats = pd.read_csv(fig / "replay_ifr_stats.csv")
    assert len(stats) == 4, stats
    for p in mea:
        z = np.load(p)
        assert "det_t" in z.files and "det_ch" in z.files, z.files
    print("    [sim] replay %.0f s, post-processing %.0f s; set_ids %s; figures %s"
          % (t1 - t0, t2 - t1, set_ids, sorted(p.name for p in fig.iterdir())))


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
    failed = counts["FAIL"] + counts["ERROR"] + counts["TODO"]
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
