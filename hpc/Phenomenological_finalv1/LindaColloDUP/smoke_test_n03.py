"""Smoke test for campaign lcdup15 n03 -- Block 30 in specs/SPEC.md (D-046, D-047).

What is tested: apply_n03_x0_patch.py (the row of x0 of PARAM_BOUNDS goes from
(0.05, 0.5) to (0.01, 0.5); nothing else changes), the n03 settings of the
launcher (launch_LCDUP.sh: tag, freeze list with EC50_ampa=6.4 and
EC50_nmda=3.87, RANGES=n03 with the x0 row, the receptor-rule check,
QUEUES_SPEC, PILOT) and of the worker (submit_LCDUP.sh: RANGES=n03), the n03
checks of smoke_test_freeze.py, and that nothing else changed: with n02's
settings given explicitly, the launcher prints and submits what the launcher
of PRE_COMMIT did.

The test builds, under a temporary directory, a scratch copy laid out as the
clone: the root pipeline files of hpc/Phenomenological_finalv1/ next to
copies of this folder's package files, each with the 7 pipeline files copied
in (APPLY_LCDUP.txt step 0):
    n02/   after apply_freeze_patch.py, apply_box_patch.py, apply_n02_ranges_patch.py
    n03/   the same, then apply_n03_x0_patch.py
    old/   n02/ with launch_LCDUP.sh and submit_LCDUP.sh as they were at PRE_COMMIT
and a mock scan tree for the seed guard and a stub qsub. Nothing is written
into the repository.

Checks, from the strongest oracle to the weakest
    test_known_answer   the embedded fixture (--self-test and patch_text: one
                        line differs, one marker, idempotent); on the scratch
                        copy every statement of "After the patch" by importing
                        the module in a subprocess, every other row and
                        LOG_PARAMS equal to the n02 copy's, exactly one line
                        differs
    test_reference      2,000 draws of sample_theta (seed SEED) mapped by
                        theta_to_natural: x0 inside [0.01, 0.5], the median of
                        ln x0 within 4 W / (2 sqrt(2000)) of the box midpoint
                        in ln, the fraction below 0.05 within 4 binomial
                        standard errors of ln 5 / ln 50; the freeze list
                        leaves the 13 free axes and holds EC50_ampa and
                        EC50_nmda at 6.4 and 3.87 (the registry nominals are
                        8.6 and 3.0); smoke_test_freeze.py passes with 0
                        failed on n03; the task counts of the dry run equal
                        the ones computed here from the sizing formula
    test_no_other_change  on the n02 folder, this launcher with n02's
                        settings against the launcher of PRE_COMMIT with its
                        defaults: the same dry run line for line (launch id,
                        seeds and folder masked; the one new line
                        "async release" removed) and the same qsub arguments;
                        skipped without git or without PRE_COMMIT
    test_convergence    not a discretisation (skip)
    test_invariants     idempotence on the file; pure ASCII and zero CR bytes
                        in the block's .py and .sh files; bash -n on both
                        scripts
    test_contract       launcher (stub qsub, mock scan tree): the default dry
                        run on n03; an n02 folder with the default RANGES and
                        an n03 folder with RANGES=n02 exit 2; the receptor
                        rule (missing: exit 4 for n03, accepted for n02;
                        twice: exit 4); PILOT=1, PILOT=2, QUEUES_SPEC; a
                        launch writes the provenance lines; worker: RANGES
                        n03 on an n02 copy exits 2, on an n03 copy it passes
                        the check
    test_determinism    two fresh copies patched give byte-identical files
    test_edge_cases     launcher and worker refuse (exit 2) a duplicated x0
                        row and a marker without its box; the patch refuses a
                        hand-edited copy and writes nothing
    test_sim            only with --sim (brian2, compiled, about a minute):
                        the real worker on a tiny network (2 runs of 2 s,
                        120 um) with n03's freeze list: EC50_ampa 6.4 and
                        EC50_nmda 3.87 in every run's parameter vector and
                        theta, x0 inside its box, the record key
                        async_receptor_scheme = ruleA-v1-2026-12-22, no NaN

Run (inside hpc/Phenomenological_finalv1/LindaColloDUP/ of a clone; numpy and
brian2 for the import of HPC_main_sweep; bash, sed, awk, grep; git for
test_no_other_change)
    python3 smoke_test_n03.py            # about 20 s
    python3 smoke_test_n03.py --sim      # also test_sim
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.
    python3 -m pytest smoke_test_n03.py -q
        The same checks through pytest (test_sim skipped).

Keep this file pure ASCII so it survives transfer to the cluster.
"""
from __future__ import annotations

import difflib
import glob
import importlib.metadata
import importlib.util
import json
import math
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
from numpy.testing import assert_array_equal

HERE = Path(__file__).resolve().parent            # .../LindaColloDUP (package files)
ROOT = HERE.parent                                # .../hpc/Phenomenological_finalv1 (root pipeline)
sys.path.insert(0, str(HERE))
import apply_n03_x0_patch as P                    # noqa: E402  the code under test
import smoke_test_freeze as F                     # noqa: E402  CAMPAIGN_FREEZE, N02_FREEZE, EXPECTED_FREE

SEED = 12345            # the 2,000 reference draws of sample_theta
N_DRAWS = 2000
REPORT_PACKAGES = ("numpy", "brian2")
PRE_COMMIT = "5e7cc07"  # main before Block 30: the launcher and worker of campaign n02
PKG_DIR = "hpc/Phenomenological_finalv1/LindaColloDUP"

PIPELINE = ("HPC_main_sweep.py", "HPC_single_run.py", "ASD_fun_BD_cpp.py", "aggregate_sweep.py",
            "burst_metrics.py", "burst_plots.py", "synapse_pdist.csv")
SCRIPTS = ("launch_LCDUP.sh", "submit_LCDUP.sh")
BLOCK_FILES = ("apply_n03_x0_patch.py", "smoke_test_n03.py", "smoke_test_freeze.py",
               "smoke_test_n02_ranges.py", *SCRIPTS)
N03_TAG = "lcdup15_rho1300_neur_n03"
N03_FREEZE = "Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa=6.4,EC50_nmda=3.87,alpha_syn,O_G,Omega_G"
N03_FREEZE_ENC = "Cm:I_inj:VA@-48:DeltaA:VR@-58.2:EC50_ampa@6.4:EC50_nmda@3.87:alpha_syn:O_G:Omega_G"
N03_LINE = ("ranges         : Sigma [1, 15] mV (linear); tauA [3, 20000] ms; Omega_d [0.02, 4.5] 1/s; "
            "g_nmda [0.01, 30] nS; delta_gA [0.005, 30] nS; x0 [0.01, 0.5] (RANGES=n03)")
N02_LINE = ("ranges         : Sigma [1, 15] mV (linear); tauA [3, 20000] ms; Omega_d [0.02, 4.5] 1/s; "
            "g_nmda [0.01, 30] nS; delta_gA [0.005, 30] nS (RANGES=n02)")
SCHEME = "ruleA-v1-2026-12-22"
SCHEME_LINE = "ASYNC_RECEPTOR_SCHEME = '%s'" % SCHEME
ASYNC_LINE = "async release  : " + SCHEME
N02_SETTINGS = dict(RANGES="n02", CAMPAIGN_TAG="lcdup15_rho1300_neur_n02",
                    QUEUES_SPEC="intel:48:7", FREEZE=F.N02_FREEZE)
DEFAULT_QUEUES = (("cfd", 192, 1), ("intel", 48, 10), ("cpu", 48, 5))
PILOT_QUEUES = (("intel", 48, 5),)
LAUNCH_KEYS = ("RANGES", "SIGMA_FLOOR", "CAMPAIGN_TAG", "QUEUES_SPEC", "FREEZE", "PILOT",
               "N_TOPOLOGIES_WORKER", "TARGET", "HEADROOM_PCT", "WALLTIME", "K_PARAMS")
_STATE = {}
_ARGS = {"sim": False}


# --------------------------------------------------------------- helpers ---

def _run(cmd, cwd, env=None, timeout=600):
    return subprocess.run(cmd, cwd=str(cwd), env=env, capture_output=True, text=True,
                          timeout=timeout)


def _copy_package(dst):
    """Copy this folder's package files (no pipeline copies, campaigns or backups) to dst,
    then the 7 pipeline files from the root folder (APPLY_LCDUP.txt step 0)."""
    skip = shutil.ignore_patterns("__pycache__", "campaign_*", "artifacts", "*.bak-*",
                                  "*.crlf_bak", *PIPELINE)
    shutil.copytree(HERE, dst, ignore=skip)
    for name in PIPELINE:
        shutil.copy2(ROOT / name, dst / name)


def _clone(src, dst):
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("campaign_*", "artifacts", "__pycache__"))
    return dst


def _patch(folder, script, *args):
    r = _run([sys.executable, script, *args], folder)
    assert r.returncode == 0, f"{script} {args} in {folder}: exit {r.returncode}\n{r.stdout}{r.stderr}"
    return r.stdout


def scratch():
    """Build (once) the scratch layout described in the module docstring."""
    if _STATE:
        return _STATE
    tmp = Path(tempfile.mkdtemp(prefix="n03_smoke_"))
    top = tmp / "Phenomenological_finalv1"
    top.mkdir()
    for f in ROOT.iterdir():                       # the root pipeline, as in the clone
        if f.is_file() and (f.suffix in (".py", ".csv")):
            shutil.copy2(f, top / f.name)
    n02 = top / "n02"
    _copy_package(n02)
    _patch(n02, "apply_freeze_patch.py")
    _patch(n02, "apply_box_patch.py")
    _patch(n02, "apply_n02_ranges_patch.py")
    n03 = top / "n03"
    _clone(n02, n03)
    for b in n03.glob("*.bak-*"):
        b.unlink()
    out_check = _patch(n03, "apply_n03_x0_patch.py", "--check")
    out_patch = _patch(n03, "apply_n03_x0_patch.py")
    tree = tmp / "ANN"                             # mock scan tree (Block 7)
    job = tree / "OtherFolder" / "campaign_other" / "sweep_x_task0"
    job.mkdir(parents=True)
    (job / "job_args.json").write_text(json.dumps({"_resolved_seed_master": 4242}))
    stub = tmp / "bin"
    stub.mkdir()
    (stub / "qsub").write_text('#!/bin/sh\nprintf \'%s\\n\' "$*" >> "$QSUB_LOG"\necho "$$.stub"\n')
    os.chmod(stub / "qsub", 0o755)
    _STATE.update(tmp=tmp, top=top, n02=n02, n03=n03, tree=tree, stub=stub,
                  out_check=out_check, out_patch=out_patch)
    return _STATE


def launcher(folder, script=None, **extra):
    """Run launch_LCDUP.sh of folder (the launcher's own defaults unless given in extra)
    with the stub qsub and the mock scan tree. The qsub calls go to <folder>/qsub.log."""
    s = scratch()
    env = dict(os.environ)
    for k in LAUNCH_KEYS:
        env.pop(k, None)
    env.update(PATH=str(s["stub"]) + os.pathsep + env.get("PATH", "/usr/bin:/bin"),
               SEED_SCAN_TREE=str(s["tree"]), SIZING_CONFIRMED="1", REFRACTORY_CLAMP="yes",
               DRYRUN="1", QSUB_LOG=str(Path(folder) / "qsub.log"))
    env.update({k: str(v) for k, v in extra.items()})
    return _run(["bash", str(Path(folder) / (script or "launch_LCDUP.sh"))], folder, env=env)


def worker(folder, **extra):
    """Run submit_LCDUP.sh of folder outside PBS, with no conda and no module."""
    env = dict(PATH="/usr/bin:/bin", HOME=str(folder), LC_ALL="C", NODETAG="t",
               FREEZE_ENC="Cm", REPO_DIR=str(folder), CAMPAIGN_TAG="worker_smoke")
    env.update({k: str(v) for k, v in extra.items()})
    return _run(["bash", str(Path(folder) / "submit_LCDUP.sh")], folder, env=env, timeout=60)


def worker_stubbed(folder, **extra):
    """Run submit_LCDUP.sh of folder to its end, as T9 of smoke_test_freeze.py does: module
    and conda are stub shell functions, conda's activate points CONDA_PREFIX at a stub
    environment whose python logs its arguments. Returns (process, the logged calls)."""
    s = scratch()
    t = Path(tempfile.mkdtemp(prefix="wstub_", dir=str(s["tmp"])))
    base = t / "condabase"
    (base / "etc" / "profile.d").mkdir(parents=True)
    (base / "etc" / "profile.d" / "conda.sh").write_text(
        'conda() { if [ "${1:-}" = activate ]; then export CONDA_PREFIX="$STUB_BASE/envs/stub"; fi; return 0; }\n'
        'module() { return 0; }\n')
    envbin = base / "envs" / "stub" / "bin"
    envbin.mkdir(parents=True)
    (envbin / "python").write_text('#!/bin/sh\nprintf \'%s\\n\' "$*" >> "$STUB_LOG"\nexit 0\n')
    os.chmod(envbin / "python", 0o755)
    log = t / "calls.log"
    funcs = ('conda() { if [ "${1:-}" = info ]; then printf \'%s\\n\' "$STUB_BASE"; fi; return 0; }\n'
             'module() { return 0; }\n'
             'export -f conda module\n'
             'exec "$BASH" "$1"\n')
    env = dict(PATH=os.environ.get("PATH", "/usr/bin:/bin"), HOME=str(t), LC_ALL="C",
               STUB_LOG=str(log), STUB_BASE=str(base), NODETAG="eq", PBS_ARRAY_INDEX="0",
               REPO_DIR=str(folder), PBS_O_WORKDIR=str(folder), PBS_NCPUS="2", SEED_BASE="1000",
               CAMPAIGN_TAG="eq_worker",
               FREEZE_ENC=F.N02_FREEZE.replace(",", ":").replace("=", "@"))
    env.update({k: str(v) for k, v in extra.items()})
    r = _run(["bash", "-c", funcs, "w", str(Path(folder) / "submit_LCDUP.sh")], folder, env=env,
             timeout=180)
    calls = log.read_text().splitlines() if log.exists() else []
    return r, [c.replace(str(t), "<STUB>") for c in calls], str(t)


def import_registry(folder, freeze):
    """Registry of the HPC_main_sweep.py of folder, in a fresh interpreter: names, bounds,
    LOG_PARAMS, PARAM_BOUNDS_THETA, the nominal values before and after the freeze list,
    the free axes, and N_DRAWS draws of sample_theta (default_rng(SEED)) with their
    theta_to_natural images."""
    code = ("import json, sys; sys.path.insert(0, %r); import numpy as np\n"
            "import HPC_main_sweep as S\n"
            "nom0 = [float(x) for x in S.NOMINAL_PARAMS]\n"
            "g = S.resolve_sweep_group('neuron_synapse')\n"
            "act = S._apply_freeze(%r, g)\n"
            "rng = np.random.default_rng(%d)\n"
            "th = np.array([S.sample_theta(rng) for _ in range(%d)])\n"
            "nat = np.array([S.theta_to_natural(t) for t in th])\n"
            "print(json.dumps(dict(names=list(S.PARAM_NAMES), bounds=S.PARAM_BOUNDS.tolist(),"
            " log=sorted(int(k) for k in S.LOG_PARAMS), theta=S.PARAM_BOUNDS_THETA.tolist(),"
            " nom0=nom0, nom=[float(x) for x in S.NOMINAL_PARAMS],"
            " free=[S.PARAM_NAMES[i] for i in act], th=th.tolist(), nat=nat.tolist())))"
            % (str(folder), freeze, SEED, N_DRAWS))
    r = _run([sys.executable, "-c", code], folder)
    assert r.returncode == 0, f"import of {folder}/HPC_main_sweep.py failed:\n{r.stderr[-2000:]}"
    out = json.loads(r.stdout.strip().splitlines()[-1])
    for k in ("bounds", "theta", "th", "nat", "nom0", "nom"):
        out[k] = np.array(out[k], dtype=np.float64)
    return out


def registries():
    s = scratch()
    if "reg" not in s:
        s["reg"] = (import_registry(s["n03"], N03_FREEZE), import_registry(s["n02"], F.N02_FREEZE))
    return s["reg"]


def expected_tasks(queues, target, headroom, n_topo, k=1):
    """The launcher's sizing, written out independently: the target is split over the
    queues by cores at once (integer division), and each queue gets the smallest number
    of tasks whose yield covers its share times the headroom."""
    total = sum(nc * conc for _n, nc, conc in queues)
    out = []
    for name, nc, conc in queues:
        share = target * nc * conc // total
        per_task = n_topo * nc * k
        need = share * headroom // 100
        out.append((name, max(1, -(-need // per_task)), share))
    return out


def _git_show(name):
    """Text of a package file at PRE_COMMIT, or None without git or without the commit."""
    try:
        r = subprocess.run(["git", "-C", str(HERE), "show", "%s:%s/%s" % (PRE_COMMIT, PKG_DIR, name)],
                           capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return None
    return r.stdout if r.returncode == 0 and r.stdout else None


def _mask(text, folder):
    """Remove what differs between two launches by construction: the folder, the launch
    id and the allocated seeds."""
    t = text.replace(str(folder), "<DIR>")
    t = re.sub(r"\d{8}T\d{6}Z-[0-9a-f]{8}", "<LAUNCH>", t)
    t = re.sub(r"SEED_BASE=\d+", "SEED_BASE=<S>", t)
    t = re.sub(r"seeds \d+-\d+", "seeds <S>-<S>", t)
    t = re.sub(r"Seed range     : \[\d+, \d+\)", "Seed range     : <S>", t)
    t = re.sub(r"allocated \[\d+, \d+\)", "allocated <S>", t)
    t = re.sub(r"\b\d+\.stub\b", "<JOB>", t)
    t = re.sub(r": line \d+: ", ": line <N>: ", t)      # bash names the script's line in its errors
    return t


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    r = _run([sys.executable, str(HERE / "apply_n03_x0_patch.py"), "--self-test"], HERE)
    assert r.returncode == 0 and r.stdout.rstrip().endswith("SELF-TEST: PASS"), r.stdout[-3000:]
    new, status, problems = P.patch_text(P._FIXTURE)
    assert status == "patched" and not problems and new.count(P.MARK) == 1
    assert len(new.split("\n")) == len(P._FIXTURE.split("\n"))
    assert P.patch_text(new) == (new, "already", [])

    s = scratch()
    assert "CHECK OK" in s["out_check"] and "PATCHED" in s["out_patch"], s["out_patch"]
    pat, ref = registries()
    b, t = pat["bounds"], pat["theta"]
    # exact equality: both sides come from the same decimal literals parsed to float64,
    # and the theta bounds from np.log of the same float64 values
    assert pat["names"][17] == "x0" and pat["names"] == ref["names"]
    assert_array_equal(b[17], [0.01, 0.5])
    assert_array_equal(ref["bounds"][17], [0.05, 0.5])
    others = [i for i in range(b.shape[0]) if i != 17]
    assert_array_equal(b[others], ref["bounds"][others])
    assert 17 in pat["log"] and pat["log"] == ref["log"], (pat["log"], ref["log"])
    assert_array_equal(t[17], np.log([0.01, 0.5]))
    assert_array_equal(t[others], ref["theta"][others])
    nat = pat["nat"]
    # 1e-12 relative slack: exp(log(x)) roundoff at a bound, nothing more
    slack = 1e-12 * np.maximum(1.0, np.abs(b).max(axis=1))
    assert np.all(nat >= b[:, 0] - slack) and np.all(nat <= b[:, 1] + slack), "draw outside PARAM_BOUNDS"
    old = (s["n02"] / "HPC_main_sweep.py").read_text().split("\n")
    cur = (s["n03"] / "HPC_main_sweep.py").read_text().split("\n")
    assert len(cur) == len(old)
    changed = [(a, c) for a, c in zip(old, cur) if a != c]
    assert len(changed) == 1 and "# 17 x0" in changed[0][0] and changed[0][1].endswith(P.MARK), changed
    assert changed[0][1] == changed[0][0].replace("(0.05,", "(0.01,") + "  " + P.MARK, changed


def test_reference():
    pat, ref = registries()
    free = pat["free"]
    assert set(free) == F.EXPECTED_FREE and len(free) == 13, free
    names = pat["names"]
    ka, kn = names.index("EC50_ampa"), names.index("EC50_nmda")
    # the registry nominals, then the values the freeze list holds them at (D-046)
    assert (pat["nom0"][ka], pat["nom0"][kn]) == (8.6, 3.0), (pat["nom0"][ka], pat["nom0"][kn])
    assert (pat["nom"][ka], pat["nom"][kn]) == (6.4, 3.87), (pat["nom"][ka], pat["nom"][kn])
    assert (ref["nom"][ka], ref["nom"][kn]) == (8.6, 3.0), "n02's list keeps the nominals"
    untouched = [i for i in range(len(names)) if i not in (ka, kn)]
    assert_array_equal(pat["nom"][untouched], pat["nom0"][untouched])   # VA, VR equal their nominals
    assert_array_equal(pat["nom0"], ref["nom0"])
    lo_a, hi_a = pat["bounds"][ka]
    lo_n, hi_n = pat["bounds"][kn]
    assert lo_a <= 6.4 <= hi_a and lo_n <= 3.87 <= hi_n, "a held value outside its registry box"

    r = _run([sys.executable, "smoke_test_freeze.py"], scratch()["n03"])
    lines = r.stdout.strip().splitlines()
    last = next((ln for ln in reversed(lines) if ln.startswith("RESULT:")), "")
    assert r.returncode == 0 and re.match(r"RESULT: (\d+) passed, 0 failed$", last), \
        r.stdout[-3000:] + r.stderr[-2000:]
    print(f"    smoke_test_freeze.py on n03: {last}")
    r = _run([sys.executable, "smoke_test_freeze.py", "--ranges", "n02"], scratch()["n03"])
    assert r.returncode == 1, "smoke_test_freeze.py --ranges n02 must fail on an n03 copy"

    # the reference draws of x0: every sub-oracle is evaluated and reported, then asserted
    x = pat["nat"][:, 17]
    bad, out = [], []
    if not (x.min() >= 0.01 * (1 - 1e-12) and x.max() <= 0.5 * (1 + 1e-12)):
        bad.append(f"x0 outside [0.01, 0.5]: [{x.min()}, {x.max()}]")
    # log-uniform: ln x0 uniform on a width W = ln 50; the sample median of N_DRAWS draws
    # has standard error W / (2 sqrt(N_DRAWS)) (density 1/W at the median). 4 SE = 0.175.
    w = math.log(0.5 / 0.01)
    tol = 4.0 * w / (2.0 * math.sqrt(N_DRAWS))
    med, mid = float(np.median(np.log(x))), 0.5 * (math.log(0.01) + math.log(0.5))
    out.append(f"x0 median ln - midpoint {med - mid:+.4f} (+- {tol:.3f})")
    if abs(med - mid) > tol:
        bad.append(f"x0: median ln {med:.4f}, midpoint {mid:.4f}, difference {med - mid:+.4f} > {tol:.3f}")
    # P(x0 < 0.05) = ln 5 / ln 50 = 0.4114 for a log-uniform draw on [0.01, 0.5]; binomial
    # SE sqrt(p (1 - p) / N_DRAWS) = 0.011, 4 SE = 0.044. The registry's box gives 0.
    p = math.log(5.0) / math.log(50.0)
    tol_p = 4.0 * math.sqrt(p * (1.0 - p) / N_DRAWS)
    frac = float(np.mean(x < 0.05))
    out.append(f"P(x0<0.05) {frac:.4f} ({p:.4f} +- {tol_p:.3f})")
    if abs(frac - p) > tol_p:
        bad.append(f"fraction x0 < 0.05 = {frac:.4f}, expected {p:.4f} +- {tol_p:.3f}")
    if float(np.mean(ref["nat"][:, 17] < 0.05)) != 0.0:
        bad.append("the n02 copy draws x0 below 0.05")
    print("    " + "; ".join(out))
    assert not bad, " | ".join(bad)

    # sizing: the dry run's task counts against the formula written out in expected_tasks
    for label, extra, queues, target, headroom, n_topo in (
            ("default", {}, DEFAULT_QUEUES, 1000000, 200, 32),
            ("pilot", {"PILOT": 1}, PILOT_QUEUES, 960, 100, 4)):
        r = launcher(scratch()["n03"], **extra)
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
        want = expected_tasks(queues, target, headroom, n_topo)
        for (name, ntasks, share), (_q, nc, conc) in zip(want, queues):
            line = "  %-6s : %4d tasks  (<=%2d at once, %3dc)" % (name, ntasks, conc, nc)
            assert line in r.stdout and f"~{share} target sims" in r.stdout, \
                f"{label}: dry run lacks {line!r} or the share {share}\n{r.stdout[-1500:]}"
            jline = "-J 0-%d%%%d" % (ntasks - 1, conc)
            assert jline in r.stdout, f"{label}: dry run lacks {jline!r}"
        print(f"    {label}: " + ", ".join(f"{n} {t} tasks" for n, t, _s in want))
    assert [t for _n, t, _s in expected_tasks(DEFAULT_QUEUES, 1000000, 200, 32)] == [69, 686, 343]
    assert [t for _n, t, _s in expected_tasks(PILOT_QUEUES, 960, 100, 4)] == [5]


def test_no_other_change():
    old_l, old_w = _git_show("launch_LCDUP.sh"), _git_show("submit_LCDUP.sh")
    if old_l is None or old_w is None:
        raise unittest.SkipTest("git or commit %s not available: the launcher of campaign n02 "
                                "cannot be read" % PRE_COMMIT)
    s = scratch()
    old, new = s["top"] / "old", s["top"] / "eqnew"
    for d in (old, new):
        _clone(s["n02"], d)
    (old / "launch_LCDUP.sh").write_text(old_l)
    (old / "submit_LCDUP.sh").write_text(old_w)
    # dry run: the old launcher with its own defaults, the new one with n02's settings
    r_old = launcher(old)
    r_new = launcher(new, **N02_SETTINGS)
    assert r_old.returncode == 0 and r_new.returncode == 0, \
        (r_old.returncode, r_new.returncode, r_old.stderr[-800:], r_new.stderr[-800:])
    a = _mask(r_old.stdout, old).splitlines()
    b_all = _mask(r_new.stdout, new).splitlines()
    extra = [ln for ln in b_all if ln.startswith("async release  : ")]
    b = [ln for ln in b_all if not ln.startswith("async release  : ")]
    assert extra == [ASYNC_LINE], extra
    assert a == b, "dry run differs:\n" + "\n".join(difflib.unified_diff(a, b, "PRE_COMMIT", "now", lineterm=""))
    assert _mask(r_old.stderr, old) == _mask(r_new.stderr, new), "the seed guard's messages differ"
    # a launch with the stub qsub: the same submissions
    tag = "eq_launch"
    for d, extra_env in ((old, {}), (new, dict(N02_SETTINGS))):
        extra_env.update(DRYRUN=0, CAMPAIGN_TAG=tag)
        r = launcher(d, **extra_env)
        assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    q_old = _mask((old / "qsub.log").read_text(), old).splitlines()
    q_new = _mask((new / "qsub.log").read_text(), new).splitlines()
    assert len(q_old) == 1 and q_old == q_new, \
        "qsub arguments differ:\n" + "\n".join(difflib.unified_diff(q_old, q_new, lineterm=""))
    # the worker, run to its end with a stub environment: the same banner and the same
    # two calls of HPC_main_sweep.py (the sweep and the manifest rebuild), with RANGES=n02
    # and without RANGES (a hand submission)
    n_calls = 0
    for extra_env in ({"RANGES": "n02"}, {}):
        (w_old, c_old, t_old), (w_new, c_new, t_new) = worker_stubbed(old, **extra_env), \
            worker_stubbed(new, **extra_env)
        assert w_old.returncode == 0 and w_new.returncode == 0, \
            f"worker {extra_env}: {w_old.returncode} vs {w_new.returncode}\n{w_old.stderr}\n{w_new.stderr}"
        o_old = _mask((w_old.stdout + w_old.stderr).replace(t_old, "<STUB>"), old).splitlines()
        o_new = _mask((w_new.stdout + w_new.stderr).replace(t_new, "<STUB>"), new).splitlines()
        assert o_old == o_new, f"worker {extra_env}, output differs:\n" + "\n".join(
            difflib.unified_diff(o_old, o_new, "PRE_COMMIT", "now", lineterm=""))
        k_old = [c.replace(str(old), "<DIR>") for c in c_old]
        k_new = [c.replace(str(new), "<DIR>") for c in c_new]
        sweeps = [c for c in k_new if c.startswith("<DIR>/HPC_main_sweep.py")]
        assert k_old == k_new and len(sweeps) == 2 and ("--freeze " + F.N02_FREEZE + " ") in sweeps[0], \
            f"worker {extra_env}, python calls differ:\n{k_old}\n{k_new}"
        n_calls += len(sweeps)
    # a mismatch is refused in the same words (no conda needed: the check comes first)
    w_old, w_new = worker(old, RANGES="n01"), worker(new, RANGES="n01")
    assert w_old.returncode == w_new.returncode == 2 and \
        _mask(w_old.stdout + w_old.stderr, old) == _mask(w_new.stdout + w_new.stderr, new), \
        f"worker RANGES=n01: {w_old.returncode} vs {w_new.returncode}\n{w_old.stderr}\n{w_new.stderr}"
    print("    dry run: %d lines equal, plus the line 'async release'; qsub arguments equal; "
          "worker: banner and %d python calls equal (RANGES n02 and unset), RANGES=n01 refused "
          "in the same words" % (len(a), n_calls))


def test_convergence():
    raise unittest.SkipTest("not a discretisation: text patch and shell guards")


def test_invariants():
    s = scratch()
    before = (s["n03"] / "HPC_main_sweep.py").read_bytes()
    out = _patch(s["n03"], "apply_n03_x0_patch.py")
    assert out.startswith("ALREADY PATCHED"), out
    assert (s["n03"] / "HPC_main_sweep.py").read_bytes() == before
    assert len(list(s["n03"].glob("HPC_main_sweep.py.bak-n03x0-*"))) == 1
    for name in BLOCK_FILES:
        raw = (HERE / name).read_bytes()
        assert all(c < 128 for c in raw), f"{name}: non-ASCII byte"
        assert b"\r" not in raw, f"{name}: CR byte"
    for name in SCRIPTS:
        r = _run(["bash", "-n", str(HERE / name)], HERE)
        assert r.returncode == 0, f"bash -n {name}: {r.stderr}"
    # the freeze list is written once in each of the three places that must agree
    txt = (HERE / "launch_LCDUP.sh").read_text()
    assert ('FREEZE="${FREEZE:-%s}"' % N03_FREEZE) in txt and F.CAMPAIGN_FREEZE == N03_FREEZE
    assert N03_FREEZE.replace(",", ":").replace("=", "@") == N03_FREEZE_ENC


def test_contract():
    s = scratch()
    r = launcher(s["n03"])
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    for want in (N03_LINE, "LindaColloDUP campaign : " + N03_TAG, "freeze         : " + N03_FREEZE,
                 ASYNC_LINE, "-q cfd -l select=1:ncpus=192,walltime=24:00:00",
                 "-q intel -l select=1:ncpus=48,walltime=24:00:00",
                 "-q cpu -l select=1:ncpus=48,walltime=24:00:00",
                 "FREEZE_ENC=" + N03_FREEZE_ENC + ",", ",RANGES=n03,", ",CAMPAIGN_TAG=" + N03_TAG + ",",
                 "sizing         : N_TOPOLOGIES=32  k=1  walltime 24:00:00",
                 "target         : 1000000 sims  (headroom 200%)", "[dry run] nothing submitted."):
        assert want in r.stdout, f"dry run lacks {want!r}"
    assert r.stdout.count(",RANGES=n03,") == 3 and "pilot          :" not in r.stdout
    # the x0 row decides between n02 and n03
    r = launcher(s["n02"])
    assert r.returncode == 2 and "apply_n03_x0_patch.py" in r.stderr and "x0 [0.05, 0.5]" in r.stderr, \
        f"n02 copy, default RANGES: exit {r.returncode}\n{r.stderr}"
    r = launcher(s["n03"], RANGES="n02")
    assert r.returncode == 2 and "x0 [0.01, 0.5]" in r.stderr and "RANGES=n03" in r.stderr, \
        f"n03 copy, RANGES=n02: exit {r.returncode}\n{r.stderr}"
    r = launcher(s["n02"], **N02_SETTINGS)
    assert r.returncode == 0 and N02_LINE in r.stdout and "x0" not in r.stdout.split("ranges         :")[1].split("\n")[0], \
        f"n02 copy, n02 settings: exit {r.returncode}\n{r.stderr}"
    r = launcher(s["n03"], RANGES="abc")
    assert r.returncode == 2 and "RANGES=abc" in r.stderr, f"RANGES=abc: exit {r.returncode}"
    # the receptor rule
    norule = _variant("norule", "ASD_fun_BD_cpp.py", SCHEME_LINE, "ASYNC_RECEPTOR_SCHEME_OFF = '%s'" % SCHEME)
    r = launcher(norule)
    assert r.returncode == 4 and "rule A" in r.stderr and "none (library without" in r.stderr, \
        f"no scheme line, n03: exit {r.returncode}\n{r.stderr}"
    otherrule = _variant("otherrule", "ASD_fun_BD_cpp.py", SCHEME_LINE, "ASYNC_RECEPTOR_SCHEME = 'ruleB-v0'")
    r = launcher(otherrule)
    assert r.returncode == 4 and "ruleB-v0" in r.stderr, f"another scheme, n03: exit {r.returncode}\n{r.stderr}"
    tworules = _variant("tworules", "ASD_fun_BD_cpp.py", SCHEME_LINE, SCHEME_LINE + "\n" + SCHEME_LINE)
    r = launcher(tworules)
    assert r.returncode == 4 and "2 ASYNC_RECEPTOR_SCHEME lines" in r.stderr, r.stderr
    norule02 = _variant("norule02", "ASD_fun_BD_cpp.py", SCHEME_LINE,
                        "ASYNC_RECEPTOR_SCHEME_OFF = '%s'" % SCHEME, base="n02")
    r = launcher(norule02, **N02_SETTINGS)
    assert r.returncode == 0 and "async release  : none (library without ASYNC_RECEPTOR_SCHEME)" in r.stdout, \
        f"no scheme line, n02 settings: exit {r.returncode}\n{r.stderr}"
    # the pilot
    r = launcher(s["n03"], PILOT=1)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    for want in ("LindaColloDUP campaign : " + N03_TAG + "_pilot", "pilot          : yes",
                 "-q intel -l select=1:ncpus=48,walltime=08:00:00", "-J 0-4%5",
                 ",CAMPAIGN_TAG=" + N03_TAG + "_pilot,", ",N_TOPOLOGIES=4,",
                 "sizing         : N_TOPOLOGIES=4  k=1  walltime 08:00:00",
                 "target         : 960 sims  (headroom 100%)", N03_LINE, ASYNC_LINE,
                 "FREEZE_ENC=" + N03_FREEZE_ENC + ","):
        assert want in r.stdout, f"pilot dry run lacks {want!r}"
    assert "-q cfd" not in r.stdout and "-q cpu" not in r.stdout
    r = launcher(s["n03"], PILOT=1, QUEUES_SPEC="cfd:192:1", N_TOPOLOGIES_WORKER=5)
    assert r.returncode == 0 and "-q cfd -l select=1:ncpus=192,walltime=08:00:00" in r.stdout \
        and ",N_TOPOLOGIES=5," in r.stdout and "cfd    :    1 tasks" in r.stdout, \
        f"pilot on the cfd node: exit {r.returncode}\n{r.stdout[-1500:]}{r.stderr}"
    r = launcher(s["n03"], PILOT=2)
    assert r.returncode == 4 and "PILOT=2" in r.stderr, f"PILOT=2: exit {r.returncode}"
    # QUEUES_SPEC
    r = launcher(s["n03"], QUEUES_SPEC="intel:48:7")
    assert r.returncode == 0 and "-J 0-1302%7" in r.stdout and r.stdout.count(",RANGES=n03,") == 1
    for badq in ("intel:48", "intel:0:7", "intel:48:7 cpu", "in tel:48:7", "intel:48:x", "   "):
        r = launcher(s["n03"], QUEUES_SPEC=badq)
        assert r.returncode == 4 and "QUEUES_SPEC" in r.stderr, f"QUEUES_SPEC={badq!r}: exit {r.returncode}"
    # amendment 1: a queue named twice is refused (both arrays would write sweep_cpu_task<k>)
    r = launcher(s["n03"], QUEUES_SPEC="cpu:48:5 cpu:24:4")
    assert r.returncode == 4 and "'cpu' twice" in r.stderr, f"queue twice: exit {r.returncode}\n{r.stderr}"
    r = launcher(s["n03"], QUEUES_SPEC="cfd:192:1 intel:48:10 cfd:192:1")
    assert r.returncode == 4 and "'cfd' twice" in r.stderr, f"queue twice: exit {r.returncode}\n{r.stderr}"
    # amendment 1: any blank separates the items, a line break included; nothing is dropped
    ref = launcher(s["n03"]).stdout
    r = launcher(s["n03"], QUEUES_SPEC="cfd:192:1\nintel:48:10\tcpu:48:5\n")
    assert r.returncode == 0 and _mask(r.stdout, s["n03"]) == _mask(ref, s["n03"]), \
        "a list on three lines is not read as the default list:\n" + r.stdout[-800:] + r.stderr
    # an empty value is the default, as for the launcher's other settings
    r = launcher(s["n03"], QUEUES_SPEC="")
    assert r.returncode == 0 and _mask(r.stdout, s["n03"]) == _mask(ref, s["n03"]), r.stderr
    # a launch with the stub qsub: provenance and submissions
    tag = "n03_smoke_launch"
    r = launcher(s["n03"], DRYRUN=0, CAMPAIGN_TAG=tag)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    prov = list((s["n03"] / f"campaign_{tag}").glob("PROVENANCE_*.txt"))
    assert len(prov) == 1, prov
    ptxt = prov[0].read_text()
    for want in (N03_LINE, ASYNC_LINE, "freeze         : " + N03_FREEZE, "pilot          : 0",
                 "queues         : cfd:192:1 intel:48:10 cpu:48:5"):
        assert want in ptxt, f"provenance lacks {want!r}"
    qlog = (s["n03"] / "qsub.log").read_text().splitlines()
    assert len(qlog) == 3 and [ln.split()[1] for ln in qlog] == ["cfd", "intel", "cpu"], qlog
    assert all("FREEZE_ENC=" + N03_FREEZE_ENC + "," in ln and ",RANGES=n03," in ln for ln in qlog)
    assert "-J 0-68%1" in qlog[0] and "-J 0-685%10" in qlog[1] and "-J 0-342%5" in qlog[2], qlog
    bases = [int(re.search(r"SEED_BASE=(\d+)", ln).group(1)) for ln in qlog]
    assert bases[1] - bases[0] == 100000 and bases[2] - bases[1] == 100000, bases
    # the worker: the same check when RANGES is forwarded
    r = worker(s["n02"], RANGES="n03")
    assert r.returncode == 2 and "apply_n03_x0_patch.py" in r.stderr, r.stderr
    r = worker(s["n03"], RANGES="n02")
    assert r.returncode == 2 and "x0 [0.01, 0.5]" in r.stderr, r.stderr
    # without conda the worker stops at its environment block (exit 2), past the check
    r = worker(s["n03"], RANGES="n03")
    assert "apply_n0" not in r.stderr and "conda activate" in r.stderr, f"exit {r.returncode}\n{r.stderr}"


def test_determinism():
    s = scratch()
    outs = []
    for k in range(2):
        d = s["tmp"] / f"det{k}"
        d.mkdir()
        shutil.copy2(s["n02"] / "HPC_main_sweep.py", d / "HPC_main_sweep.py")
        assert P.apply_to_file(str(d / "HPC_main_sweep.py")) == 0
        outs.append((d / "HPC_main_sweep.py").read_bytes())
    assert outs[0] == outs[1] == (s["n03"] / "HPC_main_sweep.py").read_bytes()


def _variant(name, fname, old, new, base="n03"):
    """A copy of the n03 (or n02) folder whose file fname has old replaced by new."""
    s = scratch()
    d = s["top"] / name
    if not d.exists():
        _clone(s[base], d)
        f = d / fname
        txt = f.read_text()
        assert txt.count(old) == 1, (fname, old, txt.count(old))
        f.write_text(txt.replace(old, new))
    return d


def test_edge_cases():
    s = scratch()
    row = next(ln for ln in (s["n03"] / "HPC_main_sweep.py").read_text().split("\n") if "# 17 x0" in ln)
    plain = row.replace("  " + P.MARK, "")
    dup_dir = _variant("duprow", "HPC_main_sweep.py", row, row + "\n" + plain)
    r = launcher(dup_dir)
    assert r.returncode == 2 and "2 x0 rows" in r.stderr, r.stderr
    r = worker(dup_dir, RANGES="n03")
    assert r.returncode == 2 and "2 x0 rows" in r.stderr, r.stderr
    # the marker on a row that holds the registry box: launcher, worker and patch refuse
    stale = _variant("stale", "HPC_main_sweep.py", row, row.replace("(0.01,", "(0.05,"))
    r = launcher(stale)
    assert r.returncode == 2 and "x0 [0.05, 0.5] with 1 marker(s)" in r.stderr, r.stderr
    r = worker(stale, RANGES="n03")
    assert r.returncode == 2 and "apply_n03_x0_patch.py" in r.stderr, r.stderr
    before = (stale / "HPC_main_sweep.py").read_bytes()
    r = _run([sys.executable, "apply_n03_x0_patch.py"], stale)
    assert r.returncode == 1 and r.stdout.startswith("REFUSED") \
        and (stale / "HPC_main_sweep.py").read_bytes() == before, r.stdout
    # the patch on a hand-edited copy (the n03 box, no marker): refused, nothing written
    hand = _variant("handedit", "HPC_main_sweep.py", row, plain)
    before = (hand / "HPC_main_sweep.py").read_bytes()
    r = _run([sys.executable, "apply_n03_x0_patch.py"], hand)
    assert r.returncode == 1 and r.stdout.startswith("REFUSED") \
        and (hand / "HPC_main_sweep.py").read_bytes() == before \
        and "without this patch's marker" in r.stdout, r.stdout
    r = launcher(hand)
    assert r.returncode == 2 and "with 0 marker(s)" in r.stderr, r.stderr


def test_sim():
    if not _ARGS["sim"]:
        raise unittest.SkipTest("no --sim")
    if importlib.util.find_spec("brian2") is None:
        raise unittest.SkipTest("brian2 not importable")
    s = scratch()
    lib = _clone(s["n03"], s["top"] / "sim")
    env = dict(os.environ, LCDUP_NO_ENV="1", NODETAG="probe", CAMPAIGN_TAG="probe_check",
               SEED_BASE="1000", N_TOPOLOGIES="1", C_MAX="120", SIMTIME="2", PBS_NCPUS="2",
               REPO_DIR=str(lib), FREEZE_ENC=N03_FREEZE_ENC, RANGES="n03")
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "/usr/bin:/bin")
    for k in ("PBS_JOBID", "PBS_ARRAY_INDEX"):
        env.pop(k, None)
    r = _run(["bash", str(lib / "submit_LCDUP.sh")], lib, env=env, timeout=1800)
    out = r.stdout + r.stderr
    assert r.returncode == 0 and "topo_00000 done: 2 ok" in out, out[-3000:]
    assert N03_LINE in out and "[freeze] EC50_ampa   held at 6.4 mmole" in out \
        and "[freeze] EC50_nmda   held at 3.87 mmole" in out, out[-3000:]
    assert len(re.findall(r"has NaN", out)) == 0, "NaN warning in the worker's output"
    camp = lib / "campaign_probe_check"
    ja = json.load(open(glob.glob(str(camp / "sweep_*" / "job_args.json"))[0]))
    assert ja["freeze"] == N03_FREEZE and ja["mode"] == "Neuronal" and ja["Na"] == 0
    fx = ja["_axis_declaration"]["fixed_axes"]
    assert (fx["EC50_ampa"], fx["EC50_nmda"], fx["VA"], fx["VR"]) == (6.4, 3.87, -48.0, -58.2), fx
    x0d = ja["_axis_declaration"]["swept_axes"]["x0"]
    assert (x0d["low"], x0d["high"], x0d["log"]) == (0.01, 0.5, True), x0d
    sides = sorted(glob.glob(str(camp / "sweep_*" / "topo_*" / "iter_*.json")))
    npzs = sorted(glob.glob(str(camp / "sweep_*" / "topo_*" / "iter_*.npz")))
    assert len(sides) == 2 and len(npzs) == 2, (sides, npzs)
    for p in sides:
        j = json.load(open(p))
        names = j["param_names"]
        par = dict(zip(names, j["params"]))
        the = dict(zip(names, j["theta"]))
        assert j["async_receptor_scheme"] == SCHEME, j.get("async_receptor_scheme")
        assert (par["EC50_ampa"], par["EC50_nmda"]) == (6.4, 3.87), (par["EC50_ampa"], par["EC50_nmda"])
        # theta = ln(value) on a log axis; 1e-12 relative: two log implementations, nothing more
        assert abs(the["EC50_ampa"] - math.log(6.4)) < 1e-12 and abs(the["EC50_nmda"] - math.log(3.87)) < 1e-12
        assert (par["VA"], par["VR"], par["Cm"]) == (-48.0, -58.2, 17.25), (par["VA"], par["VR"], par["Cm"])
        assert 0.01 <= par["x0"] <= 0.5, par["x0"]
    for p in npzs:
        z = np.load(p, allow_pickle=False)
        assert str(z["async_receptor_scheme"]) == SCHEME
        assert (float(z["params"][2]), float(z["params"][3])) == (6.4, 3.87)
    print("    2 runs: EC50_ampa 6.4 and EC50_nmda 3.87 in params and theta, x0 in [0.01, 0.5], "
          "record key %s, no NaN" % SCHEME)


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
    return " | ".join(parts)


def main():
    _ARGS["sim"] = "--sim" in sys.argv[1:]
    checks = [(name, obj) for name, obj in globals().items()
              if name.startswith("test_") and callable(obj)]
    print(f"== {Path(__file__).name}")
    print(_environment())

    results = []
    try:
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
                status, detail = "FAIL", str(exc)
            except Exception:  # unexpected errors are reported, never hidden
                status, detail = "ERROR", traceback.format_exc()
            results.append((name, status, time.perf_counter() - start, detail))
    finally:
        if _STATE:
            shutil.rmtree(_STATE["tmp"], ignore_errors=True)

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
