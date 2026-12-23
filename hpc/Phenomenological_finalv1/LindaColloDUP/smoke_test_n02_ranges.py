"""Smoke test for the ranges of campaign lcdup15 n02 -- Block 18 in specs/SPEC.md (D-009).

What is tested: apply_n02_ranges_patch.py (the rows of Sigma, tauA, Omega_d, g_nmda
and delta_gA of PARAM_BOUNDS go to (1, 15), (3, 20000), (0.02, 4.5), (0.01, 30), (0.005, 30)
and the line LOG_PARAMS.discard(0) is inserted after the LOG_PARAMS
statement; nothing else changes), the launcher's RANGES check
(launch_LCDUP.sh), the worker's (submit_LCDUP.sh) and the new checks of
smoke_test_freeze.py.

The test builds, under a temporary directory, a scratch copy laid out as the
clone: the root pipeline files of hpc/Phenomenological_finalv1/ next to two
copies of this folder's package files, each with the 7 pipeline files copied
in (APPLY_LCDUP.txt step 0):
    base/  after apply_freeze_patch.py and apply_box_patch.py (n01's boxes)
    n02/   the same, then apply_n02_ranges_patch.py
and a mock scan tree for the seed guard (as Block 7's test) and a stub qsub.
Nothing is written into the repository.

Checks, from the strongest oracle to the weakest
    test_known_answer   the embedded fixture (--self-test and patch_text:
                        five lines differ, five markers, idempotent); on the
                        scratch copy every statement of "After the patch" by
                        importing the module in a subprocess, every other
                        row and LOG_PARAMS equal to the unpatched copy's,
                        exactly five lines differ
    test_reference      2,000 draws of sample_theta (seed SEED) mapped by
                        theta_to_natural: Sigma uniform on [1, 15] (mean
                        within 0.25 mV of 8, fraction below 3 mV within 0.03
                        of 1/7), tauA, g_nmda, delta_gA inside their boxes
                        with the median of ln within 4 W / (2 sqrt(2000))
                        of the box midpoint in ln (D-010); _apply_freeze(CAMPAIGN_FREEZE, group)
                        leaves the 13 free axes of Block 4;
                        smoke_test_freeze.py passes with 0 failed on n02
    test_convergence    not a discretisation (skip)
    test_invariants     idempotence on the file; pure ASCII and zero CR bytes
                        in the block's .py and .sh files; bash -n on both
                        scripts
    test_contract       launcher (stub qsub, mock scan tree): dry run on n02
                        prints the ranges line, -J 0-1302%7 (intel, D-018) and
                        forwards RANGES=n02; unpatched copy with the default
                        RANGES exits 2 and names the patch; unpatched copy
                        with RANGES=n01 passes and prints n01's boxes;
                        patched copy with RANGES=n01 exits 2; RANGES=abc
                        exits 2; a launch with the stub qsub writes the
                        ranges line into the provenance file; worker: RANGES
                        n02 on an unpatched copy exits 2, without RANGES the
                        check is skipped
    test_determinism    two fresh copies patched give byte-identical files
    test_edge_cases     launcher and worker refuse (exit 2) a duplicated row
                        and a copy without the discard line; the patch
                        refuses a hand-edited copy and writes nothing

Run (inside hpc/Phenomenological_finalv1/LindaColloDUP/ of a clone; numpy and
brian2 for the import of HPC_main_sweep; bash, sed, awk, grep)
    python3 smoke_test_n02_ranges.py
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.
    python3 -m pytest smoke_test_n02_ranges.py -q
        The same checks through pytest.

[2026-12-23, SPEC Block 30] The launcher's defaults are campaign n03's since
then. This test gives n02's settings explicitly (RANGES=n02, n02's tag, freeze
list and queue, N02_SETTINGS below) where it relied on the defaults, and runs
smoke_test_freeze.py with --ranges n02; what it asserts is unchanged. The n03
settings and the x0 patch are tested by smoke_test_n03.py.

Keep this file pure ASCII so it survives transfer to the cluster.
"""
from __future__ import annotations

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
from numpy.testing import assert_allclose, assert_array_equal

HERE = Path(__file__).resolve().parent            # .../LindaColloDUP (package files)
ROOT = HERE.parent                                # .../hpc/Phenomenological_finalv1 (root pipeline)
sys.path.insert(0, str(HERE))
import apply_n02_ranges_patch as P                # noqa: E402  the code under test
import smoke_test_freeze as F                     # noqa: E402  CAMPAIGN_FREEZE, EXPECTED_FREE (numpy only)

SEED = 12345            # the 2,000 reference draws of sample_theta
N_DRAWS = 2000
REPORT_PACKAGES = ("numpy", "brian2")
ARTIFACT_DIR = Path(tempfile.gettempdir()) / "smoke_test_n02_ranges_artifacts"
_SAVED_ARTIFACTS = []  # files written by check_close during this run

PIPELINE = ("HPC_main_sweep.py", "HPC_single_run.py", "ASD_fun_BD_cpp.py", "aggregate_sweep.py",
            "burst_metrics.py", "burst_plots.py", "synapse_pdist.csv")
SCRIPTS = ("launch_LCDUP.sh", "submit_LCDUP.sh")
BLOCK_FILES = ("apply_n02_ranges_patch.py", "smoke_test_n02_ranges.py", "smoke_test_freeze.py",
               *SCRIPTS)
N02_LINE = ("ranges         : Sigma [1, 15] mV (linear); tauA [3, 20000] ms; Omega_d [0.02, 4.5] 1/s; "
            "g_nmda [0.01, 30] nS; delta_gA [0.005, 30] nS (RANGES=n02)")
N01_LINE = ("ranges         : Sigma [3, 15] mV (linear); tauA [10, 2000] ms; Omega_d [0.1, 4.5] 1/s; "
            "g_nmda [0.01, 10] nS; delta_gA [0.005, 10] nS (RANGES=n01)")
N02_IDX = (0, 4, 10, 15, 16)
# Campaign n02's settings, the launcher's defaults until 2026-12-23 (SPEC Block 30).
N02_SETTINGS = dict(RANGES="n02", CAMPAIGN_TAG="lcdup15_rho1300_neur_n02",
                    QUEUES_SPEC="intel:48:7", FREEZE=F.N02_FREEZE)
_STATE = {}


# --------------------------------------------------------------- helpers ---

def make_rng(seed: int = SEED) -> np.random.Generator:
    """Fresh generator (the reference draws are made in the subprocess with SEED)."""
    return np.random.default_rng(seed)


def check_close(name, actual, expected, rtol=1e-12, atol=0.0):
    """numpy.testing.assert_allclose that keeps the evidence on failure."""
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


def _patch(folder, script, *args):
    r = _run([sys.executable, script, *args], folder)
    assert r.returncode == 0, f"{script} {args} in {folder}: exit {r.returncode}\n{r.stdout}{r.stderr}"
    return r.stdout


def scratch():
    """Build (once) the scratch layout described in the module docstring."""
    if _STATE:
        return _STATE
    tmp = Path(tempfile.mkdtemp(prefix="n02_ranges_smoke_"))
    top = tmp / "Phenomenological_finalv1"
    top.mkdir()
    for f in ROOT.iterdir():                       # the root pipeline, as in the clone
        if f.is_file() and (f.suffix in (".py", ".csv")):
            shutil.copy2(f, top / f.name)
    base = top / "base"
    _copy_package(base)
    _patch(base, "apply_freeze_patch.py")
    _patch(base, "apply_box_patch.py")
    n02 = top / "n02"
    shutil.copytree(base, n02)
    out_check = _patch(n02, "apply_n02_ranges_patch.py", "--check")
    out_patch = _patch(n02, "apply_n02_ranges_patch.py")
    tree = tmp / "ANN"                             # mock scan tree (Block 7)
    job = tree / "OtherFolder" / "campaign_other" / "sweep_x_task0"
    job.mkdir(parents=True)
    (job / "job_args.json").write_text(json.dumps({"_resolved_seed_master": 4242}))
    stub = tmp / "bin"
    stub.mkdir()
    (stub / "qsub").write_text('#!/bin/sh\nprintf \'%%s\\n\' "$*" >> %s\necho "$$.stub"\n'
                               % (tmp / "qsub.log"))
    os.chmod(stub / "qsub", 0o755)
    _STATE.update(tmp=tmp, top=top, base=base, n02=n02, tree=tree, stub=stub,
                  out_check=out_check, out_patch=out_patch)
    return _STATE


def launcher(folder, **extra):
    """Run launch_LCDUP.sh of folder with the stub qsub and the mock scan tree."""
    s = scratch()
    env = dict(os.environ)
    env.update(PATH=str(s["stub"]) + os.pathsep + env.get("PATH", "/usr/bin:/bin"),
               SEED_SCAN_TREE=str(s["tree"]), SIZING_CONFIRMED="1", REFRACTORY_CLAMP="yes",
               DRYRUN="1")
    for k in ("RANGES", "SIGMA_FLOOR", "CAMPAIGN_TAG", "QUEUES_SPEC", "FREEZE", "PILOT",
              "N_TOPOLOGIES_WORKER", "TARGET", "HEADROOM_PCT", "WALLTIME"):
        env.pop(k, None)
    env.update(N02_SETTINGS)
    env.update({k: str(v) for k, v in extra.items()})
    return _run(["bash", str(folder / "launch_LCDUP.sh")], folder, env=env)


def worker(folder, **extra):
    """Run submit_LCDUP.sh of folder outside PBS, with no conda and no module."""
    env = dict(PATH="/usr/bin:/bin", HOME=str(folder), LC_ALL="C", NODETAG="t",
               FREEZE_ENC="Cm", REPO_DIR=str(folder), CAMPAIGN_TAG="worker_smoke")
    env.update({k: str(v) for k, v in extra.items()})
    return _run(["bash", str(folder / "submit_LCDUP.sh")], folder, env=env, timeout=60)


def import_registry(folder):
    """Registry of the HPC_main_sweep.py of folder, in a fresh interpreter: names, bounds,
    LOG_PARAMS, PARAM_BOUNDS_THETA, the campaign's free axes, and N_DRAWS draws of
    sample_theta (default_rng(SEED)) with their theta_to_natural images."""
    code = ("import json, sys; sys.path.insert(0, %r); import numpy as np\n"
            "import HPC_main_sweep as S\n"
            "g = S.resolve_sweep_group('neuron_synapse')\n"
            "act = S._apply_freeze(%r, g)\n"
            "rng = np.random.default_rng(%d)\n"
            "th = np.array([S.sample_theta(rng) for _ in range(%d)])\n"
            "nat = np.array([S.theta_to_natural(t) for t in th])\n"
            "print(json.dumps(dict(names=list(S.PARAM_NAMES), bounds=S.PARAM_BOUNDS.tolist(),"
            " log=sorted(int(k) for k in S.LOG_PARAMS), theta=S.PARAM_BOUNDS_THETA.tolist(),"
            " free=[S.PARAM_NAMES[i] for i in act], th=th.tolist(), nat=nat.tolist())))"
            % (str(folder), F.N02_FREEZE, SEED, N_DRAWS))
    r = _run([sys.executable, "-c", code], folder)
    assert r.returncode == 0, f"import of {folder}/HPC_main_sweep.py failed:\n{r.stderr[-2000:]}"
    out = json.loads(r.stdout.strip().splitlines()[-1])
    for k in ("bounds", "theta", "th", "nat"):
        out[k] = np.array(out[k], dtype=np.float64)
    return out


def registries():
    s = scratch()
    if "reg" not in s:
        s["reg"] = (import_registry(s["n02"]), import_registry(s["base"]))
    return s["reg"]


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    r = _run([sys.executable, str(HERE / "apply_n02_ranges_patch.py"), "--self-test"], HERE)
    assert r.returncode == 0 and r.stdout.rstrip().endswith("SELF-TEST: PASS"), r.stdout[-3000:]
    new, status = P.patch_text(P._FIXTURE)
    assert status == "patched" and new.count(P.MARKER) == 6
    assert len(new.split("\n")) == len(P._FIXTURE.split("\n")) + 1
    assert P.patch_text(new) == (new, "already")

    s = scratch()
    assert "CHECK OK" in s["out_check"] and "PATCHED" in s["out_patch"], s["out_patch"]
    pat, ref = registries()
    b, t = pat["bounds"], pat["theta"]
    # exact equality: both sides come from the same decimal literals parsed to float64,
    # and the theta bounds from np.log of the same float64 values
    assert [pat["names"][k] for k in N02_IDX] == ["Sigma", "tauA", "Omega_d", "g_nmda", "delta_gA"]
    assert_array_equal(b[0], [1.0, 15.0])
    assert_array_equal(b[4], [3.0, 20000.0])
    assert_array_equal(b[10], [0.02, 4.5])
    assert_array_equal(b[15], [0.01, 30.0])
    assert_array_equal(b[16], [0.005, 30.0])
    others = [i for i in range(b.shape[0]) if i not in N02_IDX]
    assert_array_equal(b[others], ref["bounds"][others])
    assert_array_equal(ref["bounds"][[0, 4, 10, 15, 16]],
                       [[3.0, 15.0], [10.0, 2000.0], [0.1, 4.5], [0.01, 10.0], [0.005, 10.0]])
    assert 0 not in pat["log"] and pat["log"] == ref["log"], (pat["log"], ref["log"])
    assert {4, 10, 15, 16} <= set(ref["log"]) and 0 not in ref["log"], ref["log"]
    assert_array_equal(t[0], [1.0, 15.0])
    assert_array_equal(t[4], np.log([3.0, 20000.0]))
    assert_array_equal(t[10], np.log([0.02, 4.5]))
    assert_array_equal(t[15], np.log([0.01, 30.0]))
    assert_array_equal(t[16], np.log([0.005, 30.0]))
    nat, th = pat["nat"], pat["th"]
    # 1e-12 relative slack: exp(log(x)) roundoff at a bound, nothing more
    slack = 1e-12 * np.maximum(1.0, np.abs(b).max(axis=1))
    assert np.all(nat >= b[:, 0] - slack) and np.all(nat <= b[:, 1] + slack), "draw outside PARAM_BOUNDS"
    assert_array_equal(nat[:, 0], th[:, 0])          # Sigma == theta_0 on every draw
    old = (s["base"] / "HPC_main_sweep.py").read_text().split("\n")
    cur = (s["n02"] / "HPC_main_sweep.py").read_text().split("\n")
    assert cur.count(P.DISCARD_LINE) == 1 and len(cur) == len(old) + 1
    i = cur.index(P.DISCARD_LINE)
    assert cur[i - 1] == "}" and any(ln.startswith("LOG_PARAMS = {") for ln in cur[i - 8:i])
    rest = cur[:i] + cur[i + 1:]
    changed = [(a, c) for a, c in zip(old, rest) if a != c]
    assert len(changed) == 5 and all(c.endswith(P.MARKER) for _a, c in changed), changed


def test_reference():
    pat, _ref = registries()
    free = pat["free"]
    assert set(free) == F.EXPECTED_FREE and len(free) == 13, free
    r = _run([sys.executable, "smoke_test_freeze.py", "--ranges", "n02"], scratch()["n02"])
    lines = r.stdout.strip().splitlines()
    last = next((ln for ln in reversed(lines) if ln.startswith("RESULT:")), "")
    _STATE["freeze_result"] = last
    m2 = re.match(r"RESULT: (\d+) passed, 0 failed$", last)
    assert r.returncode == 0 and m2, r.stdout[-3000:] + r.stderr[-2000:]
    print(f"    smoke_test_freeze.py on n02: {last}")
    # the reference draws: every sub-oracle is evaluated and reported, then asserted
    nat = pat["nat"]
    sig = nat[:, 0]
    bad, out = [], []
    if not (sig.min() >= 1.0 and sig.max() <= 15.0):
        bad.append(f"Sigma outside [1, 15]: [{sig.min()}, {sig.max()}]")
    # uniform on [1, 15]: mean 8, SE 4.04 / sqrt(2000) = 0.09 mV; 0.25 mV is ~2.8 SE.
    # A log-uniform Sigma would have mean 14 / ln 15 = 5.17 mV, 31 SE away.
    m = float(sig.mean())
    out.append(f"Sigma mean {m:.4f} mV (8 +- 0.25)")
    if abs(m - 8.0) > 0.25:
        bad.append(f"Sigma sample mean {m:.4f} mV, expected 8 +- 0.25")
    # P(Sigma < 3) = 2/14 = 1/7; binomial SE sqrt(p(1-p)/2000) = 0.0078, 0.03 is ~3.8 SE
    frac = float(np.mean(sig < 3.0))
    out.append(f"P(Sigma<3) {frac:.4f} (1/7 +- 0.03)")
    if abs(frac - 1.0 / 7.0) > 0.03:
        bad.append(f"fraction Sigma < 3 mV = {frac:.4f}, expected 1/7 +- 0.03")
    for k, (lo, hi) in ((4, (3.0, 20000.0)), (10, (0.02, 4.5)), (15, (0.01, 30.0)), (16, (0.005, 30.0))):
        x = nat[:, k]
        if not (x.min() >= lo * (1 - 1e-12) and x.max() <= hi * (1 + 1e-12)):
            bad.append(f"axis {k} outside [{lo}, {hi}]: [{x.min()}, {x.max()}]")
        # log-uniform: ln x uniform on [ln lo, ln hi] of width W = ln(hi / lo); the
        # sample median of N_DRAWS draws has standard error W / (2 sqrt(N_DRAWS))
        # (density 1/W at the median). Tolerance 4 SE (SPEC Block 18, D-010):
        # 0.291, 0.358, 0.389 for axes 4, 15, 16; a linear-uniform draw would put
        # the median ln near ln((lo + hi) / 2), e.g. 6.9 vs 4.35 for tauA.
        w = float(np.log(hi / lo))
        tol = 4.0 * w / (2.0 * np.sqrt(N_DRAWS))
        med, mid = float(np.median(np.log(x))), 0.5 * (np.log(lo) + np.log(hi))
        out.append(f"axis {k} median ln - midpoint {med - mid:+.4f} (+- {tol:.3f})")
        if abs(med - mid) > tol:
            bad.append(f"axis {k}: median ln {med:.4f}, midpoint {mid:.4f}, "
                       f"difference {med - mid:+.4f} > {tol:.3f}")
    print("    " + "; ".join(out))
    assert not bad, " | ".join(bad)


def test_convergence():
    raise unittest.SkipTest("not a discretisation: text patch and shell guards")


def test_invariants():
    s = scratch()
    before = (s["n02"] / "HPC_main_sweep.py").read_bytes()
    out = _patch(s["n02"], "apply_n02_ranges_patch.py")
    assert out.startswith("ALREADY PATCHED"), out
    assert (s["n02"] / "HPC_main_sweep.py").read_bytes() == before
    assert len(list(s["n02"].glob("HPC_main_sweep.py.bak-n02ranges-*"))) == 1
    for name in BLOCK_FILES:
        raw = (HERE / name).read_bytes()
        assert all(c < 128 for c in raw), f"{name}: non-ASCII byte"
        assert b"\r" not in raw, f"{name}: CR byte"
    for name in SCRIPTS:
        r = _run(["bash", "-n", str(HERE / name)], HERE)
        assert r.returncode == 0, f"bash -n {name}: {r.stderr}"
        txt = (HERE / name).read_text()
        assert "SIGMA_FLOOR" not in txt and "apply_sigma_floor_patch" not in txt, name


def test_contract():
    s = scratch()
    r = launcher(s["n02"])
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    for want in (N02_LINE, "LindaColloDUP campaign : lcdup15_rho1300_neur_n02",
                 "intel  : 1303 tasks  (<= 7 at once,  48c)", "-J 0-1302%7", "-q intel",
                 ",RANGES=n02,", "[dry run] nothing submitted."):
        assert want in r.stdout, f"dry run lacks {want!r}"
    assert r.stdout.count(",RANGES=n02,") == 1          # one queue (intel), D-018
    r = launcher(s["base"])
    assert r.returncode == 2 and "apply_n02_ranges_patch.py" in r.stderr, \
        f"unpatched, default RANGES: exit {r.returncode}\n{r.stderr}"
    r = launcher(s["base"], RANGES="n01")
    assert r.returncode == 0 and N01_LINE in r.stdout and "-J 0-1302%7" in r.stdout \
        and ",RANGES=n01," in r.stdout, f"unpatched, RANGES=n01: exit {r.returncode}\n{r.stderr}"
    r = launcher(s["n02"], RANGES="n01")
    assert r.returncode == 2 and "apply_n02_ranges_patch.py" in r.stderr, \
        f"patched, RANGES=n01: exit {r.returncode}\n{r.stderr}"
    r = launcher(s["n02"], RANGES="abc")
    assert r.returncode == 2 and "RANGES=abc" in r.stderr, f"RANGES=abc: exit {r.returncode}"
    tag = "n02_smoke_launch"
    r = launcher(s["n02"], DRYRUN=0, CAMPAIGN_TAG=tag)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    prov = list((s["n02"] / f"campaign_{tag}").glob("PROVENANCE_*.txt"))
    assert len(prov) == 1 and N02_LINE in prov[0].read_text(), prov
    qlog = (s["tmp"] / "qsub.log").read_text()
    assert qlog.count("RANGES=n02") == 1 and "-J 0-1302%7" in qlog, qlog
    # the worker: the same check when RANGES is forwarded, none when it is not
    r = worker(s["base"], RANGES="n02")
    assert r.returncode == 2 and "apply_n02_ranges_patch.py" in r.stderr, r.stderr
    r = worker(s["n02"], RANGES="n01")
    assert r.returncode == 2 and "apply_n02_ranges_patch.py" in r.stderr, r.stderr
    r = worker(s["n02"], RANGES="abc")
    assert r.returncode == 2 and "RANGES=abc" in r.stderr, r.stderr
    # without conda the worker stops at its environment block (exit 2), past the check
    for folder, extra in ((s["base"], {}), (s["n02"], {"RANGES": "n02"}), (s["base"], {"RANGES": "n01"})):
        r = worker(folder, **extra)
        assert "apply_n02_ranges_patch" not in r.stderr and "conda activate" in r.stderr, \
            f"{folder.name} {extra}: exit {r.returncode}\n{r.stderr}"


def test_determinism():
    s = scratch()
    outs = []
    for k in range(2):
        d = s["tmp"] / f"det{k}"
        d.mkdir()
        shutil.copy2(s["base"] / "HPC_main_sweep.py", d / "HPC_main_sweep.py")
        assert P.apply_to_file(str(d / "HPC_main_sweep.py")) == 0
        outs.append((d / "HPC_main_sweep.py").read_bytes())
    assert outs[0] == outs[1] == (s["n02"] / "HPC_main_sweep.py").read_bytes()


def _variant(name, old, new):
    """A copy of the n02 folder whose HPC_main_sweep.py has old replaced by new."""
    s = scratch()
    d = s["top"] / name
    if not d.exists():
        shutil.copytree(s["n02"], d, ignore=shutil.ignore_patterns("campaign_*"))
        f = d / "HPC_main_sweep.py"
        txt = f.read_text()
        assert txt.count(old) == 1, old
        f.write_text(txt.replace(old, new))
    return d


def test_edge_cases():
    row = "    (3.0,   20000.0),   # 4  tauA"
    dup_dir = _variant("duprow", row, row + "  dup\n" + row)
    r = launcher(dup_dir)
    assert r.returncode == 2 and "2 tauA rows" in r.stderr, r.stderr
    r = worker(dup_dir, RANGES="n02")
    assert r.returncode == 2 and "2 tauA rows" in r.stderr, r.stderr
    nodisc = _variant("nodiscard", P.DISCARD_LINE + "\n", "")
    r = launcher(nodisc)
    assert r.returncode == 2 and "5 of 6 markers" in r.stderr and "discard" in r.stderr, r.stderr
    r = worker(nodisc, RANGES="n02")
    assert r.returncode == 2 and "apply_n02_ranges_patch.py" in r.stderr, r.stderr
    # the patch on a hand-edited copy (n02 boxes, no markers): refused, nothing written
    s = scratch()
    hand = s["top"] / "handedit"
    shutil.copytree(s["n02"], hand, ignore=shutil.ignore_patterns("campaign_*"))
    f = hand / "HPC_main_sweep.py"
    f.write_text(f.read_text().replace("  " + P.MARKER, "").replace(P.DISCARD_LINE + "\n", ""))
    before = f.read_bytes()
    r = _run([sys.executable, "apply_n02_ranges_patch.py"], hand)
    assert r.returncode == 1 and r.stdout.startswith("REFUSED") and f.read_bytes() == before \
        and "without this patch's marker" in r.stdout, r.stdout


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
    for path in _SAVED_ARTIFACTS:
        print(f"-- arrays from a failed comparison: {path}")
    failed = counts["FAIL"] + counts["ERROR"] + counts["TODO"]
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
