"""Smoke test for the Sigma floor of campaign lcdup15 n02 -- Block 18 in specs/SPEC.md.

What is tested: apply_sigma_floor_patch.py (the Sigma row of PARAM_BOUNDS goes
from (3.0, 15.0) to (2.0, 15.0) mV, nothing else changes), the launcher's
SIGMA_FLOOR check (launch_LCDUP.sh), the worker's (submit_LCDUP.sh) and the
new checks of smoke_test_freeze.py.

The test builds, under a temporary directory, a scratch copy laid out as the
clone: the root pipeline files of hpc/Phenomenological_finalv1/ next to two
copies of this folder's package files, each with the 7 pipeline files copied
in (APPLY_LCDUP.txt step 0):
    base/  after apply_freeze_patch.py and apply_box_patch.py (n01's Sigma box)
    n02/   the same, then apply_sigma_floor_patch.py
and a mock scan tree for the seed guard (as Block 7's test) and a stub qsub.
Nothing is written into the repository.

Checks, from the strongest oracle to the weakest
    test_known_answer   the embedded fixture (--self-test and patch_text);
                        on the scratch copy, the three "After the patch"
                        statements by importing the module in a subprocess,
                        every other row equal to the unpatched copy's, one
                        line of the file changed
    test_reference      _apply_freeze(CAMPAIGN_FREEZE, group) still leaves
                        the 13 free axes of Block 4; smoke_test_freeze.py
                        passes with 0 failed on the n02 copy
    test_convergence    not a discretisation (skip)
    test_invariants     idempotence on the file; pure ASCII .py and .sh, zero
                        CR bytes in the .sh; bash -n on both scripts
    test_contract       launcher: dry run on n02 prints the Sigma line,
                        -J 0-162%1 and -J 0-651%4 and forwards SIGMA_FLOOR;
                        unpatched copy with the default SIGMA_FLOOR exits 2
                        and names the patch; SIGMA_FLOOR=3 with the
                        unpatched copy passes; a launch with the stub qsub
                        writes the Sigma line into the provenance file
    test_determinism    two fresh copies patched give byte-identical files
    test_edge_cases     launcher and worker refuse (exit 2): a log box
                        (hi >= 10 lo), a duplicated Sigma row, a floor that
                        differs from the file; the patch refuses a second
                        application on a hand-edited copy

Run (inside hpc/Phenomenological_finalv1/LindaColloDUP/ of a clone; numpy and
brian2 for the import of HPC_main_sweep; bash, sed, awk)
    python3 smoke_test_sigma_floor.py
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.
    python3 -m pytest smoke_test_sigma_floor.py -q
        The same checks through pytest.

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
from numpy.testing import assert_allclose, assert_array_equal  # noqa: F401

HERE = Path(__file__).resolve().parent            # .../LindaColloDUP (package files)
ROOT = HERE.parent                                # .../hpc/Phenomenological_finalv1 (root pipeline)
sys.path.insert(0, str(HERE))
import apply_sigma_floor_patch as P               # noqa: E402  the code under test
import smoke_test_freeze as F                     # noqa: E402  CAMPAIGN_FREEZE, EXPECTED_FREE (numpy only)

SEED = 12345  # not used: nothing here is random
REPORT_PACKAGES = ("numpy", "brian2")
ARTIFACT_DIR = Path(tempfile.gettempdir()) / "smoke_test_sigma_floor_artifacts"
_SAVED_ARTIFACTS = []  # files written by check_close during this run

PIPELINE = ("HPC_main_sweep.py", "HPC_single_run.py", "ASD_fun_BD_cpp.py", "aggregate_sweep.py",
            "burst_metrics.py", "burst_plots.py", "synapse_pdist.csv")
SCRIPTS = ("launch_LCDUP.sh", "submit_LCDUP.sh")
SIGMA_LINE = "Sigma box      : [2, 15] mV (linear)"
_STATE = {}


# --------------------------------------------------------------- helpers ---

def make_rng(seed: int = SEED) -> np.random.Generator:
    """Fresh generator (unused: the patch is deterministic text editing)."""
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


def observed_order(h, err):
    """Least-squares slope p of log e(h) = log C + p * log h (kept from the template)."""
    h = np.asarray(h, dtype=float)
    err = np.asarray(err, dtype=float)
    if np.any(err <= 0.0):
        raise ValueError("observed_order needs strictly positive errors")
    slope, _intercept = np.polyfit(np.log(h), np.log(err), 1)
    return float(slope)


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
    tmp = Path(tempfile.mkdtemp(prefix="sigma_floor_smoke_"))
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
    out_check = _patch(n02, "apply_sigma_floor_patch.py", "--check")
    out_patch = _patch(n02, "apply_sigma_floor_patch.py")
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
    env.pop("SIGMA_FLOOR", None)
    env.pop("CAMPAIGN_TAG", None)
    env.update({k: str(v) for k, v in extra.items()})
    return _run(["bash", str(folder / "launch_LCDUP.sh")], folder, env=env)


def import_registry(folder):
    """PARAM_NAMES, PARAM_BOUNDS, LOG_PARAMS, PARAM_BOUNDS_THETA and the free axes of the
    campaign freeze list, from the HPC_main_sweep.py of folder, in a fresh interpreter."""
    code = ("import json, sys; sys.path.insert(0, %r); import HPC_main_sweep as S\n"
            "g = S.resolve_sweep_group('neuron_synapse')\n"
            "act = S._apply_freeze(%r, g)\n"
            "print(json.dumps(dict(names=list(S.PARAM_NAMES), bounds=S.PARAM_BOUNDS.tolist(),"
            " log=sorted(int(k) for k in S.LOG_PARAMS), theta=S.PARAM_BOUNDS_THETA.tolist(),"
            " free=[S.PARAM_NAMES[i] for i in act])))" % (str(folder), F.CAMPAIGN_FREEZE))
    r = _run([sys.executable, "-c", code], folder)
    assert r.returncode == 0, f"import of {folder}/HPC_main_sweep.py failed:\n{r.stderr[-2000:]}"
    return json.loads(r.stdout.strip().splitlines()[-1])


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    r = _run([sys.executable, str(HERE / "apply_sigma_floor_patch.py"), "--self-test"], HERE)
    assert r.returncode == 0 and r.stdout.rstrip().endswith("SELF-TEST: PASS"), r.stdout[-2000:]
    new, status, problems = P.patch_text(P._FIXTURE)
    assert status == "patched" and not problems, problems
    diff = [(a, b) for a, b in zip(P._FIXTURE.splitlines(), new.splitlines()) if a != b]
    assert len(diff) == 1 and new.count(P.MARK) == 1, diff
    assert P.patch_text(new)[:2] == (new, "already")

    s = scratch()
    assert "CHECK OK" in s["out_check"] and "PATCHED" in s["out_patch"], s["out_patch"]
    pat, ref = import_registry(s["n02"]), import_registry(s["base"])
    b, t = np.array(pat["bounds"]), np.array(pat["theta"])
    # exact equality: both come from the same decimal literals parsed to float64
    assert pat["names"][0] == "Sigma"
    assert_array_equal(b[0], [2.0, 15.0])
    assert 0 not in pat["log"], pat["log"]
    assert_array_equal(t[0], [2.0, 15.0])
    assert_array_equal(np.array(ref["bounds"])[0], [3.0, 15.0])
    assert_array_equal(b[1:], np.array(ref["bounds"])[1:])
    assert pat["log"] == ref["log"], (pat["log"], ref["log"])
    old = (s["base"] / "HPC_main_sweep.py").read_text().splitlines()
    cur = (s["n02"] / "HPC_main_sweep.py").read_text().splitlines()
    changed = [(a, c) for a, c in zip(old, cur) if a != c]
    assert len(old) == len(cur) and len(changed) == 1, changed
    assert "# 0  Sigma" in changed[0][1] and changed[0][1].endswith(P.MARK), changed


def test_reference():
    s = scratch()
    free = import_registry(s["n02"])["free"]
    assert set(free) == F.EXPECTED_FREE and len(free) == 13, free
    r = _run([sys.executable, "smoke_test_freeze.py"], s["n02"])
    last = r.stdout.strip().splitlines()[-2] if r.stdout.strip() else ""
    _STATE["freeze_result"] = last
    m = re.match(r"RESULT: (\d+) passed, 0 failed$", last)
    assert r.returncode == 0 and m, r.stdout[-3000:] + r.stderr[-2000:]
    print(f"    smoke_test_freeze.py on n02: {last}")


def test_convergence():
    raise unittest.SkipTest("not a discretisation: text patch and shell guards")


def test_invariants():
    s = scratch()
    before = (s["n02"] / "HPC_main_sweep.py").read_bytes()
    out = _patch(s["n02"], "apply_sigma_floor_patch.py")
    assert out.startswith("ALREADY PATCHED"), out
    assert (s["n02"] / "HPC_main_sweep.py").read_bytes() == before
    assert len(list(s["n02"].glob("HPC_main_sweep.py.bak-sigma-*"))) == 1
    for name in ("apply_sigma_floor_patch.py", "smoke_test_sigma_floor.py", "smoke_test_freeze.py",
                 *SCRIPTS):
        raw = (HERE / name).read_bytes()
        assert all(c < 128 for c in raw), f"{name}: non-ASCII byte"
        assert b"\r" not in raw, f"{name}: CR byte"
    for name in SCRIPTS:
        r = _run(["bash", "-n", str(HERE / name)], HERE)
        assert r.returncode == 0, f"bash -n {name}: {r.stderr}"


def test_contract():
    s = scratch()
    r = launcher(s["n02"])
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    for want in (SIGMA_LINE, "LindaColloDUP campaign : lcdup15_rho1300_neur_n02",
                 "cfd    :  163 tasks  (<= 1 at once, 192c)", "-J 0-162%1",
                 "cpu    :  652 tasks  (<= 4 at once,  48c)", "-J 0-651%4",
                 ",SIGMA_FLOOR=2,", "[dry run] nothing submitted."):
        assert want in r.stdout, f"dry run lacks {want!r}"
    r = launcher(s["base"])
    assert r.returncode == 2 and "apply_sigma_floor_patch.py" in r.stderr, \
        f"unpatched, default floor: exit {r.returncode}\n{r.stderr}"
    r = launcher(s["base"], SIGMA_FLOOR=3)
    assert r.returncode == 0 and "Sigma box      : [3, 15] mV (linear)" in r.stdout \
        and "-J 0-162%1" in r.stdout and ",SIGMA_FLOOR=3," in r.stdout, \
        f"unpatched, SIGMA_FLOOR=3: exit {r.returncode}\n{r.stderr}"
    tag = "sigma_smoke_launch"
    r = launcher(s["n02"], DRYRUN=0, CAMPAIGN_TAG=tag)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    prov = list((s["n02"] / f"campaign_{tag}").glob("PROVENANCE_*.txt"))
    assert len(prov) == 1 and SIGMA_LINE in prov[0].read_text(), prov
    qlog = (s["tmp"] / "qsub.log").read_text()
    assert qlog.count("SIGMA_FLOOR=2") == 2, qlog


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


def _worker(folder, floor):
    env = dict(PATH=os.environ.get("PATH", "/usr/bin:/bin"), HOME=str(folder), LC_ALL="C",
               NODETAG="t", FREEZE_ENC="Cm", REPO_DIR=str(folder), SIGMA_FLOOR=str(floor))
    return _run(["bash", str(folder / "submit_LCDUP.sh")], folder, env=env, timeout=60)


def test_edge_cases():
    s = scratch()
    row = "    (2.0,    15.0),     # 0  Sigma"
    log_dir = _variant("logbox", row, "    (1.5,    15.0),     # 0  Sigma")
    r = launcher(log_dir, SIGMA_FLOOR=1.5)
    assert r.returncode == 2 and "log axis" in r.stderr, r.stderr
    dup_dir = _variant("duprow", row, row + "  dup\n" + row)
    r = launcher(dup_dir)
    assert r.returncode == 2 and "2 Sigma rows" in r.stderr, r.stderr
    r = launcher(s["n02"], SIGMA_FLOOR="2abc")
    assert r.returncode == 2, "a non-numeric SIGMA_FLOOR must be refused"
    # the worker: the same check (exit 2 before any environment or run)
    r = _worker(s["n02"], 3)
    assert r.returncode == 2 and "SIGMA_FLOOR=3" in r.stderr, r.stderr
    r = _worker(log_dir, 1.5)
    assert r.returncode == 2 and "log axis" in r.stderr, r.stderr
    r = _worker(dup_dir, 2)
    assert r.returncode == 2 and "2 Sigma rows" in r.stderr, r.stderr
    # the patch on a hand-edited copy (target box, no marker): refused, nothing written
    hand = _variant("handedit", "  " + P.MARK, "")
    f = hand / "HPC_main_sweep.py"
    before = f.read_bytes()
    r = _run([sys.executable, "apply_sigma_floor_patch.py"], hand)
    assert r.returncode == 1 and r.stdout.startswith("REFUSED") and f.read_bytes() == before, r.stdout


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
