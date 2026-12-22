"""Smoke test for astro_inspect -- Block 25 in specs/SPEC.md.

A synthetic campaign in the sweep's layout (two tasks, k = 4 and k = 2
simulations per topology, 108 and 20 astrocytes; complete, partial and
unstarted topologies) whose runs sit on every edge of the rule of D-026.

Checks, from the strongest oracle to the weakest
    test_known_answer   counts, rate, share and class of every run known by
                        construction (an event at exactly 2 s counts; 10 of
                        108 astrocytes is silent, 11 active; 2 of 20 = 0.1
                        exactly is active)
    test_reference      600 runs of random events against a brute-force count
                        in plain Python that shares no code with the module
    test_convergence    not a discretisation (skipped)
    test_invariants     classes and histograms add up to the analysed runs
    test_decided_rule   the defaults are the ones decided in D-026
    test_contract       main() writes the report, the JSON, the table and the
                        figure; the quantiles equal numpy.quantile
    test_determinism    one and three reading processes give the same table
    test_edge_cases     damaged, missing and inconsistent npz files counted
                        and named; a task without job_args.json kept; a
                        campaign without any event; a Neuronal campaign, an
                        empty and a missing folder refused
    test_job_script     submit_astro_inspect.sh: bash -n, dry run, real run
                        (SKIP_CONDA=1), refusals
    test_job_env_clobber  the job's real activation block, through a stand-in
                        conda that overwrites variables the script used before

Run (from the folder that holds this file; numpy, pandas, scipy, matplotlib,
bash):
    python3 smoke_test_astro_inspect.py
Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table, then
the full message of every failure; exit code 1 if any check failed.

Debug: build the synthetic campaign and look at it by hand
    python3 -c "import smoke_test_astro_inspect as S; from pathlib import Path; print(S.build_campaign(Path('/tmp')))"
    python3 astro_inspect.py /tmp/campaign_synthetic --out /tmp/out

Pure ASCII, so it survives transfer to the cluster.
"""
from __future__ import annotations

import contextlib
import importlib.metadata
import io
import json
import os
import platform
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

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import astro_inspect as ai  # noqa: E402

SEED = 20261222
REPORT_PACKAGES = ("numpy", "pandas", "scipy", "matplotlib")
JOB = HERE / "submit_astro_inspect.sh"
FILES = ["astro_report.txt", "astro_runs.csv.gz", "astro_summary.json", "fig_astro_activity.png"]


# ------------------------------------------------------- synthetic campaign ---

def one_each(n, t):
    """Astrocytes 0 .. n-1 with one event each at time t."""
    return [(t, a) for a in range(n)]


# (task, k, N_a, T, [(topo_idx, state, [events of run 0, 1, ...])]); an event is (t, a)
DESIGN = [
    ("sweep_intel_task0000", 4, 108, 180.0, [
        (0, "complete", [
            [],                                             # no event
            [(0.5, 3), (1.9999, 4)],                        # before the window only
            [(2.0, 7)],                                     # at exactly 2 s: counts
            one_each(10, 50.0)]),                           # 10/108 < 0.1: silent
        (1, "complete", [
            one_each(11, 50.0),                             # 11/108 > 0.1: active
            [(5.0 + 10.0 * j, a) for a in range(108) for j in range(18)],   # period 10 s
            [(3.0 + j, 0) for j in range(50)],              # one busy astrocyte: silent
            one_each(108, 1.0) + one_each(108, 100.0)]),    # one before, one inside
        (2, "partial", [one_each(108, 50.0), one_each(108, 50.0)]),
        (3, "unstarted", []),
    ]),
    ("sweep_cpu_task0000", 2, 20, 30.0, [
        (0, "complete", [one_each(2, 9.0),                  # 2/20 = 0.1 exactly: active
                         one_each(1, 9.0)]),                # 1/20: silent
    ]),
]
W1, W2 = 178.0, 28.0      # window lengths T - 2 s
# (task, topo, iter): events of the run, events in the window, r [1/s], p, silent
EXPECTED = {
    ("sweep_cpu_task0000", 0, 0): (2, 2, 2 / (20 * W2), 2 / 20, False),
    ("sweep_cpu_task0000", 0, 1): (1, 1, 1 / (20 * W2), 1 / 20, True),
    ("sweep_intel_task0000", 0, 0): (0, 0, 0.0, 0.0, True),
    ("sweep_intel_task0000", 0, 1): (2, 0, 0.0, 0.0, True),
    ("sweep_intel_task0000", 0, 2): (1, 1, 1 / (108 * W1), 1 / 108, True),
    ("sweep_intel_task0000", 0, 3): (10, 10, 10 / (108 * W1), 10 / 108, True),
    ("sweep_intel_task0000", 1, 0): (11, 11, 11 / (108 * W1), 11 / 108, False),
    ("sweep_intel_task0000", 1, 1): (1944, 1944, 18 / W1, 1.0, False),
    ("sweep_intel_task0000", 1, 2): (50, 50, 50 / (108 * W1), 1 / 108, True),
    ("sweep_intel_task0000", 1, 3): (216, 108, 1 / W1, 1.0, False),
}


def write_run(folder: Path, j: int, events) -> None:
    """The npz (arrays and dtypes of the sweep) and the sidecar of one run."""
    t = np.array([e[0] for e in events], dtype=np.float32)
    a = np.array([e[1] for e in events], dtype=np.int32)
    order = np.argsort(t, kind="stable")
    np.savez_compressed(folder / ("iter_%05d.npz" % j), spk_A_t=t[order], spk_A_i=a[order],
                        spk_N_t=np.zeros(3, np.float32), spk_N_i=np.zeros(3, np.int32))
    (folder / ("iter_%05d.json" % j)).write_text(json.dumps({"n_astrocyte_events": len(events)}))


def build_campaign(root: Path, design=DESIGN, mode="Full") -> Path:
    camp = Path(root) / "campaign_synthetic"
    for task, k, n_astro, t_total, topos in design:
        (camp / task).mkdir(parents=True)
        (camp / task / "job_args.json").write_text(json.dumps(
            {"_resolved_n_workers": k, "n_params_per_worker": 1, "mode": mode}))
        for ti, state, runs in topos:
            tp = camp / task / ("topo_%05d" % ti)
            tp.mkdir()
            if state != "unstarted":
                (tp / "topology_meta.json").write_text(json.dumps(
                    {"Nn": n_astro, "Na": n_astro if mode == "Full" else 0,
                     "simtime_s": t_total, "mode": mode}))
            for j, events in enumerate(runs):
                write_run(tp, j, events)
    return camp


def quiet(func, *args, **kwargs):
    """func(...) with its prints swallowed; returns (value, what it printed)."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
        value = func(*args, **kwargs)
    return value, buf.getvalue()


def table_of(camp: Path, workers=1):
    jobs = ai.list_jobs(camp, ai.ci.scan_tree(camp))
    return quiet(ai.build_table, jobs, workers)[0]


def summary_of(camp: Path):
    tree = ai.ci.scan_tree(camp)
    table, problems = table_of(camp)
    return ai.summarize(table, tree, problems, ai.AstroInspectConfig())


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    with tempfile.TemporaryDirectory() as tmp:
        camp = build_campaign(Path(tmp))
        table, problems = table_of(camp)
        s = summary_of(camp)
    assert problems == [], problems
    keys = list(zip(table["task"], table["topo_idx"], table["iter_idx"]))
    assert keys == sorted(EXPECTED), keys
    for key, row in zip(keys, table.itertuples()):
        n_ev, n_win, r, p, silent = EXPECTED[key]
        assert (row.n_events, row.n_events_window) == (n_ev, n_win), (key, row)
        # one float64 quotient, evaluated in another order: 1e-12 relative is roundoff
        assert abs(row.astro_rate_win_hz - r) <= 1e-12 * r, (key, row.astro_rate_win_hz, r)
        assert abs(row.astro_frac_active - p) <= 1e-12 * p, (key, row.astro_frac_active, p)
        assert bool(row.astro_silent) is silent, (key, row.astro_frac_active)
    assert s["runs_analysed"] == 10 and s["runs_in_partial_topologies"] == 2, s
    assert s["topologies"] == {"complete": 3, "partial": 1, "unstarted": 1, "unknown": 0}, s["topologies"]
    got = {k: v["n"] for k, v in s["classes"].items()}
    assert got == {"astro_silent": 6, "no_event": 2, "astro_active": 4}, got
    assert s["n_astro"] == [20, 108] and s["simtime_s"] == [30.0, 180.0], (s["n_astro"], s["simtime_s"])


def brute_force(events, n_astro, t_total):
    """Events, events at t >= 2 s, r and p of one run, counted one by one."""
    per_cell = {}
    for t, a in events:
        if float(np.float32(t)) >= 2.0:             # the npz holds float32 times
            per_cell[a] = per_cell.get(a, 0) + 1
    n_win = sum(per_cell.values())
    return len(events), n_win, n_win / (n_astro * (t_total - 2.0)), len(per_cell) / n_astro


def test_reference():
    rng = np.random.default_rng(SEED)
    below2 = float(np.nextafter(np.float32(2.0), np.float32(0.0)))
    design = []
    for c, (n_astro, t_total) in enumerate(((108, 180.0), (104, 180.0), (7, 20.0))):
        runs = []
        for _ in range(200):
            n_ev = int(rng.integers(0, 4 * n_astro))
            cells = rng.integers(0, max(1, int(rng.integers(1, n_astro + 1))), n_ev)
            times = rng.uniform(0.0, t_total * 0.9999, n_ev)
            times[rng.random(n_ev) < 0.05] = 2.0
            times[rng.random(n_ev) < 0.05] = below2
            runs.append([(float(t), int(a)) for t, a in zip(times, cells)])
        design.append(("sweep_c%d_task0000" % c, 200, n_astro, t_total, [(0, "complete", runs)]))
    with tempfile.TemporaryDirectory() as tmp:
        table, problems = table_of(build_campaign(Path(tmp), design))
    assert problems == [] and len(table) == 600, (problems[:2], len(table))
    want = [brute_force(ev, d[2], d[3]) for d in design for ev in d[4][0][2]]
    for row, (n_ev, n_win, r, p) in zip(table.itertuples(), want):
        assert (row.n_events, row.n_events_window) == (n_ev, n_win), row
        assert abs(row.astro_rate_win_hz - r) <= 1e-12 * r, (row, r)    # float64 roundoff
        assert abs(row.astro_frac_active - p) <= 1e-12 * p, (row, p)
        assert bool(row.astro_silent) is (p < 0.1), (row, p)
    assert 0 < int(table["astro_silent"].sum()) < 600       # both classes occur


def test_convergence():
    raise unittest.SkipTest("not a discretisation")


def test_invariants():
    with tempfile.TemporaryDirectory() as tmp:
        camp = build_campaign(Path(tmp))
        s = summary_of(camp)
        table, _ = table_of(camp)
    n, c = s["runs_analysed"], s["classes"]
    assert c["astro_silent"]["n"] + c["astro_active"]["n"] == n
    assert c["no_event"]["n"] <= c["astro_silent"]["n"]
    h = s["histograms"]["log10_rate"]
    assert sum(h["astro_silent"]) + sum(h["astro_active"]) + h["n_zero_rate"] + h["n_outside"] == n, h
    assert len(h["edges"]) == 51 == len(h["astro_silent"]) + 1
    h = s["histograms"]["frac_active"]
    assert sum(h["astro_silent"]) == c["astro_silent"]["n"] and sum(h["astro_active"]) == c["astro_active"]["n"]
    # 0.1 is a bin edge: no silent run at or above it, no active run below it
    assert sum(h["astro_silent"][2:]) == 0 and sum(h["astro_active"][:2]) == 0, h
    assert (table["n_events_window"] <= table["n_events"]).all()


def test_decided_rule():
    cfg = ai.AstroInspectConfig()
    assert cfg.t_skip_s == 2.0 and cfg.silent_frac_active == 0.1, cfg   # D-026
    assert (cfg.t_skip_s, cfg.silent_frac_active) == (ai.ra.CFG["t_skip"], ai.ra.CFG["silent_frac_active"])


def test_contract():
    with tempfile.TemporaryDirectory() as tmp:
        camp = build_campaign(Path(tmp))
        before = sorted(str(p) for p in camp.rglob("*"))
        out = Path(tmp) / "out"
        rc, printed = quiet(ai.main, [str(camp), "--out", str(out)])
        assert rc == 0, printed
        assert sorted(p.name for p in out.iterdir()) == FILES, list(out.iterdir())
        assert sorted(str(p) for p in camp.rglob("*")) == before      # the campaign is untouched
        s = json.loads((out / "astro_summary.json").read_text())
        report = (out / "astro_report.txt").read_text()
        table = pd.read_csv(out / "astro_runs.csv.gz")
        assert (out / "fig_astro_activity.png").stat().st_size > 5000
    assert list(table.columns) == list(ai.COLUMNS) + ["astro_silent"], list(table.columns)
    assert len(table) == 10 and int(table["astro_silent"].sum()) == 6
    assert report.strip() in printed
    for text in ("10 analysed", "2 of partial topologies", "60.00 %", "20.00 %", "40.00 %", "plateau"):
        assert text in report, (text, report)
    ps = ai.AstroInspectConfig().quantiles
    r = np.array([EXPECTED[k][2] for k in sorted(EXPECTED)])
    active = np.array([not EXPECTED[k][4] for k in sorted(EXPECTED)])
    for name, sel in (("all", np.ones(10, bool)), ("astro_active", active)):
        got = [s["quantiles"][name]["astro_rate_win_hz"][f"{p:g}"] for p in ps]
        # interpolation between values that carry one roundoff each: 1e-12 relative
        np.testing.assert_allclose(got, np.quantile(r[sel], ps), rtol=1e-12, atol=0)


def test_determinism():
    design = [("sweep_x_task%04d" % k, 2, 108, 180.0,
               [(ti, "complete", [one_each(ti + k, 9.0), one_each(20, 9.0)]) for ti in range(9)])
              for k in range(3)]
    with tempfile.TemporaryDirectory() as tmp:
        camp = build_campaign(Path(tmp), design)
        one, _ = table_of(camp, workers=1)
        three, _ = table_of(camp, workers=3)
    assert len(one) == 54
    pd.testing.assert_frame_equal(one, three, check_exact=True)


def test_edge_cases():
    with tempfile.TemporaryDirectory() as tmp:
        camp = build_campaign(Path(tmp))
        tp = camp / "sweep_intel_task0000" / "topo_00001"
        data = (tp / "iter_00000.npz").read_bytes()
        (tp / "iter_00000.npz").write_bytes(data[:len(data) // 2])      # cut in transfer
        (tp / "iter_00001.npz").unlink()                                # sidecar without npz
        write_run(tp, 2, [(5.0, 108)])                                  # no such astrocyte
        write_run(tp, 3, [(float("nan"), 0)])                           # time not finite
        s = summary_of(camp)
        assert s["runs_analysed"] == 6 and s["runs_unreadable"] == 4, s
        assert [Path(p[0]).name for p in s["problems"]] == ["iter_%05d.npz" % j for j in range(4)], s["problems"]
        report = ai.format_report(s)
        assert "4 unreadable" in report and "iter_00000.npz" in report, report
        (camp / "sweep_cpu_task0000" / "topo_00000" / "topology_meta.json").write_text("{")
        s = summary_of(camp)                                            # both runs of that topology
        assert s["runs_analysed"] == 4 and s["runs_unreadable"] == 6, s
    with tempfile.TemporaryDirectory() as tmp:                          # completeness not judged: kept
        camp = build_campaign(Path(tmp))
        (camp / "sweep_cpu_task0000" / "job_args.json").unlink()
        s = summary_of(camp)
        assert s["topologies"]["unknown"] == 1 and s["runs_analysed"] == 10, s["topologies"]
    with tempfile.TemporaryDirectory() as tmp:                          # not one event anywhere
        camp = build_campaign(Path(tmp), [("sweep_x_task0000", 2, 108, 180.0, [(0, "complete", [[], []])])])
        rc, printed = quiet(ai.main, [str(camp), "--out", str(Path(tmp) / "o")])
        assert rc == 0 and "astro-active runs: none" in printed, printed
        assert (Path(tmp) / "o" / "fig_astro_activity.png").is_file()
    with tempfile.TemporaryDirectory() as tmp:
        camp = build_campaign(Path(tmp), mode="Neuronal")
        rc, printed = quiet(ai.main, [str(camp)])
        assert rc == 2 and "mode Neuronal, Na 0: no astrocytes" in printed, printed
        (Path(tmp) / "empty").mkdir()
        rc, printed = quiet(ai.main, [str(Path(tmp) / "empty")])
        assert rc == 2 and "no topology" in printed, printed
        rc, printed = quiet(ai.main, [str(Path(tmp) / "missing")])
        assert rc == 2 and "not found" in printed, printed


def run_job(env_extra, **kwargs):
    env = {k: v for k, v in os.environ.items() if not k.startswith("PBS_")}
    env.update({"REPO_DIR": str(HERE), "SKIP_CONDA": "1", "WORKERS": "2",
                "PATH": os.path.dirname(sys.executable) + os.pathsep + env.get("PATH", "")})
    env.update(env_extra)
    return subprocess.run(["bash", str(JOB)], cwd=str(HERE), env=env, capture_output=True, text=True, **kwargs)


def test_job_script():
    if shutil.which("bash") is None:
        raise unittest.SkipTest("bash not available")
    r = subprocess.run(["bash", "-n", str(JOB)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    with tempfile.TemporaryDirectory() as tmp:
        camp, out = build_campaign(Path(tmp)), Path(tmp) / "job_out"
        dry = run_job({"DRYRUN": "1", "CAMPAIGN": str(camp), "OUT": str(out)})
        assert dry.returncode == 0 and "tasks    : 2 sweep folders" in dry.stdout, dry.stdout + dry.stderr
        assert "nothing was run" in dry.stdout and not out.exists(), dry.stdout
        real = run_job({"CAMPAIGN": str(camp), "OUT": str(out), "PBS_JOBID": "1.test", "PBS_NCPUS": "3"})
        assert real.returncode == 0, real.stdout + real.stderr
        assert "3 process(es)" in real.stdout and "10 analysed" in real.stdout, real.stdout
        assert sorted(p.name for p in out.iterdir()) == FILES, list(out.iterdir())
        gone = run_job({"CAMPAIGN": str(Path(tmp) / "nowhere")})
        assert gone.returncode == 2 and "not found" in gone.stderr, gone.stderr
        bare = run_job({"REPO_DIR": tmp, "CAMPAIGN": str(camp)})
        assert bare.returncode == 2 and "lacks astro_inspect.py" in bare.stderr, bare.stderr


# A stand-in for `module` and conda, so that the job's real activation block
# runs. Its `conda activate` overwrites the names the job reads before the
# activation, as conda's own activation scripts did to job 2100916 on
# 2026-11-19 (SPEC Block 14).
FAKE_CONDA_SH = r"""
conda() {
    case "$1" in
        activate)
            export CONDA_PREFIX="@ENV@"
            export BUILD=x86_64-conda-linux-gnu HOST=x86_64-conda-linux-gnu
            OUT=/nonexistent/out; CAMPAIGN=/nonexistent; DRYRUN=1; REPO_DIR=/nonexistent
            CONDA_ENV=/nonexistent; WORKERS=0; PBS_NCPUS=0; NCPUS=0; f=/nonexistent
            ;;
        deactivate) : ;;
    esac
}
"""


def test_job_env_clobber():
    if shutil.which("bash") is None:
        raise unittest.SkipTest("bash not available")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        base, env_dir, out = tmp / "fakeconda", tmp / "fakeenv", tmp / "job_out"
        (base / "bin").mkdir(parents=True)
        (base / "etc" / "profile.d").mkdir(parents=True)
        (env_dir / "bin").mkdir(parents=True)
        os.symlink(sys.executable, env_dir / "bin" / "python")
        (base / "etc" / "profile.d" / "conda.sh").write_text(FAKE_CONDA_SH.replace("@ENV@", str(env_dir)))
        conda_bin, module_bin = base / "bin" / "conda", base / "bin" / "module"
        conda_bin.write_text('#!/bin/sh\n[ "$1" = info ] && [ "$2" = --base ] && echo "%s"\n' % base)
        module_bin.write_text("#!/bin/sh\nexit 0\n")
        for p in (conda_bin, module_bin):
            p.chmod(0o755)
        camp = build_campaign(tmp)
        env = {k: v for k, v in os.environ.items()
               if not k.startswith(("PBS_", "BASH_FUNC_", "CONDA", "BUILD", "HOST", "SKIP_CONDA"))}
        env.update({"REPO_DIR": str(HERE), "CAMPAIGN": str(camp), "OUT": str(out), "WORKERS": "2",
                    "PATH": str(base / "bin") + os.pathsep + "/usr/bin" + os.pathsep + "/bin"})
        r = subprocess.run(["bash", str(JOB)], cwd=str(HERE), env=env, capture_output=True, text=True)
        assert r.returncode == 0, r.stdout + r.stderr
        assert "[env] %s" % (env_dir / "bin" / "python") in r.stdout, r.stdout
        assert "10 analysed" in r.stdout, r.stdout
        assert sorted(p.name for p in out.iterdir()) == FILES, list(out.iterdir())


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
