"""Smoke test for the replays of a hierarchy's sets file -- SPEC Block 23 and
Block 15, amendment 5: replay_sets.py on hier_parameter_sets.csv (one run per
set, the wells first), the range jobs of submit_replay.sh and
launch_window_replays.sh.

No numerical algorithm: the oracles are exactness (the plan and the sidecars
bit for bit against the file), the test's own table of windows, the refusals
and the scripts under a stub qsub. The hierarchy's two files are built here in
the columns SBI's look_hier.py writes (read on 2026-12-22, sci/coarse 41e0d9c),
with the structure of DUP15 DIV 35: 16 wells, 46 regions, 276 windows, 292 sets
(276 windows, then 16 wells), 29 window sets with U_0_sr above 0.7, 7 wells
whose vector is one of their windows'. Everything is written in a temporary
folder.

Checks
    test_known_answer   the plan of the 292 sets: wells 0..15, then the windows
                        in file order; every vector and conn_prob bit for bit;
                        each window's (well, subregion, window_idx) against the
                        test's table; the 29 sets above 0.7 kept as given; equal
                        vectors keep their own run (different seed_master); a
                        37-column file gets g_sic at the nominal value
    test_reference      the launcher's four sha256 are those of
                        HANDOFF_2026-12-12_..._n02_facts.md section 7; its
                        MEA_ARGS default is simulate_windows.sh's; the plan of
                        a first-look file has none of the new keys
    test_convergence    skipped: not a discretisation
    test_ranges         run --range with a stub sweep runs exactly its vectors;
                        the array tasks of submit_replay.sh cover the range once
                        each, for several sizes; bad ranges refuse; a range job
                        exits with the run's status and runs no verify
    test_edge_cases     refusals: set_id not <level>:<node>; an unknown level; a
                        window without its row; another cls; a wrong n_used;
                        n_seeds not constant; a gap in params37_*; a level the
                        file lacks; a class without a name; hierarchy options
                        on a first-look file
    test_launcher       with a stub qsub: DRYRUN (no submission, no campaign);
                        a launch (three submissions in order, their
                        dependencies, the code copy's sha256, the plan's
                        lib_dir); depend=after refused by qsub; an existing
                        campaign; a changed pipeline file; ALLOW_OTHER_CODE
    test_bytes          bash -n, ASCII, zero CR bytes
    test_sim            --sim only (Brian2, a C++ compiler; 120 um, 2 s): two
                        wells and one window with U_0_sr > 0.7 through
                        submit_replay.sh, then submit_windows_post.sh: every
                        run ok, params exact, a virtual-MEA file each

Run (in hpc/Phenomenological_finalv1/LindaColloDUP/ of a clone)
    python3 smoke_test_window_replays.py          # about 1 min
    python3 smoke_test_window_replays.py --sim    # about 3 min
Exit code 1 if any check failed, errored or is still TODO. Pure ASCII.
"""
from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import replay_sets as R                     # noqa: E402
import smoke_test_replay as SR              # noqa: E402  (its helpers and its runner)

SR.__dict__["__file__"] = __file__          # the runner prints this file's name
RUN_SIM = "--sim" in sys.argv
_TMP = SR._TMP / "windows"
_TMP.mkdir()
CLASSES = ("plate1481", "plate2013", "plate2816")
CLS_OF = {w: (0 if w <= 4 else 1 if w <= 10 else 2) for w in range(1, 17)}
HI = 29                                     # window sets with U_0_sr above n02's bound
UNIT = {"Sigma": "mV", "gbarA": "nS", "tauA": "ms", "U_0_ar": "_dimensionless_", "U_max": "1_ms",
        "U_0_sr": "_dimensionless_", "Omega_f_sr": "1_s", "Omega_f_ar": "1_s", "Omega_d": "1_s",
        "g_ampa": "nS", "g_nmda": "nS", "delta_gA": "nS", "x0": "_dimensionless_"}
AXES = tuple(UNIT)
WINDOWS = [(w, s, j) for w in range(1, 17) for s in range(1 if w == 1 else 3) for j in range(6)]
N02_FIXED = {"VA": -48.0, "VR": -58.2, "I_inj": 4.0}
_CACHE = {}


# --------------------------------------------------------------- the two files ---

def _cell(x):
    """look_vectors._cell: bool True/False, int, float repr."""
    if isinstance(x, (bool, np.bool_)):
        return str(bool(x))
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    if isinstance(x, (float, np.floating)):
        return repr(float(x))
    return str(x)


def _write(path, columns, rows):
    with open(path, "w", newline="") as fh:
        wr = csv.writer(fh, lineterminator="\n")
        wr.writerow(columns)
        for r in rows:
            wr.writerow([_cell(x) for x in r])


def make_hier(folder: Path, seed=SR.SEED):
    """hier_parameter_sets.csv and hier_windows.csv in `folder`; returns
    {set_id: (vector (38,), conn_prob)} as written."""
    lib = SR.library()
    rng = np.random.default_rng(seed)
    names, log = lib.param_names, set(lib.log_idx)
    base = np.array(lib.nominal, float)
    for k, v in N02_FIXED.items():
        base[names.index(k)] = v
    box = {"Sigma": (1.0, 15.0), "gbarA": (0.01, 10.0), "tauA": (3.0, 20000.0), "U_0_ar": (1e-4, 0.05),
           "U_max": (0.1, 1.0), "U_0_sr": (0.01, 0.7), "Omega_f_sr": (0.1, 4.5), "Omega_f_ar": (0.1, 4.5),
           "Omega_d": (0.02, 4.5), "g_ampa": (0.01, 10.0), "g_nmda": (0.01, 30.0),
           "delta_gA": (0.005, 30.0), "x0": (0.05, 0.5)}

    def draw():
        v = base.copy()
        for a in AXES:
            lo, hi = box[a]
            u = rng.random()
            v[names.index(a)] = (lo + u * (hi - lo) if a == "Sigma"
                                 else float(np.exp(np.log(lo) + u * (np.log(hi) - np.log(lo)))))
        return v, float(rng.uniform(0.01, 0.4))

    win = [draw() for _ in WINDOWS]
    high = sorted(rng.choice(len(WINDOWS), HI, replace=False).tolist())
    for i in high:
        win[i][0][names.index("U_0_sr")] = float(rng.uniform(0.7001, 0.999))
    wells = {}
    for w in range(1, 17):
        mine = [i for i, x in enumerate(WINDOWS) if x[0] == w and i not in high]
        wells[w] = win[mine[0]] if w <= 7 else draw()          # 7 wells share a window's vector
    cols = (["set_id", "level", "node", "group", "cls", "control", "n_used", "n_seeds", "joint",
             "joint_per_window"] + ["u_" + a for a in AXES + ("conn_prob",)]
            + ["%s_%s" % (a, UNIT[a]) for a in AXES] + ["conn_prob_1"]
            + ["theta37_%d" % k for k in range(38)] + ["params37_%d" % k for k in range(38)]
            + ["outside_reference_box"])
    rows, truth = [], {}

    def add(level, node, group, cls, n_used, v, c):
        th = [float(np.log(v[k])) if (k in log and k != 0) else float(v[k]) for k in range(38)]
        out = "U_0_sr" if v[names.index("U_0_sr")] > 0.7 else ""
        rows.append(["%s:%s" % (level, node), level, node, group, cls, False, n_used, 1, 12.5, 12.5]
                    + [0.5] * 14 + [v[names.index(a)] for a in AXES] + [c] + th + v.tolist() + [out])
        truth["%s:%s" % (level, node)] = (v.copy(), c)

    for i, (w, _s, _j) in enumerate(WINDOWS):
        add("window", "row=%d" % i, w - 1, CLS_OF[w], 1, *win[i])
    for w in range(1, 17):
        add("well", "well=%d" % w, w - 1, CLS_OF[w], sum(1 for x in WINDOWS if x[0] == w), *wells[w])
    folder.mkdir(parents=True, exist_ok=True)
    _write(folder / "hier_parameter_sets.csv", cols, rows)
    _write(folder / "hier_windows.csv",
           ["row", "cls", "well", "subregion", "rep_group", "window_idx", "contaminated", "gate_T",
            "gate_p", "flag", "used"] + ["m_" + a for a in AXES + ("conn_prob",)],
           [[i, CLS_OF[w], w, s, w, j, False, 0.5, 0.9, False, True] + [0.5] * 14
            for i, (w, s, j) in enumerate(WINDOWS)])
    return truth


def hier():
    if "hier" not in _CACHE:
        d = _TMP / "hier"
        _CACHE["hier"] = (d, make_hier(d))
    return _CACHE["hier"]


def n02_lib() -> Path:
    """The root pipeline with the three patches, as the launcher builds it."""
    if "n02" not in _CACHE:
        d = SR.build_folder(_TMP / "n02lib")
        r = subprocess.run([sys.executable, str(HERE / "apply_n02_ranges_patch.py")], cwd=str(d),
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stdout + r.stderr
        _CACHE["n02"] = d
    return _CACHE["n02"]


def plan_of(sets_dir: Path, **kw):
    kw.setdefault("class_names", CLASSES)
    kw.setdefault("levels", ("well", "window"))
    return R.build_plan(str(sets_dir / "hier_parameter_sets.csv"), str(n02_lib()), str(_TMP / "out"),
                        "t", 5000, **kw)


# ---------------------------------------------------------------------- checks ---

def test_known_answer():
    d, truth = hier()
    plan = plan_of(d)
    vecs, sets = plan["vectors"], plan["sets"]
    assert len(vecs) == 292 and plan["n_seeds"] == 1 and plan["merge"] is False
    want = ["well:well=%d" % w for w in range(1, 17)] + ["window:row=%d" % i for i in range(276)]
    assert [v["set_ids"] for v in vecs] == [[s] for s in want]
    assert plan["level_ranges"] == {"well": [0, 16], "window": [16, 292]}
    for v in vecs:
        p, c = truth[v["set_ids"][0]]
        assert np.array_equal(np.array(v["params"]), p) and v["conn_prob"] == c, v["set_ids"]
        assert v["seed_master"] == 5000 + v["vector_idx"]
        frozen = dict(x.split("=") for x in v["freeze"].split(","))
        assert float(frozen["U_0_sr"]) == p[7] and float(frozen["g_sic"]) == p[37]
    assert [s["set_id"] for s in sets] == want
    for s in sets[16:]:
        i = int(s["set_id"].split("=")[1])
        assert (s["well"], s["source_subregion"], s["source_window_idx"]) == WINDOWS[i], s
        assert s["kind"] == "window" and s["condition"] == CLASSES[CLS_OF[s["well"]]]
    for s in sets[:16]:
        assert (s["source_subregion"], s["source_window_idx"], s["kind"]) == (-1, -1, "well"), s
    out = plan["outside_reference_box"]
    above = [v["set_ids"][0] for v in vecs if v["params"][7] > 0.7]
    assert sorted(out) == sorted(above) and len(above) == HI and set(out.values()) == {"U_0_sr"}
    pairs = {}
    for v in vecs:
        pairs.setdefault(tuple(v["params"]) + (v["conn_prob"],), []).append(v)
    twins = [x for x in pairs.values() if len(x) > 1]
    assert len(twins) == 7 and all(len({v["seed_master"] for v in x}) == len(x) for x in twins)
    text = "\n".join(R.plan_summary(plan))
    for needle in ("runs           : 292 vectors x 1 seeds = 292", "29 set(s) U_0_sr 29",
                   "(292 rows; sha256", "vectors        : 292 (one per set)",
                   "(14 set(s) share theirs)", "range well=0:16", "range window=16:292"):
        assert needle in text, needle + "\n" + text
    # file order when no level is named; only the wells when only they are
    assert plan_of(d, levels=None)["level_ranges"] == {"window": [0, 276], "well": [276, 292]}
    only = plan_of(d, levels=("well",))
    assert len(only["vectors"]) == 16 and only["n_rows_file"] == 292      # the file's rows (final check F3)
    # a flagged window: kept, and said so
    df = pd.read_csv(d / "hier_parameter_sets.csv", float_precision="round_trip", dtype=str)
    w = pd.read_csv(d / "hier_windows.csv", dtype=str)
    f = _TMP / "flagged"
    f.mkdir()
    df.loc[df["set_id"] == "window:row=3", "n_used"] = "0"
    df.loc[df["set_id"] == "well:well=1", "n_used"] = "5"
    w.loc[3, "used"] = "False"
    df.to_csv(f / "hier_parameter_sets.csv", index=False)
    w.to_csv(f / "hier_windows.csv", index=False)
    rel = {s["set_id"]: s["reliability"] for s in plan_of(f)["sets"]}
    assert rel["window:row=3"] == R.NOT_USED and rel["window:row=4"] == "" and rel["well:well=1"] == ""
    # n01's layout: 37 values, g_sic appended at the nominal
    g = _TMP / "n01layout"
    g.mkdir()
    df = pd.read_csv(d / "hier_parameter_sets.csv", dtype=str)
    df.drop(columns=["theta37_37", "params37_37"]).to_csv(g / "hier_parameter_sets.csv", index=False)
    shutil.copy(d / "hier_windows.csv", g)
    p37 = plan_of(g)
    nom = float(SR.library().nominal[37])
    assert all(v["params"][37] == nom and v["params"][:37] == u["params"][:37]
               for v, u in zip(p37["vectors"], vecs))


def test_reference():
    text = (HERE / "launch_window_replays.sh").read_text()
    block = re.search(r'^N02_SHA="(.*?)"', text, re.M | re.S).group(1)
    ours = dict(reversed(x.split()) for x in block.splitlines())
    doc = HERE.parents[2] / "docs" / "project" / "HANDOFF_2026-12-12_ANN_reply_to_SBI_n02_facts.md"
    if not doc.is_file():
        raise unittest.SkipTest("no %s" % doc)
    table = dict((m.group(1), m.group(2)) for m in
                 re.finditer(r"^\| `([A-Za-z_.]+)`[^|]*\| `([0-9a-f]{64})`", doc.read_text(encoding="utf-8"), re.M))
    assert len(ours) == 4 and all(table[k] == v for k, v in ours.items()), (ours, table)
    pat = r'^MEA_ARGS="\$\{MEA_ARGS:-"(.*?)"\}"'
    other = (HERE / "simulate_windows.sh").read_text()
    assert re.search(pat, text, re.M).group(1) == re.search(pat, other, re.M).group(1)
    look = R.build_plan(str(SR.sets_file()), str(SR.lib_folder()), str(_TMP / "o2"), "t", 0)
    new = {"sets_format", "windows_csv", "windows_csv_sha256", "merge", "outside_reference_box",
           "level_ranges"}
    assert not new & set(look) and look["n_seeds"] == 2 and len(look["vectors"]) == 56


def test_convergence():
    raise unittest.SkipTest("not a discretisation")


def _stub_plan(name, **env):
    """A plan of the 292 sets against the stub library; returns (path, plan)."""
    d, _ = hier()
    lib = SR.stub_lib(_TMP / (name + "_lib"))
    out = _TMP / name
    plan = R.build_plan(str(d / "hier_parameter_sets.csv"), str(lib), str(out), name, 7000,
                        class_names=CLASSES, levels=("well", "window"))
    return Path(R.write_plan(plan, str(out))), plan


def test_ranges():
    path, plan = _stub_plan("ranges")
    calls = _TMP / "ranges_calls.txt"
    os.environ["STUB_CALLS"] = str(calls)
    try:
        rc = R.main(["run", "--plan", str(path), "--range", "14:19", "--jobs", "3"])
        assert rc == 0
        done = sorted(p.name for p in path.parent.glob("sweep_replay_task*"))
        assert done == [R.SWEEP_DIR_FMT % k for k in range(14, 19)], done
        for bad in ("5", "5:5", "6:5", "0:293", "-1:3", "a:b", ""):
            assert R.main(["run", "--plan", str(path), "--range=" + bad]) == 1, bad
        assert len(list(path.parent.glob("sweep_replay_task*"))) == 5
        # the job: every vector of [from, to) in exactly one task
        env = {k: v for k, v in os.environ.items() if not k.startswith("PBS_")}
        env.update(SKIP_CONDA="1", ROADMAP_DISABLE="1", REPO_DIR=str(HERE), PLAN=str(path),
                   LIB_DIR=plan["lib_dir"], JOBS="2", DRYRUN="1")
        for lo, hi, chunk in ((0, 16, 16), (16, 292, 46), (16, 292, 48), (16, 292, 138), (3, 4, 1)):
            seen = []
            n = (hi - lo + chunk - 1) // chunk
            for i in range(n):
                e = dict(env, RANGE_FROM=str(lo), RANGE_TO=str(hi), CHUNK=str(chunk))
                if n > 1:
                    e["PBS_ARRAY_INDEX"] = str(i)
                r = subprocess.run(["bash", str(HERE / "submit_replay.sh")], env=e, text=True,
                                   capture_output=True)
                assert r.returncode == 0, r.stderr
                a, b = re.search(r"--range (\d+):(\d+) ", r.stdout).groups()
                assert "verify" not in r.stdout
                seen += list(range(int(a), int(b)))
            assert seen == list(range(lo, hi)), (lo, hi, chunk)
        over = subprocess.run(["bash", str(HERE / "submit_replay.sh")], text=True, capture_output=True,
                              env=dict(env, RANGE_FROM="0", RANGE_TO="16", CHUNK="16", PBS_ARRAY_INDEX="1"))
        assert over.returncode == 2 and "no vector" in over.stderr, over.stderr
        part = subprocess.run(["bash", str(HERE / "submit_replay.sh")], text=True, capture_output=True,
                              env=dict(env, RANGE_FROM="0", RANGE_TO="16"))
        assert part.returncode == 2, part.stdout + part.stderr
        # the exit status is the run's, without a verify
        e = dict(env, RANGE_FROM="20", RANGE_TO="22", CHUNK="2", DRYRUN="0")
        ok = subprocess.run(["bash", str(HERE / "submit_replay.sh")], env=e, text=True, capture_output=True)
        assert ok.returncode == 0 and "vectors 20 to 21: run exit 0" in ok.stdout, ok.stdout + ok.stderr
        assert "verify" not in ok.stdout and not (path.parent / R.INDEX_NAME).exists()
        e = dict(e, RANGE_FROM="22", RANGE_TO="24", STUB_PARTIAL="1")
        ko = subprocess.run(["bash", str(HERE / "submit_replay.sh")], env=e, text=True, capture_output=True)
        assert ko.returncode == 1 and "run exit 1" in ko.stdout, ko.stdout + ko.stderr
    finally:
        os.environ.pop("STUB_CALLS", None)


def _edited(name, edit_sets=None, edit_win=None):
    d, _ = hier()
    out = _TMP / ("edit_" + name)
    out.mkdir()
    s = pd.read_csv(d / "hier_parameter_sets.csv", dtype=str, keep_default_na=False)
    w = pd.read_csv(d / "hier_windows.csv", dtype=str, keep_default_na=False)
    s = edit_sets(s) if edit_sets else s
    w = edit_win(w) if edit_win else w
    s.to_csv(out / "hier_parameter_sets.csv", index=False)
    w.to_csv(out / "hier_windows.csv", index=False)
    return out


def _set(col, i, v):
    def f(df):
        df.loc[i, col] = v
        return df
    return f


def test_edge_cases():
    ref = SR.expect_refusal
    ref(lambda: plan_of(_edited("id", _set("set_id", 5, "window:row=6x"))), "is not <level>:<node>", "set_id")

    def lev(df):
        df.loc[5, ["set_id", "level", "node"]] = ["patch:row=5", "patch", "row=5"]
        return df
    ref(lambda: plan_of(_edited("lev", lev), levels=None), "level 'patch' is not one of", "level")
    ref(lambda: plan_of(_edited("norow", None, lambda w: w[w["row"] != "7"])), "no window of it", "no row")
    ref(lambda: plan_of(_edited("cls", None, _set("cls", 9, "2"))), "cls 0, its windows", "cls")
    ref(lambda: plan_of(_edited("used", None, _set("used", 9, "False"))), "not of one run", "n_used")
    ref(lambda: plan_of(_edited("seeds", _set("n_seeds", 9, "2"))), "n_seeds is not one", "n_seeds")
    ref(lambda: plan_of(_edited("gap", lambda s: s.drop(columns=["params37_12"]))), "params37_", "gap")
    ref(lambda: plan_of(_edited("dup", None, _set("row", 9, "8"))), "repeated rows", "repeated row")
    ref(lambda: plan_of(_edited("nan", _set("params37_4", 9, "nan"))), "non-finite", "nan")
    ref(lambda: plan_of(_edited("conn", _set("conn_prob_1", 9, "0.0"))), "is not in (0, 1]", "conn")
    ref(lambda: plan_of(_edited("scale", _set("theta37_4", 9, "300.0"))), "theta check", "theta scale")
    ref(lambda: plan_of(hier()[0], levels=("well", "region")), "each must be one of", "absent level")
    ref(lambda: plan_of(hier()[0], class_names=CLASSES[:2]), "has no name in --class_names", "names")
    ref(lambda: plan_of(hier()[0], windows_csv="/nonexistent.csv"), "does not exist", "no windows table")
    ref(lambda: R.build_plan(str(SR.sets_file()), str(SR.lib_folder()), str(_TMP / "o3"), "t", 0,
                             levels=("well",)), "for a hierarchy's sets file", "options on a look file")


QSUB = r'''#!/bin/bash
echo "$*" >> "$QSUB_LOG"
if [ -n "${QSUB_NO_AFTER:-}" ] && printf '%s' "$*" | grep -q 'depend=after:'; then
    echo "qsub: illegal -W value" >&2; exit 1
fi
if [ -n "${QSUB_NO_REST:-}" ] && printf '%s' "$*" | grep -q 'wr_windows'; then
    echo "qsub: refused" >&2; exit 1
fi
if [ -n "${QSUB_NO_POST:-}" ] && printf '%s' "$*" | grep -q 'wr_post'; then
    echo "qsub: refused" >&2; exit 1
fi
n=$(wc -l < "$QSUB_LOG")
case " $* " in *" -J "*) echo "$((9000 + n))[].stub" ;; *) echo "$((9000 + n)).stub" ;; esac
'''


def test_launcher():
    root = _TMP / "clone" / "hpc" / "Phenomenological_finalv1"
    folder = root / "LindaColloDUP"
    folder.mkdir(parents=True)
    for f in SR.PIPELINE_FILES:
        shutil.copy(SR.ROOT / f, root / f)
    for f in HERE.iterdir():
        if f.is_file() and f.suffix in (".py", ".sh"):
            shutil.copy(f, folder / f.name)
    (folder / "HPC_main_sweep.py").write_text("raise SystemExit('the folder copy must not be used')\n")
    binn = _TMP / "bin"
    binn.mkdir()
    (binn / "qsub").write_text(QSUB)
    (binn / "qsub").chmod(0o755)
    log = _TMP / "launch_qsub.log"
    scan = _TMP / "ANNtree"
    scan.mkdir()
    env = {k: v for k, v in os.environ.items() if not k.startswith("PBS_")}
    env.update(PATH=str(binn) + os.pathsep + env["PATH"], QSUB_LOG=str(log), HIER_DIR=str(hier()[0]),
               SEED_SCAN_TREE=str(scan))

    def launch(**kw):
        log.write_text("")
        r = subprocess.run(["bash", str(folder / "launch_window_replays.sh")], env=dict(env, **kw),
                           text=True, capture_output=True)
        return r, log.read_text().splitlines()

    camp = folder / "campaign_replay_dup15div35_hier"
    r, q = launch(DRYRUN="1")
    assert r.returncode == 0, r.stdout + r.stderr
    assert not q and not camp.exists() and not list(folder.glob(".window_replays*"))
    assert "code            : campaign n02's (4 of 4 sha256 equal)" in r.stdout
    assert r.stdout.count("[dry run] qsub") == 3 and "in 6 task(s) of up to 46" in r.stdout, r.stdout
    r, q = launch()
    assert r.returncode == 0, r.stdout + r.stderr
    assert len(q) == 3, q
    assert "-N wr_wells" in q[0] and "RANGE_FROM=0,RANGE_TO=16,CHUNK=16" in q[0] and "-J" not in q[0].split()
    assert "ncpus=16" in q[0] and "JOBS=16" in q[0]
    assert "-N wr_windows" in q[1] and "-J 0-5" in q[1] and "depend=after:9001.stub" in q[1], q[1]
    assert "RANGE_FROM=16,RANGE_TO=292,CHUNK=46" in q[1] and "JOBS=48" in q[1]
    assert "-N wr_post" in q[2] and "depend=afterany:9001.stub:9002[].stub" in q[2], q[2]
    assert "submit_windows_post.sh" in q[2] and all("ROADMAP_DISABLE=1" in x for x in q)
    assert "stop all: qdel 9001.stub 9002[].stub 9003.stub" in r.stdout
    plan = R.read_plan(str(camp / R.PLAN_NAME))
    assert plan["lib_dir"] == str((camp / "lib").resolve()) and len(plan["vectors"]) == 292
    text = (HERE / "launch_window_replays.sh").read_text()
    sums = dict(reversed(x.split()) for x in re.search(r'^N02_SHA="(.*?)"', text, re.M | re.S).group(1).splitlines())
    assert all(plan["lib_sha256"][k] == sums[k] for k in R.LIB_HASHED)
    keys = dict(x.split("=", 1) for x in (camp / "windows_post.env").read_text().splitlines())
    assert keys["PLAN"] == str(camp / R.PLAN_NAME) and keys["FIG_ARGS"] == "--no_fig_a --no_fig_b"
    assert "n02's (4 of 4 sha256 equal)" in next(camp.glob("PROVENANCE_*")).read_text()
    r, q = launch()
    assert r.returncode == 4 and "already exists" in r.stderr and not q, r.stderr
    r, q = launch(TAG="noafter", QSUB_NO_AFTER="1")
    assert r.returncode == 0 and len(q) == 4 and "depend" not in q[2], (r.stderr, q)
    assert "WARNING: qsub refused" in r.stderr
    r, q = launch(TAG="nopost", QSUB_NO_POST="1")        # final check F10: the runs go on, their record is written
    assert r.returncode == 4 and "wr_post was not submitted" in r.stderr, r.stderr
    prov = next((folder / "campaign_replay_nopost").glob("PROVENANCE_*")).read_text()
    assert "jobs           : 9001.stub 9002[].stub none" in prov and "n02's (4 of 4" in prov, prov
    assert "stop all: qdel 9001.stub 9002[].stub" in r.stdout
    r, q = launch(TAG="norest", QSUB_NO_REST="1")        # final check S12: so does the wells' job
    assert r.returncode == 4 and "wr_windows was not submitted" in r.stderr and len(q) == 3, (r.stderr, q)
    assert r.stderr.count("  qsub -N wr_windows") == 1 and r.stderr.count("  qsub -N wr_post") == 1, r.stderr
    prov = next((folder / "campaign_replay_norest").glob("PROVENANCE_*")).read_text()
    assert "jobs           : 9001.stub none none" in prov and "stop all: qdel 9001.stub" in r.stdout, prov
    r, q = launch(TAG="big", QUEUE="cfd", WIN_NCPUS="192", DRYRUN="1")
    assert r.returncode == 0 and "-J 0-1" in r.stdout and "CHUNK=138" in r.stdout, r.stdout
    r, q = launch(TAG="one", WIN_NCPUS="192", ROUNDS="2", DRYRUN="1")
    assert r.returncode == 0 and " -J " not in r.stdout and "in 1 task(s) of up to 276" in r.stdout, r.stdout
    for bad in ({"ROUNDS": "0"}, {"TAG": "a b"}, {"LEVELS": "well"}, {"WIN_NCPUS": "x"}):
        r, q = launch(DRYRUN="1", **bad)
        assert r.returncode == 4 and not q, (bad, r.stderr)
    r, q = launch(TAG="gone", HIER_DIR=str(_TMP))
    assert r.returncode == 2 and "missing" in r.stderr and not q
    p = root / "ASD_fun_BD_cpp.py"
    p.write_text(p.read_text() + "\n# changed\n")
    r, q = launch(TAG="changed")
    assert r.returncode == 4 and "is not campaign n02's" in r.stderr and not q, r.stderr
    assert not (folder / "campaign_replay_changed").exists()
    r, q = launch(TAG="changed", ALLOW_OTHER_CODE="1", DRYRUN="1")
    assert r.returncode == 0 and "NOT campaign n02's" in r.stdout


def test_bytes():
    for f in ("launch_window_replays.sh", "submit_replay.sh"):
        r = subprocess.run(["bash", "-n", str(HERE / f)], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
    for f in ("launch_window_replays.sh", "submit_replay.sh", "replay_sets.py",
              "smoke_test_window_replays.py", "APPLY_WINDOW_REPLAYS.txt"):
        SR._check_bytes(HERE / f)


def test_sim():
    if not RUN_SIM:
        raise unittest.SkipTest("compiled runs: pass --sim (Brian2 and a C++ compiler)")
    d, truth = hier()
    out = _TMP / "sim"
    r = subprocess.run([sys.executable, str(HERE / "replay_sets.py"), "plan", "--sets",
                        str(d / "hier_parameter_sets.csv"), "--lib_dir", str(n02_lib()), "--out", str(out),
                        "--tag", "sim", "--seed_base", "100", "--levels", "well,window", "--class_names",
                        ",".join(CLASSES), "--simtime", "2", "--c_max", "120"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    plan = R.read_plan(str(out / R.PLAN_NAME))
    k = [v["vector_idx"] for v in plan["vectors"] if v["params"][7] > 0.7][0]
    env = {a: b for a, b in os.environ.items() if not a.startswith("PBS_")}
    env.update(SKIP_CONDA="1", ROADMAP_DISABLE="1", REPO_DIR=str(HERE), PLAN=str(out / R.PLAN_NAME),
               LIB_DIR=str(n02_lib()), JOBS="2", TMPDIR=str(_TMP))
    for lo, hi in ((0, 2), (k, k + 1)):
        r = subprocess.run(["bash", str(HERE / "submit_replay.sh")], text=True, capture_output=True,
                           env=dict(env, RANGE_FROM=str(lo), RANGE_TO=str(hi), CHUNK=str(hi - lo)))
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    post = out / "windows_post.env"
    post.write_text("PLAN=%s\nCAMPAIGN=%s\nCONDA_ENV=none\nPOST_NCPUS=2\nRECORDINGS=\n"
                    "MEA_ARGS=--n_side 3 --pitch 60 --edge 25 --fs 10110.09\n"
                    "FIG_ARGS=--no_fig_a --no_fig_b\nMEA_DIR=%s\n" % (out / R.PLAN_NAME, out, out / "mea"))
    r = subprocess.run(["bash", str(HERE / "submit_windows_post.sh")], text=True, capture_output=True,
                       env=dict(env, POST_ENV=str(post)))
    assert r.returncode == 1, r.stdout[-2000:] + r.stderr[-2000:]      # 3 of 292 runs exist
    assert "[windows] done: 3 of 292 planned runs ok, 3 MEA files, 0 sweep" in r.stdout, r.stdout[-1500:]
    idx = pd.read_csv(out / R.INDEX_NAME)
    ok = idx[idx["status"] == "ok"]
    assert list(ok["vector_idx"]) == [0, 1, k]
    for _, row in ok.iterrows():
        side = json.loads((out / row["sweep_dir"] / "topo_00000" / "iter_00000.json").read_text())
        p, c = truth[row["set_id"]]
        assert np.array_equal(np.array(side["params"]), p) and side["conn_prob"] == c, row["set_id"]
    assert float(np.array(plan["vectors"][k]["params"])[7]) > 0.7


main = SR.main
SR.__dict__.update({k: v for k, v in list(globals().items()) if k.startswith("test_")})
for _k in [k for k in SR.__dict__ if k.startswith("test_") and k not in globals()]:
    del SR.__dict__[_k]                     # run this file's checks only

if __name__ == "__main__":
    sys.exit(main())
