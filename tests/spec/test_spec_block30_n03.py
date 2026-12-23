"""Spec-derived tests of SPEC Block 30 (campaign lcdup15 n03), written from the
entry, not from the code. Run: python -m pytest tests/spec/test_spec_block30_n03.py -q
RUN_SIM=1 adds the compiled runs (brian2 and a C++ compiler, a few minutes).
Tests marked xfail reproduce findings of
specs/test_reports/2026-12-23_0930_incremental.md."""
import json
import math
import os
import re
import shutil
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lcdup_folder as L  # noqa: E402

FREE13 = {"Sigma", "gbarA", "delta_gA", "tauA", "U_0_ar", "U_max", "U_0_sr", "Omega_f_sr",
          "Omega_f_ar", "Omega_d", "g_ampa", "g_nmda", "x0"}


@pytest.fixture(scope="session")
def folders(tmp_path_factory):
    top = tmp_path_factory.mktemp("lcdup")
    return {s: L.build(top / s, s) for s in ("n01", "n02", "n03")}


# --------------------------------------------------------------- the patch ---

def test_patch_changes_one_line(folders):
    a = (folders["n02"] / "HPC_main_sweep.py").read_bytes().split(b"\n")
    b = (folders["n03"] / "HPC_main_sweep.py").read_bytes().split(b"\n")
    assert len(a) == len(b)
    d = [(x, y) for x, y in zip(a, b) if x != y]
    assert len(d) == 1
    assert d[0][1] == d[0][0].replace(b"(0.05,", b"(0.01,") + b"  " + L.X0_MARK.encode()


def test_registry_after_patch(folders):
    n3, n2 = (L.registry(folders[s], f) for s, f in (("n03", L.N03_FREEZE), ("n02", L.N02_FREEZE)))
    assert n3["names"][17] == "x0"
    # exact: the same decimal literals parsed to float64
    assert n3["box"][17] == [0.01, 0.5] and n2["box"][17] == [0.05, 0.5]
    assert 17 in n3["log"] and n3["log"] == n2["log"]
    # one rounding of log
    assert_allclose(n3["theta"][17], [math.log(0.01), math.log(0.5)], rtol=1e-15)
    keep = [i for i in range(38) if i != 17]
    assert_array_equal(np.array(n3["box"])[keep], np.array(n2["box"])[keep])
    assert set(n3["free"]) == FREE13 and len(n3["free"]) == 13
    nom = dict(zip(n3["names"], n3["nom"]))
    assert (nom["EC50_ampa"], nom["EC50_nmda"], nom["VA"], nom["VR"]) == (6.4, 3.87, -48.0, -58.2)
    nom2 = dict(zip(n2["names"], n2["nom"]))
    assert (nom2["EC50_ampa"], nom2["EC50_nmda"]) == (8.6, 3.0)
    assert {k for k in nom if nom[k] != nom2[k]} == {"EC50_ampa", "EC50_nmda"}


def test_x0_draws_are_log_uniform(folders):
    from scipy.stats import kstest
    n = 2000
    r = L.registry(folders["n03"], L.N03_FREEZE, seed=777, n=n)
    nat, box = np.array(r["nat"]), np.array(r["box"])
    # 1e-12 relative: exp(log(bound)) rounding
    assert np.all(nat >= box[:, 0] - 1e-12 * np.abs(box[:, 0]))
    assert np.all(nat <= box[:, 1] + 1e-12 * np.abs(box[:, 1]))
    x = nat[:, 17]
    # the entry's tolerances: four standard errors of the median and of the fraction
    assert abs(np.median(np.log(x)) - 0.5 * math.log(0.01 * 0.5)) <= 0.175
    assert abs(np.mean(x < 0.05) - 0.4114) <= 0.044
    # whole distribution; fixed seed, p > 1e-3 is a false alarm once in a thousand seeds
    assert kstest(np.log(x), "uniform", args=(math.log(0.01), math.log(50))).pvalue > 1e-3


def _bad_files(good, patched):
    row = re.search(r"^.*# 17 x0.*$", good, re.M).group(0)
    m = re.search(r"^PARAM_BOUNDS\s*=\s*np\.array\(\[.*?^\][^\n]*\n", good, re.M | re.S)
    return {
        "CR bytes": good.replace("\n", "\r\n").encode(),
        "invalid UTF-8": good.encode() + b"# \x97\n",
        "no block": good.replace("PARAM_BOUNDS = np.array([", "PB = np.array([").encode(),
        "two blocks": good.replace(m.group(0), m.group(0) * 2).encode(),
        "row missing": good.replace(row + "\n", "").encode(),
        "row twice": good.replace(row, row + "\n" + row).encode(),
        "another box": good.replace(row, row.replace("0.05", "0.02", 1)).encode(),
        "another upper bound": good.replace(row, row.replace("0.5)", "0.6)", 1)).encode(),
        "target box, no marker": good.replace(row, row.replace("0.05", "0.01", 1)).encode(),
        "marker, registry box": good.replace(row, row + "  " + L.X0_MARK).encode(),
        "marker twice": (patched + "# " + L.X0_MARK + "\n").encode(),
    }


def test_patch_refusals_write_nothing(folders, tmp_path):
    good = (folders["n02"] / "HPC_main_sweep.py").read_text()
    patched = (folders["n03"] / "HPC_main_sweep.py").read_text()
    for name, raw in _bad_files(good, patched).items():
        d = tmp_path / name.replace(" ", "_").replace(",", "")
        d.mkdir()
        f = d / "HPC_main_sweep.py"
        f.write_bytes(raw)
        for opt in ([], ["--check"]):
            r = L.run([sys.executable, L.PKG / "apply_n03_x0_patch.py", "--file", f, *opt], d)
            assert r.returncode == 1 and "REFUSED" in r.stdout, (name, opt, r.stdout, r.stderr)
            assert f.read_bytes() == raw and os.listdir(d) == ["HPC_main_sweep.py"], name


def test_patch_restores_when_the_result_does_not_compile(folders, tmp_path):
    f = tmp_path / "HPC_main_sweep.py"
    raw = (folders["n02"] / "HPC_main_sweep.py").read_bytes() + b"def broken(:\n"
    f.write_bytes(raw)
    r = L.run([sys.executable, L.PKG / "apply_n03_x0_patch.py"], tmp_path)
    assert r.returncode == 1 and f.read_bytes() == raw


def test_patch_idempotent_deterministic_and_order_free(folders, tmp_path):
    want = (folders["n03"] / "HPC_main_sweep.py").read_bytes()
    d = L.build(tmp_path / "f", None)
    for p in ("n03_x0", "freeze", "box", "n02_ranges"):      # x0 first: "does not depend on them"
        assert L.run([sys.executable, "apply_%s_patch.py" % p], d).returncode == 0
    assert (d / "HPC_main_sweep.py").read_bytes() == want
    before = len(list(d.glob("*.bak-n03x0-*")))
    r = L.run([sys.executable, "apply_n03_x0_patch.py"], d)
    assert r.returncode == 0 and "ALREADY PATCHED" in r.stdout
    assert (d / "HPC_main_sweep.py").read_bytes() == want and before == 1
    assert len(list(d.glob("*.bak-n03x0-*"))) == 1


# -------------------------------------------------------------- the launcher ---

def sizing(queues, target, headroom, ntopo, k=1):
    """Block 30's formula, written with exact fractions."""
    w = {i: nc * c for i, (_, nc, c) in enumerate(queues)}
    out = []
    for i, (_, nc, _c) in enumerate(queues):
        sims = target * w[i] // sum(w.values())
        out.append((sims, max(1, math.ceil(Fraction(sims * headroom, 100) / (ntopo * nc * k)))))
    return out


def test_default_dry_run(folders, tmp_path):
    r, calls = L.launch(folders["n03"], tmp_path)
    assert r.returncode == 0 and calls == [], r.stderr
    for line in ("LindaColloDUP campaign : lcdup15_rho1300_neur_n03", "freeze         : " + L.N03_FREEZE,
                 "async release  : " + L.SCHEME, "ranges         : " + L.FIVE + "; x0 [0.01, 0.5] (RANGES=n03)",
                 "conn_prob      : U[0.01, 0.4] per topology"):
        assert line in r.stdout.splitlines(), line
    assert "Nn=159" in r.stdout and not re.search(r"^pilot", r.stdout, re.M)
    jobs = L.dry_jobs(r.stdout)
    # the entry's own numbers
    assert [j[:4] for j in jobs] == [("cfd", 192, "24:00:00", "0-68%1"), ("intel", 48, "24:00:00", "0-685%10"),
                                     ("cpu", 48, "24:00:00", "0-342%5")]
    assert sizing([("cfd", 192, 1), ("intel", 48, 10), ("cpu", 48, 5)], 10**6, 200, 32) == \
        [(210526, 69), (526315, 686), (263157, 343)]
    for j in jobs:
        v = j[4]
        assert v["FREEZE_ENC"] == L.N03_ENC and v["RANGES"] == "n03" and v["MODE"] == "Neuronal"
        assert (v["C_MAX"], v["SIMTIME"], v["DENSITY"], v["N_TOPOLOGIES"]) == ("350", "180", "1300", "32")
    bases = [int(j[4]["SEED_BASE"]) for j in jobs]
    assert [b - bases[0] for b in bases] == [0, 100000, 200000]       # disjoint seeds per queue


def test_pilot(folders, tmp_path):
    r, _ = L.launch(folders["n03"], tmp_path, PILOT=1)
    assert r.returncode == 0, r.stderr
    (j,) = L.dry_jobs(r.stdout)
    assert j[:4] == ("intel", 48, "08:00:00", "0-4%5") and j[4]["N_TOPOLOGIES"] == "4"
    assert j[4]["CAMPAIGN_TAG"] == "lcdup15_rho1300_neur_n03_pilot" and j[4]["FREEZE_ENC"] == L.N03_ENC
    assert re.search(r"^pilot          : yes \(", r.stdout, re.M)
    # each of the five settings keeps a value given in the environment
    r, _ = L.launch(folders["n03"], tmp_path, PILOT=1, QUEUES_SPEC="cfd:192:1", N_TOPOLOGIES_WORKER=5,
                    TARGET=1920, HEADROOM_PCT=150, WALLTIME="10:00:00", CAMPAIGN_TAG="abc")
    (j,) = L.dry_jobs(r.stdout)
    assert j[:4] == ("cfd", 192, "10:00:00", "0-2%1") and j[4]["CAMPAIGN_TAG"] == "abc_pilot"
    for bad in ("2", "yes", "01"):
        r, calls = L.launch(folders["n03"], tmp_path, PILOT=bad)
        assert r.returncode == 4 and not calls


@pytest.mark.parametrize("spec", ["intel:48", "intel:48:0", "intel:0:7", "intel:048:7", "intel:48:7:1",
                                  "intel:48:7,cpu:48:5", "in-tel:48:7", ":48:7", "intel:4.8:7",
                                  "intel:48:-1", "cfd:192:1 intel", "   "])
def test_queues_spec_malformed(folders, tmp_path, spec):
    r, calls = L.launch(folders["n03"], tmp_path, dry=False, QUEUES_SPEC=spec)
    assert r.returncode == 4 and not calls
    assert not list(folders["n03"].glob("campaign_*"))


def test_sizing_random_lists(folders, tmp_path):
    rng = np.random.default_rng(3)
    for _ in range(6):
        q = [("q%d" % i, int(rng.integers(1, 200)), int(rng.integers(1, 12))) for i in range(rng.integers(1, 4))]
        target, head, nt = int(rng.integers(1000, 10**6)), int(rng.integers(100, 250)), int(rng.integers(1, 40))
        r, _ = L.launch(folders["n03"], tmp_path, QUEUES_SPEC=" ".join("%s:%d:%d" % x for x in q),
                        TARGET=target, HEADROOM_PCT=head, N_TOPOLOGIES_WORKER=nt)
        got = [1 if j[3] is None else int(re.match(r"0-(\d+)%", j[3])[1]) + 1 for j in L.dry_jobs(r.stdout)]
        want = [t for _s, t in sizing(q, target, head, nt)]
        assert got == want, (q, target, head, nt)


@pytest.mark.xfail(strict=True, reason="finding F2: an empty QUEUES_SPEC launches the default queues")
def test_queues_spec_empty_string(folders, tmp_path):
    r, _ = L.launch(folders["n03"], tmp_path, QUEUES_SPEC="")
    assert r.returncode == 4


@pytest.mark.xfail(strict=True, reason="finding F2: items after a newline are dropped silently")
def test_queues_spec_newline(folders, tmp_path):
    r, _ = L.launch(folders["n03"], tmp_path, QUEUES_SPEC="cfd:192:1\nintel:48:10")
    assert r.returncode == 4 or len(L.dry_jobs(r.stdout)) == 2


@pytest.mark.xfail(strict=True, reason="finding F1: two items of one queue write the same task folders")
def test_queue_listed_twice_keeps_outputs_apart(folders, tmp_path):
    r, _ = L.launch(folders["n03"], tmp_path, QUEUES_SPEC="cpu:48:5 cpu:24:4")
    jobs = L.dry_jobs(r.stdout)
    assert r.returncode == 4 or len({j[4]["NODETAG"] for j in jobs}) == len(jobs)


def test_ranges_matrix(folders, tmp_path):
    """Folder state against RANGES: only the matching pair passes, in launcher and worker."""
    for state, f in folders.items():
        for rng in ("n01", "n02", "n03", "n04"):
            r, _ = L.launch(f, tmp_path, RANGES=rng)
            w, py = L.worker(f, tmp_path, RANGES=rng, CAMPAIGN_TAG="w_%s_%s" % (state, rng))
            if rng == state:
                assert r.returncode == 0 and w.returncode == 0, (state, rng, r.stderr, w.stderr)
                a, b = (re.search(r"^ranges         : .*$", p.stdout, re.M).group(0) for p in (r, w))
                assert a == b and a.endswith("(RANGES=%s)" % rng) and ("x0" in a) == (rng == "n03")
                assert len(py) == 2
            else:
                assert r.returncode == 2 and w.returncode == 2 and not py, (state, rng)
    r, _ = L.launch(folders["n02"], tmp_path)
    assert r.returncode == 2 and "apply_n03_x0_patch.py" in r.stderr
    for c in folders["n03"].parent.glob("*/campaign_w_*"):
        shutil.rmtree(c)


def test_receptor_rule(folders, tmp_path):
    line = "ASYNC_RECEPTOR_SCHEME = '%s'" % L.SCHEME
    for state in ("n02", "n03"):
        for case, new, codes, shown in (
                ("none", "", (0, 4), "none (library without ASYNC_RECEPTOR_SCHEME)"),
                ("other", "ASYNC_RECEPTOR_SCHEME = 'ruleB'", (0, 4), "ruleB"),
                ("twice", line + "\n" + line, (4, 4), None)):
            d = tmp_path / (state + case)
            shutil.copytree(folders[state], d)
            lib = d / "ASD_fun_BD_cpp.py"
            text = lib.read_text()
            assert text.count(line) == 1
            lib.write_text(text.replace(line, new))
            r, _ = L.launch(d, tmp_path, RANGES=state)
            assert r.returncode == codes[state == "n03"], (state, case, r.stderr)
            if r.returncode == 0:
                assert "async release  : " + shown in r.stdout.splitlines()
            elif case != "twice":
                assert "step 0" in r.stderr and "APPLY_LCDUP.txt" in r.stderr


def test_real_launch_provenance_and_qsub(folders, tmp_path):
    d = tmp_path / "f"
    shutil.copytree(folders["n03"], d)
    dry, _ = L.launch(d, tmp_path)
    r, calls = L.launch(d, tmp_path, dry=False)
    assert r.returncode == 0 and len(calls) == 3, r.stderr
    (prov,) = (d / "campaign_lcdup15_rho1300_neur_n03").glob("PROVENANCE_*.txt")
    lines = prov.read_text().splitlines()
    for x in ("async release  : " + L.SCHEME, "pilot          : 0", "freeze         : " + L.N03_FREEZE,
              "ranges         : " + L.FIVE + "; x0 [0.01, 0.5] (RANGES=n03)",
              "queues         : cfd:192:1 intel:48:10 cpu:48:5"):
        assert x in lines, x
    for call, j in zip(calls, L.dry_jobs(dry.stdout)):
        assert call[:6] == ["-q", j[0], "-l", "select=1:ncpus=%d,walltime=%s" % j[1:3], "-J", j[3]]
        v = dict(x.split("=", 1) for x in call[7].split(","))
        same = {k for k in v if k not in ("SEED_BASE", "LAUNCH_ID")}
        assert {k: v[k] for k in same} == {k: j[4][k] for k in same}
    r, calls = L.launch(d, tmp_path, dry=False)                # the tag exists now
    assert r.returncode == 4 and not calls
    r, calls = L.launch(d, tmp_path, dry=False, PILOT=1)       # the pilot is a campaign of its own
    assert r.returncode == 0 and len(calls) == 1
    (prov,) = (d / "campaign_lcdup15_rho1300_neur_n03_pilot").glob("PROVENANCE_*.txt")
    assert "pilot          : 1" in prov.read_text().splitlines()


# --------------------------------------------- nothing else changed since BASE ---

def _mask(text, d):
    text = text.replace(str(d), "<D>")
    text = re.sub(r"\d{8}T\d{6}Z-[0-9a-f]{8}", "<ID>", text)
    text = re.sub(r"SEED_BASE=\d+", "SEED_BASE=<S>", text)
    text = re.sub(r"seeds \d+-\d+", "seeds <S>", text)
    return re.sub(r"\[\d{4,}, \d{4,}\)", "[<S>)", text)


@pytest.mark.parametrize("state", ["n02", "n01"])
def test_same_as_base(folders, tmp_path, state):
    old_l, old_w = (L.git_show("hpc/Phenomenological_finalv1/LindaColloDUP/" + f)
                    for f in ("launch_LCDUP.sh", "submit_LCDUP.sh"))
    if old_l is None or old_w is None:
        pytest.skip("no git history")
    d = tmp_path / "f"
    shutil.copytree(folders[state], d)
    new_l, new_w = (d / "launch_LCDUP.sh").read_bytes(), (d / "submit_LCDUP.sh").read_bytes()
    given = dict(RANGES=state, CAMPAIGN_TAG="lcdup15_rho1300_neur_n02", FREEZE=L.N02_FREEZE,
                 QUEUES_SPEC="intel:48:7")
    enc = L.N02_FREEZE.replace(",", ":").replace("=", "@")
    out = {}
    for side, ltxt, wtxt in (("old", old_l, old_w), ("new", new_l, new_w)):
        (d / "launch_LCDUP.sh").write_bytes(ltxt)
        (d / "submit_LCDUP.sh").write_bytes(wtxt)
        res = []
        # the old launcher gets only RANGES: its defaults are n02's settings
        kw = given if side == "new" else dict(RANGES=state)
        shutil.rmtree(d / "artifacts", ignore_errors=True)
        r, _ = L.launch(d, tmp_path, **kw)
        o = [x for x in _mask(r.stdout, d).splitlines() if not x.startswith("async release  :")]
        res.append((r.returncode, o))
        shutil.rmtree(d / "artifacts", ignore_errors=True)
        r, calls = L.launch(d, tmp_path, dry=False, **kw)
        assert len(calls) == 1
        res.append((r.returncode, _mask(json.dumps(calls), d)))
        shutil.rmtree(d / "campaign_lcdup15_rho1300_neur_n02")
        for w in (dict(RANGES=state), {}, dict(RANGES="n01" if state == "n02" else "n02")):
            r, py = L.worker(d, tmp_path, FREEZE_ENC=enc, CAMPAIGN_TAG="same", **w)
            err = re.sub(r"line \d+", "line N", r.stderr)
            res.append((r.returncode, r.stdout.splitlines(), err, py))
            shutil.rmtree(d / "campaign_same", ignore_errors=True)
        out[side] = res
    assert out["old"][0][0] == 0 and out["old"][2][0] == 0
    for a, b in zip(out["old"], out["new"]):
        assert a == b


def test_only_the_package_changed():
    import subprocess
    r = subprocess.run(["git", "-C", str(L.REPO), "diff", "--name-only", L.BASE, "156f07dc27f6b66f332d8f5d36b36b548ca60dbe"],
                       capture_output=True, text=True)
    if r.returncode:
        pytest.skip("no git history")
    code = [f for f in r.stdout.splitlines() if not f.startswith("specs/")]
    assert code and all(f.startswith("hpc/Phenomenological_finalv1/LindaColloDUP/") for f in code), code


def test_bytes():
    for f in ("apply_n03_x0_patch.py", "smoke_test_n03.py", "launch_LCDUP.sh", "submit_LCDUP.sh",
              "smoke_test_freeze.py", "smoke_test_n02_ranges.py", "APPLY_LCDUP.txt"):
        raw = (L.PKG / f).read_bytes()
        assert b"\r" not in raw and raw.isascii(), f


# ------------------------------------------------------------ compiled, RUN_SIM=1 ---

@pytest.mark.skipif(os.environ.get("RUN_SIM") != "1", reason="RUN_SIM=1 runs the compiled model")
def test_worker_end_to_end(folders, tmp_path):
    d = tmp_path / "f"
    shutil.copytree(folders["n03"], d)

    def go(tag, enc):
        env = {k: v for k, v in os.environ.items() if k not in L.SETTINGS}
        env.update(PATH="%s:%s" % (Path(sys.executable).parent, env["PATH"]), LCDUP_NO_ENV="1", NODETAG="probe",
                   CAMPAIGN_TAG=tag, SEED_BASE="1000", N_TOPOLOGIES="2", C_MAX="120", SIMTIME="2", PBS_NCPUS="2",
                   RANGES="n03", FREEZE_ENC=enc, REPO_DIR=str(d))
        r = L.run(["bash", d / "submit_LCDUP.sh"], d, env, timeout=1800)
        assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
        assert "has NaN" not in r.stdout + r.stderr
        t = d / ("campaign_" + tag) / "sweep_probe_task0000"
        runs = {}
        for f in sorted(t.glob("topo_*/iter_*.npz")):
            z = np.load(f, allow_pickle=False)
            runs[f.relative_to(t).as_posix()] = ({k: z[k] for k in z.files}, json.loads(f.with_suffix(".json").read_text()))
        return t, runs

    t, a = go("a", L.N03_ENC)
    assert len(a) == 4
    ja = json.loads((t / "job_args.json").read_text())
    assert ja["freeze"] == L.N03_FREEZE
    fixed = json.dumps(ja["_axis_declaration"]["fixed_axes"])
    assert "6.4" in fixed and "3.87" in fixed
    for z, s in a.values():
        p = dict(zip(s["param_names"], s["params"]))
        assert (p["EC50_ampa"], p["EC50_nmda"], p["VA"], p["VR"]) == (6.4, 3.87, -48.0, -58.2)
        assert 0.01 <= p["x0"] <= 0.5 and s["async_receptor_scheme"] == str(z["async_receptor_scheme"]) == L.SCHEME
        assert z["spk_N_t"].dtype == np.float32 and z["spk_N_i"].dtype == np.int32
        assert np.isfinite(z["spk_N_t"]).all() and len(z["spk_N_t"]) == len(z["spk_N_i"])
        assert 0 <= s["conn_prob"] <= 0.4
    _, b = go("b", L.N03_ENC)                                  # same seed: identical runs
    assert a.keys() == b.keys()
    for k in a:
        assert_array_equal(a[k][0]["spk_N_t"], b[k][0]["spk_N_t"])
        assert_array_equal(a[k][0]["spk_N_i"], b[k][0]["spk_N_i"])
        assert a[k][1]["params"] == b[k][1]["params"]
    # swappable, and the two constants reach the dynamics: the nominals give other spikes
    _, c = go("c", L.N02_FREEZE.replace(",", ":").replace("=", "@"))
    free = [i for i, n in enumerate(a[next(iter(a))][1]["param_names"]) if n in FREE13]
    differ = 0
    for k in a:
        pa, pc = np.array(a[k][1]["params"]), np.array(c[k][1]["params"])
        assert_array_equal(pa[free], pc[free])                 # same draws, other constants
        differ += not np.array_equal(a[k][0]["spk_N_t"], c[k][0]["spk_N_t"])
    assert differ >= 1
    # consumers: Block 22's pilot report, Block 14's inspection
    r = L.run([sys.executable, L.ROOT / "LindaColloDUP_Full" / "pilot_report.py", d / "campaign_a"], d)
    assert r.returncode == 0 and re.search(r"^\[pilot\] 4 runs: silent .* 0 failed$", r.stdout.splitlines()[-1]), r.stdout
    env = dict(os.environ, SKIP_CONDA="1", CAMPAIGN=str(d / "campaign_a"), REPO_DIR=str(L.ROOT), ROADMAP_DISABLE="1",
               OUT=str(tmp_path / "inspect"), MPLBACKEND="Agg",
               PATH="%s:%s" % (Path(sys.executable).parent, os.environ["PATH"]))
    r = L.run(["bash", L.ROOT / "submit_campaign_inspect.sh"], L.ROOT, env)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    s = json.loads((tmp_path / "inspect" / "inspect_summary.json").read_text())
    assert "4" in json.dumps(s)


# ----------------------- amendment 1 (D-048), written 2026-12-23 09:45 run ---
# The two strict xfail tests above on a newline and on a repeated queue now
# XPASS: they were reminders of findings that amendment 1 settles. The third
# (empty string) contradicts the amended entry, which makes "" the default.

BEFORE = "156f07dc27f6b66f332d8f5d36b36b548ca60dbe"           # base of amendment 1
DEFAULT_Q = "cfd:192:1 intel:48:10 cpu:48:5"


def _mask_all(text, d):
    """_mask, and the launcher's own sha256, which must differ between two launchers."""
    text = re.sub(r"\b[0-9a-f]{64}(\s+launch_LCDUP\.sh)", r"<SHA>\1", _mask(text, d))
    # the allocator's report of what the scan and the ledger hold varies with the history
    return "\n".join(x for x in text.splitlines() if "[seed_alloc]" not in x)


@pytest.mark.parametrize("spec", [
    DEFAULT_Q.replace(" ", "\n"), DEFAULT_Q.replace(" ", "\t"), DEFAULT_Q.replace(" ", "\r\n") + "\r\n",
    DEFAULT_Q.replace(" ", "\r"), "\n\n \t" + DEFAULT_Q.replace(" ", " \n\t ") + "\n \n", ""])
def test_queues_spec_any_blank_is_the_same_list(folders, tmp_path, spec):
    ref, _ = L.launch(folders["n03"], tmp_path)
    r, _ = L.launch(folders["n03"], tmp_path, QUEUES_SPEC=spec)
    assert r.returncode == 0, r.stderr
    assert _mask_all(r.stdout, folders["n03"]) == _mask_all(ref.stdout, folders["n03"])


@pytest.mark.parametrize("spec", [" ", "\t", "\n", "\r\n", " \n\t\r "])
def test_queues_spec_of_blanks_exits_4(folders, tmp_path, spec):
    for pilot in (0, 1):
        r, calls = L.launch(folders["n03"], tmp_path, dry=False, QUEUES_SPEC=spec, PILOT=pilot)
        assert r.returncode == 4 and not calls and "QUEUES_SPEC" in r.stderr


@pytest.mark.parametrize("spec,name", [
    ("cpu:48:5 cpu:24:4", "cpu"), ("cpu:48:5 cpu:48:5", "cpu"), ("cfd:192:1 intel:48:10 cfd:192:1", "cfd"),
    ("cfd:192:1\ncpu:48:5\nintel:48:10\ncpu:24:1", "cpu"), ("a:1:1 b:1:1 c:1:1 b:2:2 a:1:1", "b")])
def test_repeated_queue_exits_4_and_is_named(folders, tmp_path, spec, name):
    for pilot in (0, 1):
        r, calls = L.launch(folders["n03"], tmp_path, dry=False, QUEUES_SPEC=spec, PILOT=pilot)
        assert r.returncode == 4 and not calls
        assert re.search(r"\b%s\b" % name, r.stderr) and "twice" in r.stderr
    assert not list(folders["n03"].glob("campaign_*"))


def test_names_that_only_resemble_each_other_pass(folders, tmp_path):
    names = ["cpu", "cpu2", "cp", "CPU", "u", "_cpu", "cpu_"]
    r, _ = L.launch(folders["n03"], tmp_path, QUEUES_SPEC=" ".join(n + ":48:1" for n in names))
    jobs = L.dry_jobs(r.stdout)
    assert r.returncode == 0 and [j[0] for j in jobs] == names == [j[4]["NODETAG"] for j in jobs]
    # queue j starts 100,000 seeds after queue j - 1, and no array reaches the next base
    base = [int(j[4]["SEED_BASE"]) for j in jobs]
    assert np.all(np.diff(base) == 100000)
    assert all(int(re.match(r"0-(\d+)", j[3])[1]) < 100000 for j in jobs)
    lo, hi = map(int, re.search(r"^Seed range     : \[(\d+), (\d+)\)", r.stdout, re.M).groups())
    assert (lo, hi - lo) == (base[0], 100000 * len(names))


def test_same_as_before_amendment_1(folders, tmp_path):
    """Launcher of 156f07d against today's: banner, qsub calls, provenance, exit code and refusal text."""
    old = L.git_show("hpc/Phenomenological_finalv1/LindaColloDUP/launch_LCDUP.sh", BEFORE)
    if old is None:
        pytest.skip("no git history")
    cases = [("n03", {}), ("n03", dict(QUEUES_SPEC="")), ("n03", dict(PILOT=1)), ("n03", dict(PILOT=1, QUEUES_SPEC="")),
             ("n03", dict(QUEUES_SPEC="intel:48:7")), ("n03", dict(QUEUES_SPEC="  cpu:48:6   cfd:192:1 ")),
             ("n03", dict(QUEUES_SPEC="a:1:1 b:2:3 c:7:5", TARGET=12345, HEADROOM_PCT=130)),
             ("n03", dict(PILOT=1, QUEUES_SPEC="cfd:192:1", N_TOPOLOGIES_WORKER=5)),
             ("n02", dict(RANGES="n02", QUEUES_SPEC="intel:48:7", FREEZE=L.N02_FREEZE, CAMPAIGN_TAG="t2")),
             ("n01", dict(RANGES="n01", CAMPAIGN_TAG="t1")),
             # refusals
             ("n03", dict(PILOT=2)), ("n03", dict(QUEUES_SPEC="intel:48")), ("n03", dict(QUEUES_SPEC="  ")),
             ("n03", dict(RANGES="n02")), ("n02", {}), ("n03", dict(RANGES="x")), ("n03", dict(SIZING_CONFIRMED=0)),
             ("n03", dict(REFRACTORY_CLAMP="no")), ("n03", dict(FREEZE="a;b")), ("n03", dict(MODE="Full"))]
    for i, (state, kw) in enumerate(cases):
        d = tmp_path / ("f%d" % i)
        shutil.copytree(folders[state], d, ignore=shutil.ignore_patterns("artifacts", "campaign_*"))
        new = (d / "launch_LCDUP.sh").read_bytes()
        res = []
        for text in (old, new):
            (d / "launch_LCDUP.sh").write_bytes(text)
            shutil.rmtree(d / "artifacts", ignore_errors=True)
            dry, _ = L.launch(d, tmp_path, **kw)
            r, calls = L.launch(d, tmp_path, dry=False, SEED_BASE_OVERRIDE=5000000, **kw)
            prov = [p.read_text() for p in d.glob("campaign_*/PROVENANCE_*")]
            assert len(prov) == (r.returncode == 0)
            err = re.sub(r"line \d+", "line N", _mask_all(r.stderr + dry.stderr, d))
            res.append((dry.returncode, r.returncode, _mask_all(dry.stdout, d), _mask_all(r.stdout, d), err,
                        [_mask_all(json.dumps(c), d) for c in calls], [_mask_all(p, d) for p in prov],
                        re.findall(r"SEED_BASE=\d+", json.dumps(calls))))
            for c in d.glob("campaign_*"):
                shutil.rmtree(c)
        assert res[0] == res[1], (state, kw)
        assert (res[0][1] == 0) == (i < 10), (state, kw, res[0][4])


def test_amendment_1_touches_only_the_files_it_names():
    r = L.run(["git", "diff", "--name-only", BEFORE, "b291ac1c1ed717f8c83d9b7ecf9ab9fd39850451"], L.REPO)
    if r.returncode:
        pytest.skip("no git history")
    p = "hpc/Phenomenological_finalv1/LindaColloDUP/"
    assert set(r.stdout.split()) == {p + "launch_LCDUP.sh", p + "smoke_test_n03.py", p + "APPLY_LCDUP.txt",
                                     "specs/SPEC.md", "specs/test_reports/2026-12-23_0930_incremental.md",
                                     "specs/change_audits/2026-12-23_0930_block30.md"}


def test_smoke_test_freeze_counts_of_step_4(folders, tmp_path):
    # the script compares with the root registry in the parent folder, as in a clone
    for f in L.PIPELINE:
        shutil.copy2(L.ROOT / f, tmp_path / f)
    folders = {s: shutil.copytree(folders[s], tmp_path / s) for s in ("n02", "n03")}
    for state, opt, code, line in (("n03", [], 0, "RESULT: 61 passed, 0 failed"),
                                   ("n02", ["--ranges", "n02"], 0, "RESULT: 57 passed, 0 failed"),
                                   ("n02", [], 1, "RESULT: 57 passed, 4 failed")):
        r = L.run([sys.executable, "smoke_test_freeze.py", *opt], folders[state])
        got = [x for x in r.stdout.splitlines() if x.startswith("RESULT")]
        assert got == [line] and r.returncode == code, (state, opt, got, r.returncode)
