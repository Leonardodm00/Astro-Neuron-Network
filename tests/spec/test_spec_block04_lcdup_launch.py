"""Spec-derived tests of SPEC Block 4 (LindaColloDUP launch package): patches,
axis set and the launcher's and worker's refusals. The values that Blocks 18
and 30 amend are tested in test_spec_block30_n03.py.
Run: python -m pytest tests/spec/test_spec_block04_lcdup_launch.py -q"""
import re
import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lcdup_folder as L  # noqa: E402


@pytest.fixture(scope="session")
def n03(tmp_path_factory):
    return L.build(tmp_path_factory.mktemp("b4") / "n03", "n03")


@pytest.fixture()
def copy(n03, tmp_path):
    return Path(shutil.copytree(n03, tmp_path / "f"))


def test_patch_scripts_self_test_and_second_run(copy, tmp_path):
    # the g box patch is run again on the state it left: apply_n02_ranges_patch.py
    # then widens g_nmda, after which a second box patch refuses and writes nothing
    n01 = L.build(tmp_path / "n01", "n01")
    before = (n01 / "HPC_main_sweep.py").read_bytes()
    r = L.run([sys.executable, "apply_box_patch.py"], n01)
    assert r.returncode == 0 and "ALREADY PATCHED" in r.stdout
    assert (n01 / "HPC_main_sweep.py").read_bytes() == before
    assert L.run([sys.executable, "apply_box_patch.py", "--self-test"], n01).returncode == 0
    for p in ("apply_freeze_patch", "apply_n02_ranges_patch", "apply_n03_x0_patch"):
        before = (copy / "HPC_main_sweep.py").read_bytes()
        assert L.run([sys.executable, p + ".py", "--self-test"], copy).returncode == 0, p
        r = L.run([sys.executable, p + ".py"], copy)
        assert r.returncode == 0 and "ALREADY PATCHED" in r.stdout, (p, r.stdout)
        assert (copy / "HPC_main_sweep.py").read_bytes() == before
    for opt in (["--self-test"], ["--check"], []):
        before = (copy / "ASD_fun_BD_cpp.py").read_bytes()
        assert L.run([sys.executable, "apply_refractory_clamp.py", *opt], copy).returncode == 0
        assert (copy / "ASD_fun_BD_cpp.py").read_bytes() == before        # the root library is clamped


def test_g_boxes_on_n01_state(tmp_path):
    f = L.build(tmp_path / "n01", "n01")
    r = L.registry(f, L.N02_FREEZE)
    for g in ("g_ampa", "g_nmda"):
        k = r["names"].index(g)
        assert r["box"][k] == [0.01, 10.0] and k in r["log"]


@pytest.mark.parametrize("given,code", [
    (dict(SIZING_CONFIRMED=0), 3), (dict(REFRACTORY_CLAMP=""), 3), (dict(REFRACTORY_CLAMP="maybe"), 3),
    (dict(REFRACTORY_CLAMP="no"), 4), (dict(MODE="Full"), 4), (dict(ASTRO_FRAC=0.5), 4),
    (dict(STOA_GATE_LO=0.2), 4), (dict(CONN_PROB_LO=0.5), 4), (dict(CONN_PROB_HI=1.2), 4),
    (dict(FREEZE="Cm,VA=1e+3"), 4), (dict(FREEZE="Cm;VA"), 4), (dict(FREEZE="Cm,,VA"), 4),
    (dict(SEED_SCAN_TREE="/nonexistent_tree"), 5)])
def test_launcher_refusals(n03, tmp_path, given, code):
    r, calls = L.launch(n03, tmp_path, dry=False, **given)
    assert r.returncode == code and not calls, (given, r.returncode, r.stderr)
    assert not list(n03.glob("campaign_*"))


def test_missing_files_and_patches(copy, tmp_path):
    for f in ("HPC_main_sweep.py", "HPC_single_run.py", "ASD_fun_BD_cpp.py", "synapse_pdist.csv", "submit_LCDUP.sh"):
        (copy / f).rename(copy / "away")
        assert L.launch(copy, tmp_path)[0].returncode == 2, f
        (copy / "away").rename(copy / f)
    sweep = copy / "HPC_main_sweep.py"
    good = sweep.read_text()
    for bad in (good.replace("def _apply_freeze(", "def _af("), good.replace("[LindaColloDUP box 2026-10-30]", "x", 1)):
        sweep.write_text(bad)
        assert L.launch(copy, tmp_path)[0].returncode == 2
        r, py = L.worker(copy, tmp_path)
        assert r.returncode == 2 and not py
    sweep.write_text(good)
    (copy / "seed_alloc.py").unlink()
    assert L.launch(copy, tmp_path)[0].returncode == 5


def test_worker_requires_its_variables_and_forwards_settings(copy, tmp_path):
    for miss in ("NODETAG", "FREEZE_ENC"):
        assert L.worker(copy, tmp_path, **{miss: ""})[0].returncode == 2
    assert L.worker(copy, tmp_path, SEED_BASE="-3")[0].returncode == 2
    r, py = L.worker(copy, tmp_path, RANGES="n03", PBS_ARRAY_INDEX=7, CAMPAIGN_TAG="w")
    assert r.returncode == 0 and len(py) == 2 and "--rebuild_manifest_only" in py[1]
    opt = dict(re.findall(r"--(\w+) (\S+)", py[0]))
    want = dict(freeze=L.N03_FREEZE, conn_prob_lo="0.01", conn_prob_hi="0.4", simtime="180", c_max="350",
                density="1300", density_astro="0", mode="Neuronal", sweep_group="neuron_synapse", conn_rule="flat",
                n_topologies="32", n_params_per_worker="1", n_workers="2", seed_master="1007")
    assert {k: opt[k] for k in want} == want
    assert opt["out_dir"].endswith("campaign_w/sweep_t_task0007")
