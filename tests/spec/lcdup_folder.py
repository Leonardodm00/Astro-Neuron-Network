"""Helpers of the spec-derived tests of the LindaColloDUP package (SPEC Blocks 4, 18, 30).

Builds, under a temporary directory, copies of the package folder with the
seven root pipeline files copied in (step 0 of the procedure) and patched as
Blocks 4, 18 and 30 state, a stub qsub and an empty seed scan tree. Nothing is
written in the repository.
"""
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO / "hpc" / "Phenomenological_finalv1"
PKG = ROOT / "LindaColloDUP"
BASE = "5e7cc070183c74ccaa6b96a45c1a972b31cf438b"      # main before Block 30
PIPELINE = ("HPC_main_sweep.py", "HPC_single_run.py", "ASD_fun_BD_cpp.py", "aggregate_sweep.py",
            "burst_metrics.py", "burst_plots.py", "synapse_pdist.csv")
PATCHES = {"n01": ("freeze", "box"), "n02": ("freeze", "box", "n02_ranges"),
           "n03": ("freeze", "box", "n02_ranges", "n03_x0")}
SETTINGS = ("RANGES", "CAMPAIGN_TAG", "QUEUES_SPEC", "FREEZE", "PILOT", "N_TOPOLOGIES_WORKER",
            "TARGET", "HEADROOM_PCT", "WALLTIME", "K_PARAMS", "C_MAX", "SIMTIME", "SEED_BASE_OVERRIDE",
            "DRYRUN", "FREEZE_ENC", "SEED_BASE", "NODETAG", "PBS_JOBID", "TMPDIR")

# typed from SPEC Block 30
N03_FREEZE = "Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa=6.4,EC50_nmda=3.87,alpha_syn,O_G,Omega_G"
N03_ENC = "Cm:I_inj:VA@-48:DeltaA:VR@-58.2:EC50_ampa@6.4:EC50_nmda@3.87:alpha_syn:O_G:Omega_G"
N02_FREEZE = "Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa,EC50_nmda,alpha_syn,O_G,Omega_G"
X0_MARK = "[LindaColloDUP n03 x0 2026-12-23]"
SCHEME = "ruleA-v1-2026-12-22"
FIVE = ("Sigma [1, 15] mV (linear); tauA [3, 20000] ms; Omega_d [0.02, 4.5] 1/s; "
        "g_nmda [0.01, 30] nS; delta_gA [0.005, 30] nS")


def run(cmd, cwd, env=None, timeout=900):
    return subprocess.run([str(c) for c in cmd], cwd=str(cwd), env=env, capture_output=True,
                          text=True, timeout=timeout)


def build(dst, state):
    """A folder in state n01, n02 or n03 (which patches were applied); None = step 0 only."""
    shutil.copytree(PKG, dst, ignore=shutil.ignore_patterns(
        "__pycache__", "campaign_*", "artifacts", "*.bak-*", *PIPELINE))
    for f in PIPELINE:
        shutil.copy2(ROOT / f, dst / f)
    for p in PATCHES.get(state, ()):
        script = "apply_%s_patch.py" % p
        r = run([sys.executable, script], dst)
        assert r.returncode == 0, r.stdout + r.stderr
    return dst


def git_show(path, rev=BASE):
    r = subprocess.run(["git", "-C", str(REPO), "show", "%s:%s" % (rev, path)], capture_output=True)
    return r.stdout if r.returncode == 0 else None


def stub_qsub(folder):
    """A qsub that logs its arguments, one JSON list a line, and prints a job id."""
    folder.mkdir(parents=True, exist_ok=True)
    q = folder / "qsub"
    q.write_text("#!%s\nimport json, os, sys\n"
                 "open(os.environ['QSUB_LOG'], 'a').write(json.dumps(sys.argv[1:]) + '\\n')\n"
                 "print('7.stub')\n" % sys.executable)
    q.chmod(0o755)
    return folder


def launch(folder, tmp, dry=True, script="launch_LCDUP.sh", **settings):
    """Returns (process, list of qsub argument lists)."""
    tmp = Path(tmp)
    tree = tmp / "ANN"
    tree.mkdir(exist_ok=True)
    env = {k: v for k, v in os.environ.items() if k not in SETTINGS}
    log = tmp / "qsub.log"
    log.unlink(missing_ok=True)
    env.update(PATH="%s:%s:%s" % (stub_qsub(tmp / "bin"), Path(sys.executable).parent, env["PATH"]),
               SEED_SCAN_TREE=str(tree), SIZING_CONFIRMED="1", REFRACTORY_CLAMP="yes", QSUB_LOG=str(log))
    if dry:
        env["DRYRUN"] = "1"
    env.update({k: str(v) for k, v in settings.items()})
    r = run(["bash", Path(folder) / script], folder, env)
    return r, [json.loads(x) for x in log.read_text().splitlines()] if log.exists() else []


def worker(folder, tmp, script="submit_LCDUP.sh", **settings):
    """submit_LCDUP.sh with LCDUP_NO_ENV=1 and a stub `python` that logs its arguments."""
    tmp = Path(tmp)
    b = tmp / "wbin"
    b.mkdir(exist_ok=True)
    log = tmp / "py.log"
    log.unlink(missing_ok=True)
    (b / "python").write_text("#!/bin/sh\nprintf '%s\\n' \"$*\" >> \"$PYLOG\"\nexit 0\n")
    (b / "python").chmod(0o755)
    (b / "sleep").write_text("#!/bin/sh\nexit 0\n")        # the worker's closing `sleep 5s`
    (b / "sleep").chmod(0o755)
    env = {k: v for k, v in os.environ.items() if k not in SETTINGS}
    env.update(PATH="%s:%s" % (b, env["PATH"]), PYLOG=str(log), LCDUP_NO_ENV="1", NODETAG="t",
               REPO_DIR=str(folder), SEED_BASE="1000", PBS_NCPUS="2", FREEZE_ENC=N03_ENC)
    env.update({k: str(v) for k, v in settings.items()})
    r = run(["bash", Path(folder) / script], folder, env)
    return r, log.read_text().splitlines() if log.exists() else []


def dry_jobs(stdout):
    """[(queue, ncpus, walltime, array spec or None, dict of -v variables)] of a dry run."""
    out = []
    for m in re.finditer(r"\[dry run\] qsub -q (\S+) -l select=1:ncpus=(\d+),walltime=(\S+) \\\n\s+"
                         r"(?:-J (\S+) )?-v \"([^\"]*)\"", stdout):
        out.append((m[1], int(m[2]), m[3], m[4], dict(x.split("=", 1) for x in m[5].split(","))))
    return out


def registry(folder, freeze, seed=0, n=0):
    code = """
import json, sys
sys.path.insert(0, %r)
import numpy as np, HPC_main_sweep as S
act = S._apply_freeze(%r, S.resolve_sweep_group('neuron_synapse'))
rng = np.random.default_rng(%d)
th = [S.sample_theta(rng) for _ in range(%d)]
print(json.dumps(dict(names=list(S.PARAM_NAMES), units=list(S.PARAM_UNITS), box=S.PARAM_BOUNDS.tolist(),
  theta=S.PARAM_BOUNDS_THETA.tolist(), log=sorted(map(int, S.LOG_PARAMS)), nom=list(map(float, S.NOMINAL_PARAMS)),
  free=[S.PARAM_NAMES[i] for i in act], nat=[list(map(float, S.theta_to_natural(t))) for t in th])))
""" % (str(folder), freeze, seed, n)
    r = run([sys.executable, "-c", code], folder)
    assert r.returncode == 0, r.stderr[-3000:]
    return json.loads(r.stdout.splitlines()[-1])
