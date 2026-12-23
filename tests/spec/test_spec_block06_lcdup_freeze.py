"""Spec-derived tests of SPEC Block 6's lcdup setup next to Block 30: which
freeze list the range check uses, and the FREEZE_ENC that APPLY_LCDUP.txt gives
for n03's box. The job script runs with stand-ins for module and conda and
--rc-design-only, so nothing is simulated.
Run: python -m pytest tests/spec/test_spec_block06_lcdup_freeze.py -q"""
import json
import math
import os
import re
import sys
from pathlib import Path

import pytest
from numpy.testing import assert_allclose

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lcdup_folder as L  # noqa: E402

RC = L.REPO / "hpc" / "range_check"


@pytest.fixture(scope="module")
def n03(tmp_path_factory):
    return L.build(tmp_path_factory.mktemp("b6") / "n03", "n03")


def _env(tmp, **kw):
    drop = L.SETTINGS + ("SETUP", "LIB_DIR", "OUT", "EXTRA", "PHASES", "ANALYZE", "PBS_O_WORKDIR")
    env = {k: v for k, v in os.environ.items() if k not in drop}
    env.update(PATH="%s:%s" % (L.stub_qsub(tmp / "bin"), env["PATH"]), QSUB_LOG=str(tmp / "q.log"),
               PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg", SETUP="lcdup")
    env.update({k: str(v) for k, v in kw.items()})
    return env


def test_launcher_passes_freeze_enc_and_ignores_freeze(n03, tmp_path):
    for kw, there in ((dict(FREEZE_ENC=L.N03_ENC), True), (dict(FREEZE=L.N03_FREEZE), False)):
        r = L.run(["bash", RC / "launch_range_check.sh"], RC,
                  _env(tmp_path, LIB_DIR=n03, OUT=tmp_path / "o", DRYRUN=1, **kw))
        lines = [x for x in r.stdout.splitlines() if x.startswith("[dry run] qsub")]
        assert r.returncode == 0 and len(lines) == 3, r.stdout + r.stderr
        assert [("FREEZE_ENC=" + L.N03_ENC in x) for x in lines] == [there] * 3
        assert there or not any("6.4" in x for x in lines)


def test_the_list_in_the_instructions_is_n03s():
    text = (L.PKG / "APPLY_LCDUP.txt").read_text()
    note = text[text.index("[2026-12-23, campaign n03] Not run for n03"):text.index("7c. [n03] THE PILOT")]
    assert re.findall(r"^\s*FREEZE_ENC=(\S+)$", note, re.M) == [L.N03_ENC]
    assert not re.search(r"\bFREEZE=", note)


@pytest.mark.parametrize("enc,ec50", [(L.N03_ENC, (6.4, 3.87)), (None, (8.6, 3.0))])
def test_design_of_the_job(n03, tmp_path, enc, ec50):
    """The design the job writes on an n03 folder: held constants, 13 axes, x0's corner values."""
    base = tmp_path / "conda" / "etc" / "profile.d"
    base.mkdir(parents=True)
    (base / "conda.sh").write_text(
        "conda() { [ \"$1\" = activate ] && export CONDA_PREFIX=%s; return 0; }\n" % (tmp_path / "env"))
    env = _env(tmp_path, LIB_DIR=n03, OUT=tmp_path / "out", PHASES="corners", ANALYZE=0, CORNER_LEVELS="0",
               PBS_NCPUS=48, ARGLOG=tmp_path / "args", **({"FREEZE_ENC": enc} if enc else {}))
    (tmp_path / "env" / "bin").mkdir(parents=True)
    # the environment's python: logs the call of range_check.py, runs nothing
    for p, body in (("bin/module", "exit 0"), ("bin/conda", "echo %s" % (tmp_path / "conda")),
                    ("env/bin/python", "[ \"$1\" = -c ] || printf '%s\\n' \"$@\" > \"$ARGLOG\"")):
        (tmp_path / p).write_text("#!/bin/sh\n%s\n" % body)
        (tmp_path / p).chmod(0o755)
    r = L.run(["bash", RC / "submit_range_check.sh"], RC, env)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    argv = (tmp_path / "args").read_text().splitlines()
    assert argv[0] == "range_check.py"
    # the job's own call, with the sweep's main() replaced by nothing: the design is written, no run is made
    code = ("import sys, runpy; sys.path[:0] = [%r, %r]; import HPC_main_sweep as S; S.main = lambda *a: None; "
            "sys.argv = %r; runpy.run_path(%r, run_name='__main__')"
            % (str(RC), str(n03), argv, str(RC / "range_check.py")))
    r = L.run([sys.executable, "-B", "-c", code], tmp_path, env)
    found = list((tmp_path / "out").rglob("design.json"))
    assert len(found) == 1, r.stdout[-2000:] + r.stderr[-3000:]
    f = found[0]
    d = json.loads(f.read_text())
    names = d["param_names"]
    th = d["nominal_theta"]

    def held(n):
        k = names.index(n)
        return math.exp(th[k]) if k in d["log_params"] or n in d["log_params"] else th[k]
    # exp(log(x)): a few float64 roundings
    assert_allclose([held("EC50_ampa"), held("EC50_nmda")], ec50, rtol=1e-12)
    free = [names[i] if isinstance(i, int) else i for i in d["free_axes"]]
    assert len(free) == 13 and "EC50_ampa" not in free
    j = free.index("x0")
    assert_allclose([d["theta_lo"][j], d["theta_hi"][j]], [math.log(0.01), math.log(0.5)], rtol=1e-12)
    assert d["n_design"] >= 8192 and d["conn_prob"] == 0.01      # full factorial of 13 axes, conn_prob's low corner
