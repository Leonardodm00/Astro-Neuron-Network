"""Boundary Block 18 -> Block 6 (neighbouring block): the range check reads the
patched copy's PARAM_BOUNDS_THETA, so the lcdup design covers Sigma [2, 15] mV
with no change (SPEC Block 18 "Data flow"; Block 6 "Corners", "Interior",
"LindaColloDUP sizes").

Expected values from the spec: Sigma linear, theta box [2, 15]; corner values
of Sigma in {2, 15}; interior midpoints 2 + (i + 1/2) 13/7; sizes 8,192
corners + 256 centre points per conn level and 2,352 interior cells.
"""
import json
import os
import shutil
import sys
import tempfile

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(__file__))
from _spec_helpers import CAMPAIGN_FREEZE, RANGE, build_lcdup, run  # noqa: E402

SETTINGS = ['--mode', 'Neuronal', '--sweep_group', 'neuron_synapse', '--freeze', CAMPAIGN_FREEZE,
            '--density', '1300', '--density_astro', '0', '--c_max', '350', '--Nn', '115',
            '--Na', '0', '--conn_rule', 'flat', '--conn_prob_lo', '0.01', '--conn_prob_hi', '0.5',
            '--n_workers', '48']

CODE = r'''
import json, sys
sys.path.insert(0, %(rc)r)
import range_check as R
lib = %(lib)r
argv = %(argv)r
S = R.load_sweep_module(lib)
out = {}
for phase in ("corners", "interior"):
    rc, rest = R.rc_parser().parse_known_args(["--rc-phase", phase, "--rc-level", "0", "--rc-out", "x"] + argv)
    args = S.build_parser().parse_args(rest + ["--out_dir", "x", "--n_params_per_worker", "1"])
    d, padded, conn = R.build_level(S, args, rc, R.resolve_n_workers(S, args))
    out[phase] = dict(free=d["free_axes"], lo=d["theta_lo"], hi=d["theta_hi"], n_design=d["n_design"],
                      n_padding=d["n_padding"], sigma=[float(p[0]) for p in padded],
                      mids=d.get("midpoints"))
print("@@" + json.dumps(out))
'''


@pytest.fixture(scope='module')
def designs():
    d = tempfile.mkdtemp(prefix='spec6_')
    lc = build_lcdup(d, patches=('freeze', 'box', 'sigma'))
    code = CODE % dict(rc=RANGE, lib=lc, argv=['--lib_dir', lc] + SETTINGS)
    r = run([sys.executable, '-c', code], cwd=RANGE, timeout=900)
    assert r.returncode == 0, r.stderr[-2000:]
    line = [ln for ln in r.stdout.splitlines() if ln.startswith('@@')][-1]
    yield json.loads(line[2:])
    shutil.rmtree(d, ignore_errors=True)


def test_sigma_box_in_design(designs):
    c = designs['corners']
    assert c['free'][0] == 'Sigma' and len(c['free']) == 13
    assert (c['lo'][0], c['hi'][0]) == (2.0, 15.0)


def test_corner_values(designs):
    c = designs['corners']
    assert c['n_design'] == 8192 and c['n_padding'] == 256
    s = np.array(c['sigma'])
    corners, centre = s[:8192], s[8192:]
    assert set(np.unique(corners)) == {2.0, 15.0}
    assert (corners == 2.0).sum() == 4096                 # balanced full factorial
    np.testing.assert_array_equal(centre, 8.5)            # (2 + 15) / 2


def test_interior_midpoints(designs):
    i = designs['interior']
    assert i['n_design'] == 2352
    want = 2.0 + (np.arange(7) + 0.5) * 13.0 / 7.0
    # rtol 1e-12: the same formula evaluated in another order (float64 roundoff)
    np.testing.assert_allclose(i['mids'][0], want, rtol=1e-12)
    got = np.unique(np.array(i['sigma']))
    np.testing.assert_allclose(got, want, rtol=1e-12)
