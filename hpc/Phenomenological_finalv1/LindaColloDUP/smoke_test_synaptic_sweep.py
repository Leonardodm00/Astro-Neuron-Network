#!/usr/bin/env python3
"""Smoke test of the synaptic sweep (SPEC Block 21): the levels, and the
effect test on a planted table. No simulation (the chain itself was run in
the sandbox on 1 vector x 2 axes x 5 levels x 2 seeds, see SPEC).

    python3 smoke_test_synaptic_sweep.py
Last line: "-- <p> pass, <f> fail".  Pure ASCII, LF line endings.
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import synaptic_sweep_sets as G       # noqa: E402
import synaptic_sweep_analysis as A   # noqa: E402


def test_levels():
    for axis, (lo, hi) in G.N01_BOXES.items():
        x = G.levels(lo, hi)
        assert x.size == 5 and abs(x[0] - lo) < 1e-12 * lo and abs(x[-1] - hi) < 1e-12 * hi, axis
        assert np.allclose(np.diff(np.log(x)), np.log(hi / lo) / 4), axis
    assert G.N01_BOXES['U_0_sr'] == (0.1, 1.0)


def test_parse():
    assert A.parse_set_id('w23_J__Omega_f_sr_l4') == ('w23_J', 'Omega_f_sr', 4)
    assert A.parse_set_id('w4_S__x0_l0') == ('w4_S', 'x0', 0)


def test_planted_effect():
    rng = np.random.default_rng(1)
    rows = []
    for base in ['w1_J', 'w2_S', 'w3_J']:
        for axis in ['U_0_ar', 'Omega_d']:
            for lv in range(5):
                for _s in range(3):
                    mu = 5.0 * (1.5 ** lv) if axis == 'Omega_d' else 5.0
                    r = {'base': base, 'axis': axis, 'level': lv}
                    for k in A.RASTER + A.ELECTRODES:
                        r[k] = (0.3 + rng.normal(0, 0.02)) if k in A.LINEAR else mu * np.exp(rng.normal(0, 0.1))
                    rows.append(r)
    e = A.effects(pd.DataFrame(rows))
    g = e[~e.readout.isin(list(A.LINEAR))]
    assert g[g.axis == 'Omega_d'].effect.all(), 'planted effect missed'
    # BH bounds the share of false discoveries among discoveries (5 %), not their number:
    # the null axis may give a few; check the share, with room for one test's chance
    false = int(g[g.axis == 'U_0_ar'].effect.sum())
    found = int(g.effect.sum())
    print('    planted: %d discoveries, %d on the null axis' % (found, false))
    assert false / max(found, 1) <= 0.10, 'false-discovery share %d/%d' % (false, found)
    assert not e[e.readout.isin(list(A.LINEAR))].effect.any()
    s = A.summarise(e)
    assert set(s.columns) >= {'axis', 'readout', 'n_vectors', 'n_effect', 'frac_effect'}


def main():
    n_pass = n_fail = 0
    for t in (test_levels, test_parse, test_planted_effect):
        try:
            t()
            n_pass += 1
            print('PASS  %s' % t.__name__)
        except AssertionError as exc:
            n_fail += 1
            print('FAIL  %s: %s' % (t.__name__, exc))
    print('-- %d pass, %d fail' % (n_pass, n_fail))
    return 1 if n_fail else 0


if __name__ == '__main__':
    sys.exit(main())
