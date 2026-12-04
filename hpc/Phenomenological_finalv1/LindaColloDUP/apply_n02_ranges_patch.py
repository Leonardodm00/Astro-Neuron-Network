#!/usr/bin/env python3
"""apply_n02_ranges_patch.py -- the ranges of campaign lcdup15 n02 (SPEC Block 18, D-009).

CONTRACT STUB (contract: wave 2). The behaviour is specified in specs/SPEC.md,
Block 18, "The patch": four PARAM_BOUNDS rows (Sigma, tauA, g_nmda, delta_gA)
and one inserted line taking index 0 out of LOG_PARAMS, on the folder's
HPC_main_sweep.py, after apply_freeze_patch.py and apply_box_patch.py.

    python3 apply_n02_ranges_patch.py [--check] [--file PATH] [--self-test]

Exit status: 0 = patched or already patched, 1 = refused.
Pure ASCII, LF line endings.
"""
MARKER = "[LindaColloDUP n02 ranges 2026-12-04]"
BOX_MARKER = "[LindaColloDUP box 2026-10-30]"
# registry index, name, box before the patch, n02 box (natural units: mV, ms, nS, nS)
ROWS = (
    (0, "Sigma", (3.0, 15.0), (1.0, 15.0)),
    (4, "tauA", (10.0, 2000.0), (3.0, 2000.0)),
    (15, "g_nmda", (0.01, 10.0), (0.01, 30.0)),
    (16, "delta_gA", (0.005, 10.0), (0.005, 30.0)),
)
DISCARD_LINE = ("LOG_PARAMS.discard(0)   # " + MARKER +
                " Sigma stays linear on [1, 15] mV (D-009)")


def patch_text(text):
    """Return (new_text, status): status is 'patched' or 'already'; raises
    ValueError with the reason when the file is refused (SPEC Block 18)."""
    raise NotImplementedError


def main(argv=None):
    raise NotImplementedError


if __name__ == "__main__":
    raise SystemExit(main())
