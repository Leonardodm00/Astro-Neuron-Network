#!/usr/bin/env python3
"""
apply_sigma_floor_patch.py -- lower the Sigma prior floor in HPC_main_sweep.py
from 3 to 2 mV (campaign lcdup15 n02; SPEC Block 18; decision log D-007).

Run ONCE, inside the LindaColloDUP folder, on its own copy of the pipeline,
after apply_freeze_patch.py and apply_box_patch.py. The patch changes the
lower bound of the row "# 0  Sigma" of PARAM_BOUNDS from 3.0 to 2.0 and
nothing else. [2, 15] mV keeps the axis linear (the registry makes an axis
log when log10(hi/lo) >= 1; log10(15/2) = 0.875).

Usage, behaviour and exit status: as apply_box_patch.py
    python3 apply_sigma_floor_patch.py --check        # the row only, writes nothing
    python3 apply_sigma_floor_patch.py                # patch ./HPC_main_sweep.py
    python3 apply_sigma_floor_patch.py --file PATH    # patch another copy
    python3 apply_sigma_floor_patch.py --self-test    # embedded fixture, no file touched
Exit status: 0 = patched or already patched; 1 = refused (nothing written).
"""
import sys

MARK = '[LindaColloDUP Sigma floor 2026-12-04]'
AXIS = 'Sigma'
REGISTRY_BOX = (3.0, 15.0)     # mV, the registry's box
TARGET_BOX = (2.0, 15.0)       # mV, campaign n02 (D-007)


def patch_text(text):
    """Return (new_text, status, problems); status in {'patched', 'already', 'refused'}."""
    raise NotImplementedError


def apply_to_file(path, check_only=False):
    raise NotImplementedError


def self_test():
    raise NotImplementedError


def main():
    raise NotImplementedError


if __name__ == '__main__':
    sys.exit(main())
