#!/usr/bin/env python3
"""
apply_async_receptors.py -- SPEC Block 24 (specs/SPEC.md), part (b): bring rule A
(asynchronous release opens the postsynaptic receptors, SPEC Block 23) into the
other copies of the model library ASD_fun_BD_cpp.py, or report which copies
still run the earlier behaviour.

The rule's code is NOT in this file: the two marked blocks are copied, markers
included, from a reference library (default: the root pipeline's file,
../Phenomenological_finalv1/ASD_fun_BD_cpp.py next to this script's folder).

    python3 apply_async_receptors.py [PATH ...] [--reference FILE] [--apply]
            [--allow-tracked] [--force-running] [--recent-hours H]
            [--max-depth D] [--self-test]

CONTRACT STUB (wave 1): the constants below are the contract shared with
Block 23; everything else is written by the block's implementer.
Standard library only; pure ASCII; LF line endings.
"""
import sys

# The four marker lines of SPEC Block 23 (exact text of each line, without the newline).
MODULE_BEGIN = "# >>> [async receptors rule A] module block (SPEC Block 23) >>>"
MODULE_END = "# <<< [async receptors rule A] module block <<<"
OPERATION_BEGIN = "    # >>> [async receptors rule A] operation block (SPEC Block 23) >>>"
OPERATION_END = "    # <<< [async receptors rule A] operation block <<<"

# The two anchors of an EARLIER copy (SPEC Block 24).
ANCHOR_DEF = "def Neuronal_Network("                        # a line starts with this
ANCHOR_SYNAPSES = "    S = Synapses(N, N, model=eqs_Syn,"   # a line starts with this
ANCHOR_SYNAPSES_CLOSE = "                 )"                # a line equal to this, within 12 lines

DEFAULT_ROOT = "/davinci-1/home/ldellamea/ANN"
DEFAULT_RECENT_HOURS = 6.0
DEFAULT_MAX_DEPTH = 6


def main(argv=None):
    raise NotImplementedError("SPEC Block 24 (contract stub)")


if __name__ == "__main__":
    sys.exit(main())
