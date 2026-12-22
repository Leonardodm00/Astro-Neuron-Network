#!/usr/bin/env python3
"""neuron_sweep_analysis.py -- should Cm, VR or VA be freed? (SPEC Block 28, D-035, D-037)

CONTRACT STUB: the signatures and their meaning are fixed by specs/SPEC.md,
Block 28; the bodies are to be written by the block's implementer.
Pure ASCII, LF line endings.
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class SweepRule:
    """Settings of the rule (SPEC Block 28). All dimensionless."""
    q_max: float = 0.05        # Benjamini-Hochberg level of the test across vectors
    fold_min: float = 1.2      # minimal effect of a log read-out (fold change)
    diff_min: float = 0.05     # minimal effect of a linear read-out (difference)
    min_blocks: int = 10       # vectors needed for a test across vectors
    min_readouts: int = 6      # read-outs needed to assess a level
    rms_min: float = 1.0       # a new level: rms displacement, in minimal effects
    u_min: float = 0.5         # a new level: share of D2 left after the best imitation
    e_min: float = 0.5         # decision: effect share
    n_min: float = 0.25        # decision: share not imitated


def z_table(runs):
    """runs (Block 21's runs table) -> DataFrame: base, axis, level, n_runs and
    the twelve read-outs on Block 21's scale; base runs have axis 'base'."""
    raise NotImplementedError


def axis_tests(z, rule=SweepRule()):
    """-> DataFrame: axis, readout, n_blocks, statistic, p, q (Friedman across
    the vectors; Benjamini-Hochberg within each read-out)."""
    raise NotImplementedError


def network_effects(z, tests, rule=SweepRule()):
    """-> DataFrame: base, axis, effect, n_readouts_effect, largest_readout,
    largest_size."""
    raise NotImplementedError


def imitation(z, axis_values, manifest, axis, against, rule=SweepRule()):
    """Levels of `axis` against the displacement curves of the axes `against`.
    -> DataFrame: base, axis, level, n_readouts, rms, D2, rho2, U, new, and
    t_<reference> (the best coordinate of each reference)."""
    raise NotImplementedError


def scores(effects, imit, candidates, references, rule=SweepRule()):
    """-> DataFrame: axis, role ('candidate' or 'reference'), E, n_E, N, n_N,
    freed (False for every reference)."""
    raise NotImplementedError


def main(argv=None):
    raise NotImplementedError


if __name__ == '__main__':
    import sys
    sys.exit(main())
