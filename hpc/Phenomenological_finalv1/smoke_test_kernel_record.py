"""Smoke test for the recorded box of the distance-kernel axes -- Block 32 in
specs/SPEC.md (build_axis_declaration in HPC_main_sweep.py).

Under conn_rule = weibull the declaration must record, for p0_conn, d0_conn
and beta_conn, the edges of the box main() draws from, that is
_apply_kernel_overrides(args), and not the default KERNEL_BOUNDS whatever the
options. Every other key, and the whole declaration under conn_rule = flat,
must be what it was before the block.

Checks
    test_known_answer      no option: the edges are the rows of KERNEL_BOUNDS
    test_reference         each option alone and all six: the edges are the
                           values given, equal to _apply_kernel_overrides(args)
    test_regression        against the module of the base commit (needs git):
                           equal dicts without options, and under flat with them
    test_convergence       skipped, not a discretisation
    test_invariants        options move the six edges and nothing else
    test_contract          Python floats, low <= high, level, log, JSON
    test_determinism       two calls give equal dicts
    test_edge_cases        inverted pairs, option 0.0, None, equal edges

All comparisons are exact: the values are copied, not computed.

Run (numpy and matplotlib only, no brian2; a few seconds)
    cd <repo>/hpc/Phenomenological_finalv1
    python smoke_test_kernel_record.py
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.
    python -m pytest smoke_test_kernel_record.py -q
        The same checks through pytest.

Keep this file pure ASCII so it survives transfer to the cluster.
"""
from __future__ import annotations

import copy
import importlib.metadata
import itertools
import json
import platform
import subprocess
import sys
import time
import traceback
import types
import unittest
from pathlib import Path

# Headless: HPC_single_run imports matplotlib at module scope.
import matplotlib
matplotlib.use("Agg")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import HPC_main_sweep as S   # noqa: E402  (brian2 is imported lazily there)

REPORT_PACKAGES = ("numpy", "matplotlib")
# The commit before Block 32: build_axis_declaration recorded KERNEL_BOUNDS.
BASE_COMMIT = "35ac7ebb1aeb516e1bf02288a138ca57783dc9af"
MODULE_NAME = "HPC_main_sweep.py"

AXES = ("p0_conn", "d0_conn", "beta_conn")
# option -> (row of the kernel box, column: 0 = low, 1 = high)
OPTIONS = {"p0_lo": (0, 0), "p0_hi": (0, 1),
           "d0_lo": (1, 0), "d0_hi": (1, 1),
           "beta_lo": (2, 0), "beta_hi": (2, 1)}
# Values of each option inside and outside the default box
# (p0 [0.1, 1], d0 [60, 300] um, beta [1, 2]); none inverts a default pair.
# The high edge of p0 has no value above the default box: an edge of p0
# outside [0, 1] is refused (SPEC Block 33), so its "outside" value is a
# second value inside the box, different from the default edge.
VALUES = {"p0_lo": {"inside": 0.35, "outside": 0.02},
          "p0_hi": {"inside": 0.7, "outside": 0.95},
          "d0_lo": {"inside": 90.0, "outside": 15.0},
          "d0_hi": {"inside": 210.0, "outside": 850.0},
          "beta_lo": {"inside": 1.2, "outside": 0.45},
          "beta_hi": {"inside": 1.7, "outside": 3.3}}


# --------------------------------------------------------------- helpers ---

def make_args(conn_rule="weibull", mode="Neuronal",
              sweep_group="neuron_synapse", **options):
    """Stand-in for the parsed options, with the fields the function reads.

    The kernel options that are not given are absent, not None.
    """
    return types.SimpleNamespace(
        conn_rule=conn_rule, mode=mode, sweep_group=sweep_group,
        conn_periodic=False, conn_prob_lo=0.1, conn_prob_hi=0.6,
        n_topologies=80, **options)


def declare(args, module=S):
    return module.build_axis_declaration(
        args, module.resolve_sweep_group(args.sweep_group))


def edges(declaration):
    """[[low, high], ...] recorded for the three kernel axes."""
    return [[declaration["swept_axes"][n]["low"],
             declaration["swept_axes"][n]["high"]] for n in AXES]


def option_sets():
    """Each option alone, then all six together, inside and outside."""
    for where in ("inside", "outside"):
        for name in OPTIONS:
            yield {name: VALUES[name][where]}
        yield {name: VALUES[name][where] for name in OPTIONS}


def configurations():
    """Every (conn_rule, mode, sweep_group)."""
    return itertools.product(("flat", "weibull"), ("Neuronal", "Full"),
                             sorted(S.SWEEP_GROUPS))


def load_base_module():
    """HPC_main_sweep as it was at BASE_COMMIT; SkipTest without git."""
    try:
        proc = subprocess.run(
            ["git", "show", f"{BASE_COMMIT}:./{MODULE_NAME}"],
            cwd=HERE, capture_output=True)
    except OSError as exc:
        raise unittest.SkipTest(f"git is not available: {exc}")
    if proc.returncode != 0:
        lines = proc.stderr.decode("utf-8", "replace").strip().splitlines()
        raise unittest.SkipTest("the base commit cannot be read with git: "
                                + (lines[0] if lines else "no message"))
    module = types.ModuleType("HPC_main_sweep_base")
    module.__file__ = str(HERE / MODULE_NAME)
    exec(compile(proc.stdout, f"{BASE_COMMIT[:7]}:{MODULE_NAME}", "exec"),
         module.__dict__)
    return module


def expect_value_error(func, *args):
    try:
        func(*args)
    except ValueError as exc:
        return str(exc)
    raise AssertionError(f"{func.__name__} did not raise ValueError")


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    expected = S.KERNEL_BOUNDS.tolist()
    for mode in ("Neuronal", "Full"):
        got = edges(declare(make_args(mode=mode)))
        assert got == expected, f"{mode}: {got} != {expected}"


def test_reference():
    for options in option_sets():
        args = make_args(**options)
        got = edges(declare(args))
        # by hand: the default rows with the given values put in their place
        by_hand = S.KERNEL_BOUNDS.tolist()
        for name, value in options.items():
            row, col = OPTIONS[name]
            by_hand[row][col] = value
        assert got == by_hand, f"{options}: {got} != {by_hand}"
        drawn = S._apply_kernel_overrides(args).tolist()
        assert got == drawn, f"{options}: {got} != box drawn from {drawn}"


def test_regression():
    base = load_base_module()
    for rule, mode, group in configurations():
        args = make_args(rule, mode, group)
        assert declare(args) == declare(args, base), (rule, mode, group)
        if rule == "flat":
            for options in option_sets():
                args = make_args(rule, mode, group, **options)
                assert declare(args) == declare(args, base), (
                    rule, mode, group, options)
    # The base module does show the defect, so the comparison can see it.
    args = make_args(d0_lo=VALUES["d0_lo"]["outside"])
    assert edges(declare(args, base)) == S.KERNEL_BOUNDS.tolist()
    assert declare(args) != declare(args, base)


def test_convergence():
    raise unittest.SkipTest("not a discretisation: the values are copied")


def test_invariants():
    default_box = S.KERNEL_BOUNDS.copy()
    for rule, mode, group in configurations():
        plain = declare(make_args(rule, mode, group))
        for options in option_sets():
            with_options = declare(make_args(rule, mode, group, **options))
            label = (rule, mode, group, options)
            for key in ("consumed_axes", "fixed_axes", "inert_axes"):
                assert with_options[key] == plain[key], (key,) + label
            if rule == "weibull":
                # put the default edges back: nothing else may differ
                assert with_options != plain, label
                with_options = copy.deepcopy(with_options)
                for name, (low, high) in zip(AXES, default_box.tolist()):
                    with_options["swept_axes"][name].update(low=low, high=high)
            assert with_options == plain, label
    assert (S.KERNEL_BOUNDS == default_box).all(), "KERNEL_BOUNDS was modified"


def test_contract():
    for options in itertools.chain([{}], option_sets()):
        declaration = declare(make_args(**options))
        for name in AXES:
            entry = declaration["swept_axes"][name]
            assert set(entry) == {"level", "low", "high", "log"}, entry
            assert entry["level"] == "topology" and entry["log"] is False, entry
            assert type(entry["low"]) is float, type(entry["low"])
            assert type(entry["high"]) is float, type(entry["high"])
            assert entry["low"] <= entry["high"], (name, entry)
        assert json.loads(json.dumps(declaration)) == declaration, options


def test_determinism():
    for options in itertools.chain([{}], option_sets()):
        args = make_args(**options)
        before = copy.deepcopy(vars(args))
        assert declare(args) == declare(args), options
        assert vars(args) == before, "the options were modified"


def test_edge_cases():
    # an inverted pair raises the ValueError of _apply_kernel_overrides
    for options in ({"p0_lo": 0.8, "p0_hi": 0.2},
                    {"d0_lo": 200.0, "d0_hi": 100.0},
                    {"beta_lo": 1.9, "beta_hi": 1.1},
                    {"d0_lo": 301.0},      # above the default high edge
                    {"p0_hi": 0.05}):      # below the default low edge
        args = make_args(**options)
        assert (expect_value_error(declare, args)
                == expect_value_error(S._apply_kernel_overrides, args)), options
        declare(make_args("flat", **options))   # the box is not read there
    # None counts as absent, as when main() parses no option
    none = make_args(**{name: None for name in OPTIONS})
    assert declare(none) == declare(make_args())
    # 0.0 is a value, not an absent option
    assert edges(declare(make_args(p0_lo=0.0)))[0][0] == 0.0
    # equal edges (beta held at 1) are allowed
    assert edges(declare(make_args(beta_lo=1.0, beta_hi=1.0)))[2] == [1.0, 1.0]


# ---------------------------------------------------------------- runner ---

def _environment():
    parts = [f"python {platform.python_version()}"]
    for package in REPORT_PACKAGES:
        try:
            parts.append(f"{package} {importlib.metadata.version(package)}")
        except importlib.metadata.PackageNotFoundError:
            parts.append(f"{package} (not installed)")
    parts.append(platform.platform())
    parts.append("no random numbers")
    return " | ".join(parts)


def main():
    checks = [(name, obj) for name, obj in globals().items()
              if name.startswith("test_") and callable(obj)]
    print(f"== {Path(__file__).name}")
    print(_environment())

    results = []
    for name, func in checks:
        start = time.perf_counter()
        try:
            func()
            status, detail = "PASS", ""
        except unittest.SkipTest as exc:
            status, detail = "SKIP", str(exc)
        except NotImplementedError as exc:
            status, detail = "TODO", str(exc)
        except AssertionError as exc:
            status, detail = "FAIL", str(exc)
        except Exception:  # unexpected errors are reported, never hidden
            status, detail = "ERROR", traceback.format_exc()
        results.append((name, status, time.perf_counter() - start, detail))

    width = max([len(name) for name, _, _, _ in results] + [4])
    for name, status, seconds, detail in results:
        lines = detail.strip().splitlines()
        headline = lines[0] if lines else ""
        print(f"{status:<5}  {name:<{width}}  {seconds:8.3f}s  {headline}".rstrip())

    for name, status, _seconds, detail in results:
        if status in ("FAIL", "ERROR"):
            print(f"\n---- {status}: {name}\n{detail.strip()}")

    counts = {s: sum(1 for r in results if r[1] == s)
              for s in ("PASS", "FAIL", "ERROR", "TODO", "SKIP")}
    print("\n-- " + ", ".join(f"{n} {s.lower()}" for s, n in counts.items()))
    failed = counts["FAIL"] + counts["ERROR"] + counts["TODO"]
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
