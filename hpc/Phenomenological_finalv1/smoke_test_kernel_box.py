"""Smoke test for the refusal of an invalid distance-kernel box -- Block 33 in
specs/SPEC.md (_apply_kernel_overrides in HPC_main_sweep.py, decision D-060).

The box B is the copy of KERNEL_BOUNDS (3 rows: p0_conn, d0_conn [um],
beta_conn; 2 columns: low edge, high edge) in which each of the six options
that is not None has replaced its edge. For each row in order the function
raises ValueError at the first of: (1) an edge that is not finite, (2) for
p0_conn, an edge outside [0, 1], (3) a low edge above its high edge.
Otherwise it returns B, the array it returned before the block.

Checks
    test_known_answer      no option: an array equal to KERNEL_BOUNDS, a copy
    test_reference         valid boxes: equal to the array built here from
                           KERNEL_BOUNDS and the options
    test_refusals          NaN, +inf, -inf on each option; p0 outside [0, 1];
                           an inverted pair with the message of before
    test_order             the first fault in row order, non-finite first
    test_regression        against the function of the base commit (needs
                           git): equal arrays for valid boxes, equal messages
                           for inverted pairs, and a NaN that the old one
                           returns and the new one refuses
    test_convergence       skipped, not a discretisation
    test_invariants        KERNEL_BOUNDS unchanged after every call
    test_contract          shape (3, 2), float64
    test_determinism       two calls give equal arrays
    test_edge_cases        0.0 and 1.0 for p0, None, numpy scalars, and the
                           refusal seen through build_axis_declaration
    test_refused_before_any_write
                           through main(), flat rule: a refused sweep writes
                           nothing and leaves an existing job_args.json as
                           it was (needs the module's imports; a few seconds)

All comparisons are exact: the values are copied, not computed.

Run (numpy and matplotlib only, no brian2; a few seconds)
    cd <repo>/hpc/Phenomenological_finalv1
    python smoke_test_kernel_box.py
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.
    python -m pytest smoke_test_kernel_box.py -q
        The same checks through pytest.

Keep this file pure ASCII so it survives transfer to the cluster.
"""
from __future__ import annotations

import importlib.metadata
import platform
import subprocess
import sys
import time
import traceback
import types
import unittest
from pathlib import Path

import numpy as np

# Headless: HPC_single_run imports matplotlib at module scope.
import matplotlib
matplotlib.use("Agg")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import HPC_main_sweep as S   # noqa: E402  (brian2 is imported lazily there)

REPORT_PACKAGES = ("numpy", "matplotlib")
# The contract commit of Block 33: the function without the refusals 1 and 2.
BASE_COMMIT = "77415e0"
MODULE_NAME = "HPC_main_sweep.py"

AXES = ("p0_conn", "d0_conn", "beta_conn")
# option -> (row of the kernel box, column: 0 = low, 1 = high)
OPTIONS = {"p0_lo": (0, 0), "p0_hi": (0, 1),
           "d0_lo": (1, 0), "d0_hi": (1, 1),
           "beta_lo": (2, 0), "beta_hi": (2, 1)}
# Valid boxes: every edge finite, p0 in [0, 1], low <= high in every row
# (the default box is p0 [0.1, 1], d0 [60, 300] um, beta [1, 2]).
VALID = [
    {},
    {"p0_lo": 0.35}, {"p0_hi": 0.7}, {"d0_lo": 90.0}, {"d0_hi": 210.0},
    {"beta_lo": 1.2}, {"beta_hi": 1.7},
    {"p0_lo": 0.0}, {"p0_hi": 1.0}, {"p0_lo": 0.0, "p0_hi": 0.0},
    {"p0_lo": 1.0, "p0_hi": 1.0},
    {"d0_lo": 15.0, "d0_hi": 850.0}, {"beta_lo": 0.45, "beta_hi": 3.3},
    {"d0_lo": -5.0},            # not decided by D-060: accepted as before
    {"beta_lo": -1.0},          # not decided by D-060: accepted as before
    {"p0_lo": 0.02, "p0_hi": 0.9, "d0_lo": 15.0, "d0_hi": 850.0,
     "beta_lo": 0.45, "beta_hi": 3.3},
]
# Inverted pairs: refused before the block, with the message kept.
INVERTED = [
    {"p0_lo": 0.8, "p0_hi": 0.2},
    {"d0_lo": 200.0, "d0_hi": 100.0},
    {"beta_lo": 1.9, "beta_hi": 1.1},
    {"d0_lo": 301.0},
    {"p0_hi": 0.05},
]
NON_FINITE = (float("nan"), float("inf"), float("-inf"))
P0_OUTSIDE = (-0.1, 1.0000001, 1.5)


# --------------------------------------------------------------- helpers ---

def make_args(**options):
    """Stand-in for the parsed options: absent options are absent."""
    return types.SimpleNamespace(**options)


def expected_box(options):
    """The box built independently of the function under test."""
    box = np.array(S.KERNEL_BOUNDS, dtype=np.float64, copy=True)
    for name, value in options.items():
        row, column = OPTIONS[name]
        box[row, column] = value
    return box


def refusal(func, args):
    """The message of the ValueError that func(args) raises."""
    try:
        func(args)
    except ValueError as exc:
        return str(exc)
    raise AssertionError(f"no ValueError for {vars(args)}")


def load_base_function():
    """_apply_kernel_overrides as it was at BASE_COMMIT; SkipTest without git."""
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
    exec(compile(proc.stdout, f"{BASE_COMMIT}:{MODULE_NAME}", "exec"),
         module.__dict__)
    return module._apply_kernel_overrides


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    box = S._apply_kernel_overrides(make_args())
    assert np.array_equal(box, S.KERNEL_BOUNDS)
    assert box is not S.KERNEL_BOUNDS
    assert not np.shares_memory(box, S.KERNEL_BOUNDS)


def test_reference():
    for options in VALID:
        box = S._apply_kernel_overrides(make_args(**options))
        assert np.array_equal(box, expected_box(options)), options


def test_refusals():
    # 1. a non-finite edge, on each of the six options
    for name, (row, column) in OPTIONS.items():
        for value in NON_FINITE:
            message = refusal(S._apply_kernel_overrides,
                              make_args(**{name: value}))
            edge = ("lo", "hi")[column]
            assert AXES[row] in message and f"row {row}" in message, message
            assert f"{edge}={value}" in message, message
            assert "not finite" in message, message
    # 2. an edge of p0 outside [0, 1]
    for name in ("p0_lo", "p0_hi"):
        for value in P0_OUTSIDE:
            message = refusal(S._apply_kernel_overrides,
                              make_args(**{name: value}))
            edge = ("lo", "hi")[OPTIONS[name][1]]
            assert "p0_conn" in message and "row 0" in message, message
            assert f"{edge}={value}" in message, message
            assert "outside [0, 1]" in message, message
    # 3. an inverted pair: the message of before the block
    for options in INVERTED:
        box = expected_box(options)
        row = next(r for r in range(3) if box[r, 0] > box[r, 1])
        want = (f"kernel prior row {row} ({AXES[row]}): "
                f"lo={box[row, 0]} > hi={box[row, 1]}")
        assert refusal(S._apply_kernel_overrides,
                       make_args(**options)) == want, options


def test_order():
    # two faults in different rows: the lower row is named
    message = refusal(S._apply_kernel_overrides,
                      make_args(beta_lo=float("nan"), d0_hi=float("inf")))
    assert "d0_conn" in message and "beta_conn" not in message, message
    message = refusal(S._apply_kernel_overrides,
                      make_args(p0_hi=1.5, d0_lo=float("nan")))
    assert "p0_conn" in message and "outside [0, 1]" in message, message
    # row 0: a non-finite edge is named before one outside [0, 1]
    message = refusal(S._apply_kernel_overrides,
                      make_args(p0_lo=-0.5, p0_hi=float("nan")))
    assert "hi=nan" in message and "not finite" in message, message
    # row 0: outside [0, 1] is named before an inverted pair
    message = refusal(S._apply_kernel_overrides,
                      make_args(p0_lo=1.5, p0_hi=0.5))
    assert "lo=1.5" in message and "outside [0, 1]" in message, message
    # within a row the low edge is tested before the high one
    message = refusal(S._apply_kernel_overrides,
                      make_args(d0_lo=float("inf"), d0_hi=float("nan")))
    assert "lo=inf" in message, message


def test_regression():
    old = load_base_function()
    for options in VALID:
        args = make_args(**options)
        assert np.array_equal(old(args), S._apply_kernel_overrides(args)), options
    for options in INVERTED:
        args = make_args(**options)
        assert refusal(old, args) == refusal(S._apply_kernel_overrides, args), options
    # what the block changes: the old function returned these boxes
    for options in ({"d0_lo": float("nan")}, {"p0_hi": 1.5}, {"p0_lo": -0.1},
                    {"beta_hi": float("inf")}):
        args = make_args(**options)
        returned = old(args)
        row, column = OPTIONS[next(iter(options))]
        value = options[next(iter(options))]
        assert (np.isnan(returned[row, column]) if np.isnan(value)
                else returned[row, column] == value), options
        refusal(S._apply_kernel_overrides, args)


def test_convergence():
    raise unittest.SkipTest("not a discretisation")


def test_invariants():
    before = np.array(S.KERNEL_BOUNDS, copy=True)
    for options in VALID:
        S._apply_kernel_overrides(make_args(**options))
        assert np.array_equal(S.KERNEL_BOUNDS, before), options
    for name in OPTIONS:
        for value in NON_FINITE:
            refusal(S._apply_kernel_overrides, make_args(**{name: value}))
            assert np.array_equal(S.KERNEL_BOUNDS, before), (name, value)
    for options in INVERTED:
        refusal(S._apply_kernel_overrides, make_args(**options))
        assert np.array_equal(S.KERNEL_BOUNDS, before), options


def test_contract():
    for options in VALID:
        box = S._apply_kernel_overrides(make_args(**options))
        assert isinstance(box, np.ndarray), options
        assert box.shape == (3, 2) and box.dtype == np.float64, options
        assert np.all(np.isfinite(box)), options
        assert 0.0 <= box[0, 0] <= box[0, 1] <= 1.0, options
        assert np.all(box[:, 0] <= box[:, 1]), options


def test_determinism():
    for options in VALID:
        args = make_args(**options)
        assert np.array_equal(S._apply_kernel_overrides(args),
                              S._apply_kernel_overrides(args)), options


def test_edge_cases():
    # None counts as absent
    none = make_args(**{name: None for name in OPTIONS})
    assert np.array_equal(S._apply_kernel_overrides(none), S.KERNEL_BOUNDS)
    # the closed ends of [0, 1] are allowed for p0
    assert S._apply_kernel_overrides(make_args(p0_lo=0.0))[0, 0] == 0.0
    assert S._apply_kernel_overrides(make_args(p0_hi=1.0))[0, 1] == 1.0
    # numpy scalars behave as floats
    box = S._apply_kernel_overrides(make_args(d0_lo=np.float64(75.0)))
    assert box[1, 0] == 75.0
    refusal(S._apply_kernel_overrides, make_args(p0_lo=np.float64("nan")))
    # through build_axis_declaration (Block 32), under the Weibull rule
    def declaration_args(**options):
        return types.SimpleNamespace(
            conn_rule="weibull", mode="Neuronal", sweep_group="neuron_synapse",
            conn_periodic=False, conn_prob_lo=0.1, conn_prob_hi=0.6,
            n_topologies=80, **options)
    group = S.resolve_sweep_group("neuron_synapse")
    bad = declaration_args(p0_hi=1.5)
    assert (refusal(lambda a: S.build_axis_declaration(a, group), bad)
            == refusal(S._apply_kernel_overrides, bad))
    good = S.build_axis_declaration(declaration_args(p0_hi=0.9), group)
    assert good["swept_axes"]["p0_conn"]["high"] == 0.9


def test_refused_before_any_write():
    """Through main(), under the flat rule: an invalid box stops the sweep
    before anything is written into the output folder (final check F1)."""
    import tempfile
    for option, value, words in (("--p0_hi", "1.5", "outside [0, 1]"),
                                 ("--d0_lo", "nan", "not finite"),
                                 ("--beta_lo", "5", "lo=5.0 > hi=2.0")):
        with tempfile.TemporaryDirectory() as out_dir:
            record = Path(out_dir) / "job_args.json"
            record.write_text('{"kept": true}\n', encoding="utf-8")
            proc = subprocess.run(
                [sys.executable, str(HERE / MODULE_NAME), "--out_dir", out_dir,
                 "--lib_dir", str(HERE), "--seed_master", "999",
                 f"{option}={value}"],
                cwd=HERE, capture_output=True, text=True, timeout=600)
            assert proc.returncode != 0, (option, proc.stdout[-300:])
            assert "ValueError" in proc.stderr and words in proc.stderr, (
                option, proc.stderr[-400:])
            assert sorted(p.name for p in Path(out_dir).iterdir()) == [
                "job_args.json"], (option, sorted(Path(out_dir).iterdir()))
            assert record.read_text(encoding="utf-8") == '{"kept": true}\n', option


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
