"""Smoke test for the 3-D topology figure of the single run -- Block 34 in
specs/SPEC.md (plot_3d_layered_topology and _draw_voronoi_3d_at_z in
HPC_single_run.py, decision D-065).

The defect: in Full mode the figure draws the Voronoi cells as a
Poly3DCollection of polygons with different numbers of vertices. matplotlib
stores them in one array made with numpy.empty, and add_collection3d, with
its default autolim=True, autoscaled the axes on the whole array, the unused
rows included. The limits then depended on what the memory held, and the
figure failed at random with "Axis limits cannot be NaN or Inf". The fix
adds the collection with autolim=False; the figure sets its limits itself.

Whether the old code failed depended on what the freed memory of the
process held, so a plain repetition does not test the fix: on the old code
8 fresh processes drawing this file's synthetic topology all passed, while
the driver itself failed and a fresh process drawing a topology file saved
by the driver failed too [SANDBOX 2026-12-27]. The test therefore makes the memory's
content explicit: in a fresh process numpy.empty is replaced by a version
that fills every float array with a chosen value before returning it, which
is one of the things uninitialised memory may hold. Code that fills what it
allocates does not notice; code that reads unused rows does.

Checks
    test_known_answer      the axis limits of the figure are the explicit
                           ones: [-0.04 c, 1.04 c] in x and y,
                           [-0.1 c, 0.55 c] in z, c = c_max
    test_reference         Full mode, one synthetic topology, one fresh
                           process for each value of POISONS (none, the
                           largest finite double and its negative, 1e300,
                           nan, inf): each exits 0 and writes its file (on
                           the old code the two with the largest double
                           fail, "Axis limits cannot be NaN or Inf")
    test_convergence       skipped, not a discretisation
    test_invariants        those files are byte-identical: the figure does
                           not depend on what the memory held
    test_contract          the helper returns None and adds exactly one
                           collection to the axes, without autoscale
    test_determinism       Neuronal mode (no polygons): three fresh
                           processes (none, the largest double, nan),
                           identical files
    test_edge_cases        an axes whose add_collection3d has no `autolim`
                           gets the call without it; another TypeError is
                           passed on; fewer than three cells draw no polygon

Tolerances: none. Limits are compared with numpy.allclose at rtol 1e-12
(they are set from c_max by two float operations); files byte for byte.

Run (numpy, scipy and matplotlib only, no brian2; about 15 s)
    cd <repo>/hpc/Phenomenological_finalv1
    python smoke_test_topology_figure.py
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.
    python -m pytest smoke_test_topology_figure.py -q
        The same checks through pytest.

Keep this file pure ASCII so it survives transfer to the cluster.
"""
from __future__ import annotations

import hashlib
import importlib.metadata
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
import unittest
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import HPC_single_run as driver  # noqa: E402

REPORT_PACKAGES = ("numpy", "scipy", "matplotlib")
SEED = 20261227          # the synthetic topology
C_MAX = 200.0            # um, side of the square arena
N_NEURONS = 48
N_ASTRO = 48
# What numpy.empty hands out in the fresh processes: "none" leaves it alone.
# The largest finite double is the value that makes the old code fail: the
# span of the data limits then overflows (1e300, nan and inf do not).
FLOAT_MAX = repr(sys.float_info.max)
POISONS = ("none", FLOAT_MAX, "-" + FLOAT_MAX, "1e300", "nan", "inf")
POISONS_SMALL = ("none", FLOAT_MAX, "nan")
DPI = 60

CHILD = r"""
import sys
import numpy as np
if %(poison)r != "none":
    _empty = np.empty

    def _poisoned_empty(shape, dtype=float, *args, **keywords):
        out = _empty(shape, dtype, *args, **keywords)
        if out.dtype.kind == "f":
            out.fill(float(%(poison)r))
        return out

    np.empty = _poisoned_empty
sys.path.insert(0, %(here)r)
import HPC_single_run as driver
topo = dict(np.load(%(topo)r))
driver.plot_3d_layered_topology(topo, c_max=%(c_max)r, mode=%(mode)r,
                                out_path=%(out)r, dpi=%(dpi)r,
                                topology_mode='wallach')
"""


def synthetic_topology(seed=SEED, n_neurons=N_NEURONS, n_astro=N_ASTRO):
    """A topology with the keys the figure reads; positions uniform in the
    arena, links drawn at random. Not a model topology: only its shapes
    and index ranges matter here."""
    rng = np.random.default_rng(seed)
    n_pos = rng.uniform(0.0, C_MAX, size=(n_neurons, 2))
    a_pos = rng.uniform(0.0, C_MAX, size=(n_astro, 2))
    n_syn = 300
    s_i = rng.integers(0, n_neurons, n_syn).astype(np.int32)
    s_j = rng.integers(0, n_neurons, n_syn).astype(np.int32)
    n_gj = 60 if n_astro else 0
    n_stoa = 180 if n_astro else 0
    return {
        "N_pos": n_pos, "A_pos": a_pos, "S_i": s_i, "S_j": s_j,
        "S_x_syn": rng.uniform(0.0, C_MAX, n_syn),
        "S_y_syn": rng.uniform(0.0, C_MAX, n_syn),
        "GJ_i": rng.integers(0, max(n_astro, 1), n_gj).astype(np.int32),
        "GJ_j": rng.integers(0, max(n_astro, 1), n_gj).astype(np.int32),
        "StoA_i": rng.integers(0, n_syn, n_stoa).astype(np.int32),
        "StoA_j": rng.integers(0, max(n_astro, 1), n_stoa).astype(np.int32),
        "SIC_i": np.zeros(0, dtype=np.int32),
        "SIC_j": np.zeros(0, dtype=np.int32),
    }


def draw_in_fresh_processes(mode, poisons, n_astro=N_ASTRO):
    """[(exit code, stderr tail, sha256 of the file or None)]: one fresh
    process for each value of `poisons`, all drawing the same topology."""
    tmp = Path(tempfile.mkdtemp(prefix="topology_figure_"))
    try:
        topo_path = tmp / "topology.npz"
        np.savez(topo_path, **synthetic_topology(n_astro=n_astro))
        out = []
        for k, poison in enumerate(poisons):
            png = tmp / f"figure_{k}.png"
            code = CHILD % dict(here=str(HERE), topo=str(topo_path),
                                c_max=C_MAX, mode=mode, out=str(png), dpi=DPI,
                                poison=poison)
            done = subprocess.run([sys.executable, "-c", code],
                                  capture_output=True, text=True, cwd=tmp)
            digest = (hashlib.sha256(png.read_bytes()).hexdigest()
                      if png.is_file() else None)
            out.append((done.returncode, done.stderr[-600:], digest))
        return out
    finally:
        shutil.rmtree(tmp)


_FULL = []


def full_mode_runs():
    """The Full-mode processes, drawn once for the two checks."""
    if not _FULL:
        _FULL.extend(draw_in_fresh_processes("Full", POISONS))
    return _FULL


def test_known_answer():
    import matplotlib.pyplot as plt
    seen = {}
    real_close = plt.close

    def keep(fig=None):
        ax = fig.axes[0]
        seen["x"], seen["y"], seen["z"] = (ax.get_xlim(), ax.get_ylim(),
                                           ax.get_zlim())
        real_close(fig)

    tmp = Path(tempfile.mkdtemp(prefix="topology_figure_"))
    plt.close = keep
    try:
        driver.plot_3d_layered_topology(
            synthetic_topology(), c_max=C_MAX, mode="Full",
            out_path=str(tmp / "figure.png"), dpi=DPI, topology_mode="wallach")
    finally:
        plt.close = real_close
        shutil.rmtree(tmp)
    pad = 0.04 * C_MAX
    expected = {"x": (-pad, C_MAX + pad), "y": (-pad, C_MAX + pad),
                "z": (-0.1 * C_MAX, 0.45 * C_MAX + 0.1 * C_MAX)}
    for axis, limits in expected.items():
        assert np.allclose(seen[axis], limits, rtol=1e-12, atol=0.0), (
            axis, seen[axis], limits)


def test_reference():
    runs = full_mode_runs()
    failed = [(POISONS[k], code, err)
              for k, (code, err, digest) in enumerate(runs)
              if code != 0 or digest is None]
    assert not failed, "%d of %d processes failed; first: %r" % (
        len(failed), len(runs), failed[0])


def test_convergence():
    raise unittest.SkipTest("not a discretisation")


def test_invariants():
    digests = {digest for _code, _err, digest in full_mode_runs()}
    assert len(digests) == 1 and None not in digests, (
        "the files of %d processes differ: %d distinct"
        % (len(POISONS), len(digests)))


def test_contract():
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fig = plt.figure()
    try:
        ax = fig.add_subplot(111, projection="3d")
        before = len(ax.collections)
        limits = (ax.get_xlim(), ax.get_ylim(), ax.get_zlim())
        # Ragged on purpose: a triangle and a pentagon.
        polygons = [[(0, 0, 0), (1, 0, 0), (0, 1, 0)],
                    [(0, 0, 1), (1, 0, 1), (2, 1, 1), (1, 2, 1), (0, 1, 1)]]
        result = driver._add_collection3d_fixed_limits(
            ax, Poly3DCollection(polygons))
        assert result is None
        assert len(ax.collections) == before + 1
        # No autoscale: the limits are those the axes had before, although
        # the polygons reach x = 2 and y = 2.
        assert (ax.get_xlim(), ax.get_ylim(), ax.get_zlim()) == limits, (
            ax.get_xlim(), ax.get_ylim(), ax.get_zlim(), limits)
    finally:
        plt.close(fig)


def test_determinism():
    runs = draw_in_fresh_processes("Neuronal", POISONS_SMALL, n_astro=0)
    assert all(code == 0 for code, _err, _digest in runs), runs
    assert len({digest for _c, _e, digest in runs}) == 1, runs


def test_edge_cases():
    class OldAxes:
        """add_collection3d of a matplotlib without `autolim`."""
        def __init__(self):
            self.calls = []

        def add_collection3d(self, collection, **keywords):
            self.calls.append(sorted(keywords))
            if "autolim" in keywords:
                raise TypeError("add_collection3d() got an unexpected "
                                "keyword argument 'autolim'")

    ax = OldAxes()
    driver._add_collection3d_fixed_limits(ax, object())
    assert ax.calls == [["autolim"], []], ax.calls

    class BrokenAxes:
        def add_collection3d(self, collection, **keywords):
            raise TypeError("something else")

    try:
        driver._add_collection3d_fixed_limits(BrokenAxes(), object())
    except TypeError as exc:
        assert str(exc) == "something else", exc
    else:
        raise AssertionError("another TypeError was swallowed")

    # Fewer than three cells in all: no tessellation, nothing added.
    class Recorder:
        def add_collection3d(self, *a, **k):
            raise AssertionError("a collection was added")

    driver._draw_voronoi_3d_at_z(Recorder(), np.zeros((1, 2)),
                                 np.ones((1, 2)), C_MAX, z=0.0,
                                 which="neuron")


def _environment():
    parts = [f"python {platform.python_version()}"]
    for package in REPORT_PACKAGES:
        try:
            parts.append(f"{package} {importlib.metadata.version(package)}")
        except importlib.metadata.PackageNotFoundError:
            parts.append(f"{package} (not installed)")
    parts.append(platform.platform())
    parts.append(f"topology seed {SEED}, numpy.empty filled with "
                 + ", ".join(p.replace(FLOAT_MAX, "max") for p in POISONS))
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
