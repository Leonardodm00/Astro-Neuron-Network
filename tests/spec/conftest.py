"""Fixtures of the spec-derived tests. Everything is written under pytest's
temporary folders; the repository itself is only read.

    cd tests/spec && python3 -m pytest -q -p no:cacheprovider .
    ... -m "not slow"        without the compiled chain (Brian2, a C++ compiler)

The checks against SBI's own programs need two clones (skipped otherwise):
    SBI_PIPELINE_DIR   Simulation-Based-Inference sci/coarse, hpc/pipeline
    SBIX_DIR           Sbi-extractor
Pure ASCII, LF line endings.
"""
import os
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import spec_world as SW  # noqa: E402

for p in (str(SW.COMPARE), str(SW.LCD)):
    if p not in sys.path:
        sys.path.insert(1, p)


def pytest_configure(config):
    config.addinivalue_line('markers', 'slow: compiled simulations (Brian2 and a C++ compiler), minutes')


@pytest.fixture(scope='session')
def lib(tmp_path_factory):
    """Campaign n02's code, patched by hand from the root pipeline."""
    return SW.n02_library(tmp_path_factory.mktemp('n02') / 'lib')


@pytest.fixture(scope='session')
def registry(lib):
    return SW.registry_of(lib)


@pytest.fixture()
def clone(tmp_path):
    """A copy of the tracked code, for the scripts that write beside themselves."""
    return SW.scratch_clone(tmp_path / 'clone')


@pytest.fixture(scope='session')
def stubs(tmp_path_factory):
    return SW.stub_pbs(tmp_path_factory.mktemp('pbs') / 'bin')


@pytest.fixture(scope='session')
def sbi():
    """(SBI's hpc/pipeline, the extractor) or a skip with the reason."""
    a, b = os.environ.get('SBI_PIPELINE_DIR', ''), os.environ.get('SBIX_DIR', '')
    if not (a and (Path(a) / 'projects' / 'linddup' / 'window_test' / 'wt_bank.py').is_file()):
        pytest.skip('SBI_PIPELINE_DIR does not name SBI sci/coarse hpc/pipeline')
    if not (b and (Path(b) / 'sim_observable.py').is_file()):
        pytest.skip('SBIX_DIR does not name the Sbi-extractor clone')
    return Path(a), Path(b)
