from pathlib import Path

import pytest


@pytest.fixture(scope="session")
def matlab_reference():
    scipy_io = pytest.importorskip("scipy.io")
    path = Path(__file__).resolve().parents[1] / "reference" / "harbut_regression_reference.mat"
    return scipy_io.loadmat(path, squeeze_me=True, struct_as_record=False)
