import os
import pathlib

import numpy as np
import pandas as pd
import pytest

import yaeos

PATH = pathlib.Path(os.path.abspath(os.path.dirname(__file__)))
DATA_PATH = PATH / "datasets"


@pytest.fixture
def data_path():
    return DATA_PATH.joinpath


@pytest.fixture
def data_co2_c6_pxy(data_path):
    tc = [304.1, 504.0]
    pc = [73.75, 30.12]
    w = [0.4, 0.299]
    return pd.read_csv(data_path("co2_c6.csv")), tc, pc, w


@pytest.fixture(scope="module")
def oil_b71():
    """PR78 + QMR model and feed of the 16-component oil B71."""
    tc = [304.2, 126.2, 190.6, 305.4, 369.8, 408.1, 425.2, 460.4, 469.6,
          506.35, 566.55, 647.06, 719.44, 784.93, 846.33, 919.39]
    pc = [72.8, 33.5, 45.4, 48.2, 41.9, 36.0, 37.5, 33.4, 33.3, 33.9, 25.3,
          19.1, 14.2, 10.5, 7.5, 4.76]
    w = [0.225, 0.04, 0.008, 0.098, 0.152, 0.176, 0.193, 0.227, 0.251, 0.299,
         0.3884, 0.5289, 0.6911, 0.8782, 1.1009, 1.4478]
    kij = np.zeros((16, 16))
    rows = [
        [0.0, -0.02, 0.075, 0.08, 0.08, 0.085, 0.085, 0.085, 0.085, 0.095,
         0.095, 0.095, 0.095, 0.095, 0.095, 0.095],
        [-0.02, 0.0, 0.08, 0.07, 0.07, 0.06, 0.06, 0.06, 0.06, 0.05, 0.1,
         0.12, 0.12, 0.12, 0.12, 0.12],
        [0.075, 0.08, 0.0, 0.003, 0.01, 0.018, 0.018, 0.025, 0.026, 0.036,
         0.049, 0.073, 0.098, 0.124, 0.149, 0.181],
    ]
    for i, row in enumerate(rows):
        kij[i, :] = row
        kij[:, i] = row
    model = yaeos.PengRobinson78(
        tc, pc, w,
        mixrule=yaeos.QMR(kij=kij, lij=np.zeros((16, 16))),
    )
    z = np.array([
        0.710319, 0.001392, 0.04727, 0.011687, 0.008613, 0.001044, 0.009541,
        0.004582, 0.006235, 0.009628, 0.05340408, 0.04752839, 0.03690424,
        0.02809752, 0.01705432, 0.00670045,
    ])
    return model, z / z.sum()
