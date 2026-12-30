"""Comparison of Reddy4py with the R package Reddy on synthetic high-frequency data.

The same CSV file is processed by `ec_processing_realtime` (Python) and `EC_processing_realtime`
(R, ec-processing-real-time.R); the processed fluxes and statistics must agree.
The tests are skipped if Rscript is not found (set REDDY_RSCRIPT to the Rscript executable).
Run from the repository root:  python -m unittest discover -s Reddy4py/tests -v
"""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import Reddy4py as R  # noqa: E402
from synthetic_data import make_synthetic  # noqa: E402


def find_rscript():
    for c in (os.environ.get("REDDY_RSCRIPT"), shutil.which("Rscript"), "/tmp/renv/bin/Rscript"):
        if c and os.path.exists(c):
            return c
    return None


RSCRIPT = find_rscript()

# columns compared: (name, relative tolerance, absolute tolerance)
COMPARE = [
    ("u_mean", 1e-6, 1e-8), ("v_mean", 1e-6, 1e-6), ("w_mean", 1e-6, 1e-8), ("Ts_mean", 1e-8, 0),
    ("h2o_mean", 1e-8, 0), ("co2_mean", 1e-8, 0), ("ch4_mean", 1e-8, 0),
    ("u_sd", 1e-6, 0), ("v_sd", 1e-6, 0), ("w_sd", 1e-6, 0), ("Ts_sd", 1e-6, 0),
    ("h2o_sd", 1e-6, 0), ("co2_sd", 1e-6, 0), ("ch4_sd", 1e-6, 0),
    ("wd", 1e-6, 1e-6), ("ws", 1e-6, 0),
    ("cov_uw", 1e-6, 1e-9), ("cov_vw", 1e-6, 1e-9), ("cov_uv", 1e-6, 1e-9),
    ("cov_wTs", 1e-6, 1e-9), ("cov_h2ow", 1e-6, 1e-9), ("cov_co2w", 1e-6, 1e-9), ("cov_ch4w", 1e-6, 1e-9),
    ("cov_wT_snd", 1e-6, 1e-9),
    ("ustar", 1e-6, 0), ("tke", 1e-6, 0), ("L", 1e-5, 0), ("zeta", 1e-5, 0),
    ("sh", 1e-6, 1e-6), ("lh", 1e-6, 1e-6), ("co2_flux", 1e-6, 1e-8), ("ch4_flux", 1e-6, 1e-10),
    ("rotation_angle1", 1e-6, 1e-6), ("rotation_angle2", 1e-6, 1e-6),
    ("nr_spikes_u", 0, 0), ("nr_spikes_co2", 0, 0),
]


@unittest.skipIf(RSCRIPT is None, "Rscript not available")
class TestPythonVsR(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="reddy_cmp_")
        cls.df = make_synthetic(n=72000, seed=11)
        cls.infile = os.path.join(cls.tmp, "hf.csv")
        cls.df.to_csv(cls.infile, index=False)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def _r(self, despiking):
        outfile = os.path.join(self.tmp, f"r_{despiking}.csv")
        p = subprocess.run([RSCRIPT, os.path.join(HERE, "run_reddy_R.R"), ROOT, self.infile, outfile, str(despiking).upper()],
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr[-2000:])
        return pd.read_csv(outfile)

    def _py(self, despiking):
        d = self.df
        return R.ec_processing_realtime(d.u, d.v, d.w, d.temp, d.h2o, d.co2, d.ch4,
                                        time_resolution=0.05, time_averaging=30, measurement_height=4.4,
                                        do_despiking=despiking, store=False, pressure=101325)

    def _compare(self, despiking):
        r, p = self._r(despiking), self._py(despiking)
        self.assertEqual(len(r), len(p))
        for col, rtol, atol in COMPARE:
            with self.subTest(column=col, despiking=despiking):
                np.testing.assert_allclose(p[col].to_numpy(float), r[col].to_numpy(float),
                                           rtol=rtol, atol=atol, err_msg=col)

    def test_same_fluxes_without_despiking(self):
        self._compare(False)

    def test_same_fluxes_with_despiking(self):
        self._compare(True)


if __name__ == "__main__":
    unittest.main()
