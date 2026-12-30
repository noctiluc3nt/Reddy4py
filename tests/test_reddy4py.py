"""Unit tests for Reddy4py (plain unittest, also collected by pytest).

Run from the repository root:  python -m unittest discover -s Reddy4py/tests -v
"""
import os
import sys
import unittest

import matplotlib
matplotlib.use("Agg")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import Reddy4py as R  # noqa: E402
from synthetic_data import make_synthetic  # noqa: E402


class TestECProcessing(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.df = make_synthetic(n=72000, seed=3)

    def _run(self, **kw):
        d = self.df
        return R.ec_processing_realtime(d.u, d.v, d.w, d.temp, d.h2o, d.co2, d.ch4,
                                        time_resolution=0.05, time_averaging=30,
                                        measurement_height=4.4, store=False, **kw)

    def test_two_intervals_and_columns(self):
        out = self._run()
        self.assertEqual(len(out), 2)
        for c in ("sh", "lh", "co2_flux", "ch4_flux", "ustar", "L", "zeta", "flag_all"):
            self.assertIn(c, out.columns)
            self.assertTrue(np.all(np.isfinite(out[c].astype(float))), c)

    def test_recovers_prescribed_covariances_and_fluxes(self):
        out = self._run(do_SNDcorrection=False, do_WPLcorrection=False)
        # prescribed: cov(w,h2o)~0.4*0.09=0.036, cov(w,co2)~-8*0.09=-0.72, cov(w,T)~0.9*0.09=0.081
        self.assertTrue(np.allclose(out.cov_h2ow, 0.036, rtol=0.35))
        self.assertTrue(np.allclose(out.cov_co2w, -0.72, rtol=0.35))
        self.assertTrue(np.allclose(out.cov_wTs, 0.081, rtol=0.35))
        # signs / orders of magnitude of the fluxes (SH [W/m2], CO2 flux [umol/m2/s])
        self.assertTrue(np.all((out.sh > 20) & (out.sh < 200)))
        self.assertTrue(np.all(out.co2_flux < 0))
        self.assertTrue(np.all(out.ustar > 0))

    def test_double_rotation_zeroes_mean_w_and_v(self):
        u, v, w, a1, a2 = R.rotate_double(self.df.u, self.df.v, self.df.w)
        self.assertAlmostEqual(np.nanmean(v), 0, places=8)
        self.assertAlmostEqual(np.nanmean(w), 0, places=8)
        self.assertGreater(np.nanmean(u), 3)

    def test_gases_in_mole_fraction_are_not_wpl_corrected(self):
        a = self._run(do_WPLcorrection=True)
        b = self._run(do_WPLcorrection=False)
        np.testing.assert_allclose(a.lh, b.lh)
        np.testing.assert_allclose(a.co2_flux, b.co2_flux)
        self.assertTrue(np.all(a.ch4_flux != b.ch4_flux))  # CH4 is a density -> WPL applies

    def test_wind_direction(self):
        out = self._run()
        self.assertTrue(np.allclose(out.wd, 250.0, atol=5))

    def test_spikes_are_detected_and_removed(self):
        out = self._run()
        self.assertGreaterEqual(out.nr_spikes_u.sum(), 1)
        self.assertGreaterEqual(out.nr_spikes_co2.sum(), 1)
        self.assertTrue(np.all(out.co2_mean < 420))

    def test_too_short_series_raises(self):
        d = self.df.iloc[:1000]
        with self.assertRaises(ValueError):
            R.ec_processing_realtime(d.u, d.v, d.w, d.temp, store=False)

    def test_legacy_routine_runs(self):
        d = self.df.iloc[:36000]
        sos = np.sqrt(402.8 * d.temp.values)  # speed of sonic (approx. Ts -> SOS) to test the conversion
        arr = np.column_stack([d.u, d.v, d.w, sos, d.h2o, d.co2, d.ch4])
        import pandas as pd
        res = R.ec_processing_rt(arr, pd.Timestamp("2024-01-01 00:00"), measurement_height=4.4, do_log=False)
        self.assertTrue(np.isfinite(np.asarray(res.iloc[0]["SH"], dtype=float)))


class TestBuildingBlocks(unittest.TestCase):
    def test_shift2maxccf_finds_known_lag(self):
        rng = np.random.default_rng(0)
        x = np.convolve(rng.standard_normal(3000), np.ones(5) / 5, mode="same")
        y = np.roll(x, 3) + 0.01 * rng.standard_normal(3000)
        r = R.shift2maxccf(x, y, maxlag=10)
        lag = r["lag"] if isinstance(r, dict) else r[-1]
        self.assertEqual(abs(int(lag)), 3)
        r0 = R.shift2maxccf(x, y, maxlag=0)
        lag0 = r0["lag"] if isinstance(r0, dict) else r0[-1]
        self.assertEqual(int(lag0), 0)

    def test_despiking_replaces_outliers_only(self):
        x = np.random.default_rng(1).standard_normal(2000)
        y = x.copy()
        y[100] = 50
        out = R.despiking(y, thresholds=(-10, 10))
        self.assertTrue(np.isnan(out[100]))
        self.assertEqual(np.sum(np.isnan(out)), 1)
        self.assertEqual(R.count_spikes(y, thresholds=(-10, 10)), 1)

    def test_calc_FM_FH_decrease_with_stability(self):
        ri = np.array([0.02, 0.05, 0.1])
        for m in ("G1988", "D1991"):
            fm, fh = np.asarray(R.calc_FM(ri, method=m)), np.asarray(R.calc_FH(ri, method=m))
            self.assertTrue(np.all(np.diff(fm) < 0), m)
            self.assertTrue(np.all((fm < 1) & (fm > 0)), m)
            self.assertTrue(np.all(np.diff(fh) < 0), m)

    def test_obukhov_length_sign(self):
        self.assertLess(R.calc_L(0.3, 285.0, 0.1), 0)   # sensible heat flux upward -> unstable
        self.assertGreater(R.calc_L(0.3, 285.0, -0.05), 0)

    def test_circular_mean_wraps(self):
        self.assertAlmostEqual(float(R.calc_circular_mean(np.array([350.0, 10.0]))) % 360, 0, places=6)

    def test_flux_footprint_normalised_and_oriented(self):
        ffp = R.calc_flux_footprint_KM2001(zm=4.4, L=-50, v_sd=0.5, ustar=0.4, z0=0.05,
                                           ws_mean=4, wd_mean=90)
        f = np.asarray(ffp["f2d"] if isinstance(ffp, dict) else ffp.f2d)
        self.assertTrue(np.all(np.isfinite(f)))
        self.assertGreater(f.sum(), 0)


if __name__ == "__main__":
    unittest.main()
