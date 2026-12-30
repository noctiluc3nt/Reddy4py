"""Synthetic high-frequency eddy-covariance data with known (prescribed) covariances.

Units follow the Reddy processing convention: u, v, w [m/s], Ts [K], H2O [mmol/mol, dry mole fraction],
CO2 [umol/mol, dry mole fraction], CH4 [mg/m^3, density].
"""
import numpy as np
import pandas as pd

COLUMNS = ["u", "v", "w", "temp", "h2o", "co2", "ch4"]


def _ar1(rng, n, phi):
    """unit-variance AR(1) noise (gives the series a realistic autocorrelation)"""
    e = rng.standard_normal(n) * np.sqrt(1 - phi**2)
    x = np.empty(n)
    x[0] = rng.standard_normal()
    for i in range(1, n):
        x[i] = phi * x[i - 1] + e[i]
    return x


def make_synthetic(n=72000, fs=20.0, seed=1, n_spikes=5, wind_dir_deg=250.0):
    """Return a DataFrame with columns u, v, w, temp, h2o, co2, ch4 (default: 2 x 30 min at 20 Hz).

    The scalar fluctuations are linear combinations of w and independent noise, so that
    cov(w, temp) ~ 0.08 K m/s, cov(w, h2o) ~ 0.03 mmol/mol m/s, cov(w, co2) ~ -0.8 umol/mol m/s,
    cov(w, ch4) ~ 0.002 mg/m^3 m/s. A few outliers (spikes) are added to u and co2.
    """
    rng = np.random.default_rng(seed)
    w_f = 0.3 * _ar1(rng, n, 0.97)
    u_f = -0.25 * w_f / 0.3 * 0.3 + 0.8 * _ar1(rng, n, 0.99)  # negative cov(u,w): downward momentum flux
    v_f = 0.6 * _ar1(rng, n, 0.99)
    # mean wind from the direction wind_dir_deg (meteorological convention)
    ws = 4.0
    th = np.deg2rad(wind_dir_deg)
    u = -ws * np.sin(th) + u_f
    v = -ws * np.cos(th) + v_f
    w = 0.02 + w_f
    temp = 281.0 + 0.9 * w_f + 0.15 * _ar1(rng, n, 0.98)
    h2o = 7.0 + 0.4 * w_f + 0.1 * _ar1(rng, n, 0.98)
    co2 = 415.0 - 8.0 * w_f + 1.5 * _ar1(rng, n, 0.98)
    ch4 = 1.30 + 0.02 * w_f + 0.01 * _ar1(rng, n, 0.98)
    df = pd.DataFrame({"u": u, "v": v, "w": w, "temp": temp, "h2o": h2o, "co2": co2, "ch4": ch4})
    for k in rng.choice(n, size=n_spikes, replace=False):
        df.loc[k, "u"] += 40.0
        df.loc[k, "co2"] += 400.0
    return df
