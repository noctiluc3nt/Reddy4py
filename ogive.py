import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from .multiresolution_decomposition import _plot_median_mean

#' Calculates Ogive (cumulative distribution function from cospectrum) based on MRD
#'
#'@description Calculates Ogive from MRD spectrum (cumulative sum of the MRD from the smallest scale up to each scale)
#'@param mrd an object returned from \code{calc_mrd}
#'@param plot logical, should the ogive be plotted? default \code{plot=True}
#'@param kwargs arguments passed to \code{plot_ogive}
#'@return ogive as DataFrame with columns index, m, scale, time [s], mean, median, q25, q75
#'@export
#'
#'@examples
#'rng=np.random.default_rng(5)
#'mrd_test=calc_mrd(rng.normal(size=2**10),plot=False)
#'ogive_test=calc_ogive(mrd_test,plot=False)
#'
def calc_ogive(mrd, plot=True, **kwargs):
    ogive = pd.DataFrame({"index": np.asarray(mrd["index"]), "m": np.asarray(mrd["m"]),
                          "scale": np.asarray(mrd["scale"]), "time": np.asarray(mrd["time"], dtype=float)})
    for key in ["mean", "median", "q25", "q75"]:
        v = np.asarray(mrd[key], dtype=float)
        ogive[key] = np.cumsum(v[::-1])[::-1] #sum over inds i:nt
    if plot:
        plot_ogive(ogive, **kwargs)
    return ogive


#' Plotting Ogive
#'
#'@description Plots ogive
#'@param ogive an object returned from \code{calc_ogive}
#'@param xlab x-axis label (optional)
#'@param ylab y-axis label (optional)
#'@param ylim y-axis limits (optional)
#'@param ax matplotlib axes to plot into (optional, default: new figure)
#'@param kwargs more arguments passed to the matplotlib plot function
#'@return the matplotlib axes of the plot with logarithmic time scale
#'@export
#'
#'@examples
#'rng=np.random.default_rng(5)
#'mrd_test=calc_mrd(rng.normal(size=2**10),plot=False)
#'plot_ogive(calc_ogive(mrd_test,plot=False))
#'
def plot_ogive(ogive, xlab=None, ylab=None, ylim=None, ax=None, **kwargs):
    return _plot_median_mean(ogive, "Ogive", xlab, ylab, ylim, ax, **kwargs)


def _sigmoid(x, L1, L2, k, x0):
    return L2 + (L1 - L2) / (1 + np.exp(-k * (x - x0)))


#' Fits sigmoid curve to ogive
#'
#'@description Fits a sigmoid curve of the form L2+(L1-L2)/(1+exp(-k*(x-x0))) (with: L1: upper asymptote, L2: lower asymptote, k: slope, x0: midpoint) to an ogive using Levenberg-Marquardt least squares (scipy.optimize.curve_fit)
#'@param x x-values (time-axis) or directly an ogive (DataFrame) from \code{calc_ogive}
#'@param y y-values (ogive) (if x is a vector)
#'@return dict with the fitted parameters \code{L1, L2, k, x0} (\code{params}), their covariance matrix (\code{cov}), the order of the parameters (\code{names}) and the fitted function (\code{func})
#'
#'@export
#'
def fit_sigmoid_ogive(x, y=None):
    if isinstance(x, pd.DataFrame):
        y = x["median"].to_numpy(dtype=float)
        x = x["time"].to_numpy(dtype=float)
    else:
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        if x.shape != y.shape:
            raise ValueError("x and y have to be vectors of the same length.")
    ok = ~(np.isnan(x) | np.isnan(y)) #nls omits missing values
    x, y = x[ok], y[ok]
    r = np.corrcoef(x, y)[0, 1] if len(x) > 1 else np.nan
    direction = 1.0 if r > 0 else -1.0 #monotonically increasing/decreasing
    p0 = [np.max(y), np.min(y), direction, np.median(x)]
    names = ["L1", "L2", "k", "x0"]
    with np.errstate(over="ignore"):
        popt, pcov = curve_fit(_sigmoid, x, y, p0=p0, method="lm", maxfev=5000)
    return {"params": dict(zip(names, popt)), "cov": pcov, "names": names, "func": _sigmoid}
