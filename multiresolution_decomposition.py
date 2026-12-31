import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

#' Multiresolution Decomposition (MRD) according to Vickers and Mahrt, 2003
#'
#'@description Calculates multiresolution decomposition (MRD) according to Vickers and Mahrt, 2003. The series is linearly interpolated onto the length 2^M (largest power of two <= length)
#'@param var1 timeseries of a variable
#'@param var2 timeseries of another variable to calculate the cospectrum of \code{var1} and \code{var2}, optional (default is \code{None})
#'@param time_res time resolution of the given timeseries in seconds (e.g., \code{time_res = 0.05} for 20 Hz)
#'@param plot logical, should the MRD spectrum be plotted? default \code{plot=True}
#'@param kwargs arguments passed to \code{plot_mrd}
#'@return MRD as DataFrame with columns: index, m, scale, time [s], mean, median, q25, q75 (units: variance of var1, or covariance of var1 and var2)
#'@export
#'
#'@examples
#'series=[1,3,2,5,1,2,1,3] #example used in Vickers and Mahrt, 2003
#'calc_mrd(series)
#'
def calc_mrd(var1, var2=None, time_res=0.05, plot=True, **kwargs):
    var1 = np.asarray(var1, dtype=float)
    nf = len(var1)
    M = int(np.floor(np.log2(nf)))
    while 2 ** (M + 1) <= nf:
        M += 1
    while 2 ** M > nf:
        M -= 1
    n = 2 ** M
    def _interp(v):
        # as approx(v,n=2^M): NaN removed, linear interpolation on equidistant points from first to last index
        idx = np.arange(1, len(v) + 1, dtype=float)
        ok = ~np.isnan(v)
        return np.interp(np.linspace(1, len(v), n), idx[ok], v[ok])
    var1 = _interp(var1)
    if var2 is not None:
        var2 = _interp(np.asarray(var2, dtype=float))
    mrd_mean = np.full(M + 1, np.nan)
    mrd_median = np.full(M + 1, np.nan)
    mrd_q25 = np.full(M + 1, np.nan)
    mrd_q75 = np.full(M + 1, np.nan)
    var1 = var1 - np.nanmean(var1)
    if var2 is not None:
        var2 = var2 - np.nanmean(var2)
    for i in range(M + 1):
        seg = 2 ** (M - i)
        v1 = var1.reshape(-1, seg)
        wn = np.nanmean(v1, axis=1)
        if var2 is None:
            prod = wn ** 2
        else:
            v2 = var2.reshape(-1, seg)
            wn2 = np.nanmean(v2, axis=1)
            prod = wn * wn2
            var2 = (v2 - wn2[:, None]).ravel()
        mrd_mean[M - i] = np.nanmean(prod)
        mrd_median[M - i] = np.nanmedian(prod)
        mrd_q25[M - i] = np.nanquantile(prod, 0.25)
        mrd_q75[M - i] = np.nanquantile(prod, 0.75)
        var1 = (v1 - wn[:, None]).ravel()
    ms = np.arange(M, -1, -1)
    out = pd.DataFrame({"index": np.arange(1, M + 2), "m": ms, "scale": 2 ** ms, "time": time_res * 2.0 ** ms,
                        "mean": mrd_mean[::-1], "median": mrd_median[::-1], "q25": mrd_q25[::-1], "q75": mrd_q75[::-1]})
    if plot:
        plot_mrd(out, **kwargs)
    return out


#' Suggestion of Averaging Time from Multiresolution Decomposition
#'
#'@description Suggested averaging time, i.e. first zero-crossing of MRD (zero-crossings of the piecewise linear interpolation of the median MRD as function of time)
#'@param mrd_out an object returned from \code{calc_mrd}
#'@return array containing all zero crossings [s] (in ascending order, empty if none)
#'@export
#'
#'@examples
#'rng=np.random.default_rng(5)
#'mrd_test=calc_mrd(rng.normal(size=2**10),plot=False)
#'suggest_avgtime_from_mrd(mrd_test)
#'
def suggest_avgtime_from_mrd(mrd_out):
    t = np.asarray(mrd_out["time"], dtype=float)
    y = np.asarray(mrd_out["median"], dtype=float)
    o = np.argsort(t)
    t, y = t[o], y[o]
    ok = ~np.isnan(y)
    t, y = t[ok], y[ok]
    roots = []
    for i in range(len(t) - 1):
        if y[i] == 0:
            roots.append(t[i])
        elif y[i] * y[i + 1] < 0:
            roots.append(t[i] - y[i] * (t[i + 1] - t[i]) / (y[i + 1] - y[i]))
    if len(t) > 0 and y[-1] == 0:
        roots.append(t[-1])
    return np.array(roots)


#' Plotting Multiresolution Decomposition
#'
#'@description Plots multiresolution decomposition (MRD)
#'@param mrd_out an object returned from \code{calc_mrd}
#'@param suggest_avgtime logical, should the suggested averaging time be plotted? default \code{True}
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
#'plot_mrd(mrd_test)
#'
def plot_mrd(mrd_out, suggest_avgtime=True, xlab=None, ylab=None, ylim=None, ax=None, **kwargs):
    ax = _plot_median_mean(mrd_out, "MRD", xlab, ylab, ylim, ax, **kwargs)
    if suggest_avgtime:
        zerox = suggest_avgtime_from_mrd(mrd_out)
        if len(zerox) > 0:
            ax.axvline(np.log10(zerox[0]), color="orangered")
            print("suggested averaging time (i.e. first zero-crossing): %.2f min" % (zerox[0] / 60))
        else:
            print("No zero-crossing of the MRD (co)spectrum was detected.")
    return ax


def _plot_median_mean(d, default_ylab, xlab, ylab, ylim, ax, **kwargs):
    # common part of plot_mrd and plot_ogive
    ylab = default_ylab if ylab is None else ylab
    xlab = "time [s]" if xlab is None else xlab
    if ax is None:
        fig, ax = plt.subplots()
    lt = np.log10(np.asarray(d["time"], dtype=float))
    q25 = np.asarray(d["q25"], dtype=float)
    q75 = np.asarray(d["q75"], dtype=float)
    if ylim is None and not (np.all(np.isnan(q25)) or np.all(np.isnan(q75))):
        ylim = (np.nanmin(q25), np.nanmax(q75))
    kw = dict(lw=2, marker="x", color="C0")
    kw.update(kwargs)
    ax.plot(lt, d["median"], label="median", **kw)
    ax.fill_between(lt, q25, q75, color=(0, 0, 0.9), alpha=0.1, lw=0)
    ax.plot(lt, d["mean"], lw=2, color="k", marker=".", label="mean")
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    if ylim is not None:
        ax.set_ylim(ylim)
    ax.set_xticks(np.arange(-1, 5))
    ax.set_xticklabels([str(10.0 ** k) for k in range(-1, 5)])
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index("mean"), labels.index("median")]
    ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="upper left")
    ax.axvline(np.log10(60), ls=":", c="k")
    ax.axvline(np.log10(60 * 30), ls=":", c="k")
    ax.axhline(0, ls=":", c="k")
    return ax
