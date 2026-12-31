import numpy as np
import pandas as pd
from scipy import fft as _sfft
from scipy import stats as _stats
import matplotlib.pyplot as plt

def _binning(var1, var2, bins):
    # mean, median, q25, q75 of var1 in bins of var2 (lower edge included, upper edge excluded); same as binning() in R
    var1 = np.asarray(var1, dtype=float)
    var2 = np.asarray(var2, dtype=float)
    if var1.shape != var2.shape:
        raise ValueError("var1 and var2 have to have the same length.")
    nb = len(bins)
    out = np.full((nb - 1, 4), np.nan)
    with np.errstate(invalid="ignore"):
        for i in range(1, nb):
            sub = var1[(var2 >= bins[i - 1]) & (var2 < bins[i])]
            sub = sub[~np.isnan(sub)]
            if sub.size > 0:
                out[i - 1] = [np.mean(sub), np.median(sub), np.quantile(sub, 0.25), np.quantile(sub, 0.75)]
    return out


def _nextn(n):
    # smallest integer >= n with only the prime factors 2, 3, 5 (as stats::nextn)
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0:
                m //= p
        if m == 1:
            return n
        n += 1


#' Spectrum of timeseries (equivalent of stats::spectrum() in R)
#'
#'@description Calculates and plots the averaged turbulence spectrum. The raw periodogram is calculated as in \code{stats::spectrum()} (linear detrending, 10 % cosine taper, zero-padding to a fast length) with frequency in cycles per sample
#'@param ts timeseries
#'@param nbins number of bins used to average the spectrum, default \code{nbins=100}
#'@param plot should the spectrum be plotted? default \code{plot=True}
#'@param na_rm should NaN values be removed from the timeseries? default \code{na_rm=True}
#'
#'@return array with two columns: log10 of the (upper) bin edges of the frequency [log10(1/sample)] and the binned (median) spectrum
#'@export
#'
#'@examples
#'rng=np.random.default_rng(5)
#'ts=rng.normal(size=1000)
#'calc_spectrum(ts,nbins=100,plot=False)
#'
def calc_spectrum(ts, nbins=100, plot=True, na_rm=True):
    ts = np.asarray(ts, dtype=float)
    ts = ts[~np.isnan(ts)]
    n = len(ts)
    #periodogram as stats::spectrum (taper=0.1, detrend=TRUE, fast=TRUE)
    t = np.arange(1, n + 1)
    t = t - t.mean()
    x = ts - ts.mean() - t * np.sum(t * (ts - ts.mean())) / np.sum(t ** 2)
    m = int(np.floor(n * 0.1))
    if m > 0:
        w = 0.5 * (1 - np.cos(np.pi * np.arange(1, 2 * m, 2) / (2 * m)))
        x = x * np.concatenate([w, np.ones(n - 2 * m), w[::-1]])
    nfft = _nextn(n)
    xp = np.concatenate([x, np.zeros(nfft - n)])
    pgram = np.abs(np.fft.fft(xp)) ** 2 / n
    nspec = nfft // 2
    freq = np.arange(1, nspec + 1) / nfft
    spec = pgram[1:nspec + 1] / (1 - (5 / 8) * 0.1 * 2)
    bins = np.linspace(np.log10(np.nanmin(freq)), np.log10(np.nanmax(freq)), nbins) #log10 of frequency bin edges
    sbin = _binning(spec, freq, 10 ** bins)
    xb = bins[1:]
    yb = sbin[:, 1]
    if plot:
        with np.errstate(invalid="ignore", divide="ignore"):
            ly = np.log10(yb)
        ok = ~np.isnan(ly)
        fig, ax = plt.subplots()
        ax.plot(xb, ly, "o", ms=4)
        ax.set_title("Spectrum")
        ax.set_xlabel("frequency")
        ax.set_ylabel("spectrum")
        ticks = np.arange(-10, 1)
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(10.0 ** k) for k in ticks])
        if ok.any():
            ax.set_xlim(xb[ok].min(), xb[ok].max())
            fit = _stats.linregress(xb[ok], ly[ok])
            print("linear fit of log10(spectrum) ~ log10(frequency): slope=%.4f (se %.4f), intercept=%.4f, R2=%.4f" %
                  (fit.slope, fit.stderr, fit.intercept, fit.rvalue ** 2))
    return np.column_stack([xb, yb])


#' Frequency spectrum (1D)
#'
#'@description Calculates and plots turbulence spectrum (in time) calculated using FFT or DCT (and optionally bins it)
#'@param ts timeseries of the variable for which the spectrum should be calculated
#'@param tres time resolution [s] of the given timeseries, default \code{tres=0.05} for 20 Hz
#'@param nbins number of bins used to average the spectrum, default \code{nbins=None}, i.e. no binning is applied (the number of bins equals the number of unbinned spectral estimates)
#'@param method method used to calculate the spectrum, can be either "fft" (fast Fourier transform) or "dct" (discrete cosine transform), default "fft"
#'@param na_rm should NaN values be removed from the timeseries? default \code{na_rm=True}
#'@param plot should the spectrum be plotted? default \code{plot=True}
#'@param kwargs further arguments passed to the plot function (matplotlib \code{plot})
#'
#'@return DataFrame with columns frequency [1/s] and spectrum (amplitude spectrum in units of ts, binned if nbins is given); note that the FFT amplitudes are normalised by the series length whereas the DCT coefficients are orthonormal (not comparable in magnitude)
#'@export
#'
#'@examples
#'rng=np.random.default_rng(5)
#'ts=rng.normal(size=1000)
#'calc_spectrum1D(ts) #no binning
#'calc_spectrum1D(ts,nbins=100) #binning
#'
def calc_spectrum1D(ts, tres=0.05, nbins=None, method="fft", na_rm=True, plot=True, **kwargs):
    ts = np.asarray(ts, dtype=float)
    if na_rm:
        ts = ts[~np.isnan(ts)]
    nt = len(ts)
    if method.lower() == "fft":
        spec = np.fft.fft(ts)
        h = nt // 2
        ssb = spec[:h].copy() #single side band
        ssb[1:h] = 2 * ssb[1:h] #fold the negative frequencies onto the positive ones
        spec = np.abs(ssb) / nt #normalization (peak amplitude of a sine wave equals its amplitude)
        freq = np.arange(0, h) / (tres * nt)
    elif method.lower() == "dct":
        spec = np.abs(_sfft.dct(ts, type=2, norm="ortho"))
        freq = np.arange(0, nt) / (2 * tres * nt) #DCT index k corresponds to frequency k/(2*N*dt)
    else:
        raise ValueError("method has to be 'fft' or 'dct'.")
    out = pd.DataFrame({"frequency": freq, "spectrum": spec})
    if nbins is not None:
        fbins = np.exp(np.linspace(np.log(np.min(freq[1:])), np.log(np.max(freq)), nbins))
        xbinned = _binning(spec, freq, fbins)
        fmid = (fbins[1:] + fbins[:-1]) / 2
        out = pd.DataFrame({"frequency": fmid, "spectrum": xbinned[:, 1]})
    if plot:
        fig, ax = plt.subplots()
        kwargs.setdefault("marker", "o")
        kwargs.setdefault("linestyle", "none")
        ax.plot(out["frequency"], out["spectrum"], **kwargs)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("frequency [1/s]")
        ax.set_ylabel("spectrum")
        ax.axvline(1 / (2 * tres), ls=":", c="C0") #nyquist frequency
    return out


#' Spatial spectrum (2D)
#'
#'@description Calculates and plots turbulence spectrum (in space) calculated using FFT or DCT (and optionally bins it)
#'@param field two-dimensional input field (array, nx x ny)
#'@param xres spatial resolution in x-direction [m]
#'@param yres spatial resolution in y-direction [m], default \code{yres=None} meaning that the field is equidistant and \code{yres=xres} is used
#'@param nbins number of bins used to average the spectrum, default \code{nbins=None}, i.e. \code{nbins=min(nx,ny)} is used
#'@param method method used to calculate the spectrum, can be either "fft" or "dct", default "fft"
#'@param plot should the spectrum be plotted? default \code{plot=True}
#'@param kwargs further arguments passed to the plot function (matplotlib \code{plot})
#'
#'@return DataFrame with columns wavenumber [1/m] and spectrum (binned median of the absolute value of the 2D transform)
#'@export
#'
#'@examples
#'rng=np.random.default_rng(5)
#'field=rng.normal(size=(100,100))
#'calc_spectrum2D(field,xres=100) #equidistant grid, no binning, fft
#'calc_spectrum2D(field,xres=100,yres=200) #non-equidistant grid
#'calc_spectrum2D(field,xres=100,nbins=1000,method="dct") #binning, dct
#'
def calc_spectrum2D(field, xres=1000, yres=None, nbins=None, method="fft", plot=True, **kwargs):
    field = np.asarray(field, dtype=float)
    nx, ny = field.shape
    if yres is None:
        yres = xres
    if method.lower() == "fft":
        kx = np.sort(fftfreq(nx, xres)) #sorted frequencies = fftshift(fftfreq)
        ky = np.sort(fftfreq(ny, yres))
        k = calc_k2d(kx, ky)
        spec = np.fft.fftshift(np.abs(np.fft.fft2(field)))
    elif method.lower() == "dct":
        kx = np.arange(0, nx) / (2 * nx * xres) #DCT index k corresponds to wavenumber k/(2*N*dx)
        ky = np.arange(0, ny) / (2 * ny * yres)
        k = calc_k2d(kx, ky)
        spec = np.abs(_sfft.dctn(field, type=2, norm="ortho"))
    else:
        raise ValueError("method has to be 'fft' or 'dct'.")
    if nbins is None:
        nbins = min(nx, ny)
    kbins = np.exp(np.linspace(np.log(np.min(k[k > 0])), np.log(np.max(k[np.isfinite(k)])), nbins))
    xbinned = _binning(spec.ravel(order="F"), k.ravel(order="F"), kbins)
    kmid = (kbins[1:] + kbins[:-1]) / 2
    out = pd.DataFrame({"wavenumber": kmid, "spectrum": xbinned[:, 1]})
    if plot:
        fig, ax = plt.subplots()
        kwargs.setdefault("marker", "o")
        kwargs.setdefault("linestyle", "none")
        ax.plot(out["wavenumber"], out["spectrum"], **kwargs)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("wavenumber [1/m]")
        ax.set_ylabel("spectrum")
    return out


#' FFT frequency
#'
#'@description Returns FFT sampling frequencies (same as numpy.fft.fftfreq)
#'@param n length
#'@param res resolution (sample spacing, default: \code{res=1})
#'
#'@return array of length n containing FFT frequencies [1/res]
#'@export
#'
#'@examples
#'fftfreq(10)
#'
def fftfreq(n, res=1):
    if n % 2 == 0:
        freq = np.concatenate([np.arange(0, n // 2), np.arange(-(n // 2), 0)]) / (res * n)
    else:
        freq = np.concatenate([np.arange(0, (n - 1) // 2 + 1), np.arange(-(n - 1) // 2, 0)]) / (res * n)
    return freq


#' Calculates 2d (horizontal) wavenumber matrix from kx, ky
#'
#'@description Calculates 2d (horizontal) wavenumber matrix from kx, ky
#'@param kx wavenumber in x-direction
#'@param ky wavenumber in y-direction
#'
#'@return array (len(kx) x len(ky)) with the total spatial (horizontal) wavenumber k
#'@export
#'
#'@examples
#'kx=np.arange(1,11)/10
#'ky=np.arange(1,9)/8
#'k=calc_k2d(kx,ky)
#'
def calc_k2d(kx, ky):
    kx = np.asarray(kx, dtype=float)
    ky = np.asarray(ky, dtype=float)
    return np.sqrt(kx[:, None] ** 2 + ky[None, :] ** 2)
