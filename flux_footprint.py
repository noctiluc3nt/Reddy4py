### flux footprint ###
import numpy as np
import warnings
import math

from scipy.special import gamma as _gamma
from scipy.interpolate import RegularGridInterpolator
from contourpy import contour_generator #matplotlib dependency (replaces R's contourLines)

from .constants import *
from .diagnostics_turbulence import *

#ffp objects are dicts with the same names as the lists in the R version:
#x, y, f2d (shape len(x) x len(y), i.e. f2d[i,j] belongs to (x[i],y[j])), xcontour, ycontour,
#contour_levels, crosswind_integrated, xmax (and x_earth, y_earth, xcontour_earth, ycontour_earth)


def _isna(v):
    return v is None or (np.ndim(v) == 0 and bool(np.isnan(v)))


def _pick(v, i):
    #R-like element access for (recycled) inputs: scalars are recycled, out of range gives NaN
    if v is None:
        return np.nan
    v = np.atleast_1d(np.asarray(v, dtype=float))
    if len(v) == 1:
        return v[0]
    return v[i] if i < len(v) else np.nan


#' Rotate values in a square matrix (port of omnibus::rotateMatrix)
#'
#'@description Rotates the values of a square matrix clockwise by \code{rot} degrees (nearest-neighbour mapping
#' of the cell centres, cells outside the matrix are discarded, cells without value become the mean of the 3x3 neighbourhood;
#' edge cells without value stay NaN)
#'@param x square matrix (2d array)
#'@param rot rotation [deg], clockwise
#'
#'@return rotated matrix (2d array)
#'@keywords internal
def rotate_matrix(x, rot):
    x = np.asarray(x, dtype=float)
    nr, nc = x.shape
    rot = -rot * 2 * np.pi / 360
    xc = np.tile(np.arange(1, nc + 1) - (nc + 1) / 2, (nr, 1))
    yc = np.tile((np.arange(nc, 0, -1) - (nc + 1) / 2)[:nr, None], (1, nc))
    xo = xc.ravel(order="F")
    yo = yc.ravel(order="F")
    val = x.ravel(order="F")
    radius = np.sqrt(xo**2 + yo**2)
    with np.errstate(divide="ignore", invalid="ignore"):
        at = np.arctan(yo / xo)
    theta = (np.where((yo > 0) & (xo > 0), at, 0) + np.where((yo > 0) & (xo < 0), np.pi + at, 0) +
             np.where((yo < 0) & (xo < 0), np.pi + at, 0) + np.where((yo < 0) & (xo > 0), 2 * np.pi + at, 0) +
             np.where((yo > 0) & (xo == 0), np.pi / 2, 0) + np.where((yo == 0) & (xo < 0), np.pi, 0) +
             np.where((yo < 0) & (xo == 0), 1.5 * np.pi, 0))
    newx = np.round(radius * np.cos(theta + rot) + (nc + 1) / 2)
    newy = np.round((nc + 1) / 2 - radius * np.sin(theta + rot))
    ok = (newx >= 1) & (newx <= nc) & (newy >= 1) & (newy <= nr)
    out = np.full((nr, nc), np.nan)
    out[newy[ok].astype(int) - 1, newx[ok].astype(int) - 1] = val[ok] #later cells overwrite earlier ones (as in R)
    #fill holes (rounding) with the mean of the Moore neighbourhood
    valid = ~np.isnan(out)
    v0 = np.where(valid, out, 0.0)
    s = np.zeros((nr - 2, nc - 2))
    n = np.zeros((nr - 2, nc - 2))
    for di in range(3):
        for dj in range(3):
            s += v0[di:nr - 2 + di, dj:nc - 2 + dj]
            n += valid[di:nr - 2 + di, dj:nc - 2 + dj]
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_nb = s / n
    inner = out[1:-1, 1:-1]
    out[1:-1, 1:-1] = np.where(np.isnan(inner), mean_nb, inner)
    return out


#' Flux-Footprint Parametrization (FFP) according to Kljun et al., 2015
#'
#'@description Calculates the Flux-Footprint Parametrization (FFP) according to Kljun et al., 2015
#'@param zm measurement height [m] (effective height above displacement height)
#'@param ws_mean mean horizontal wind speed [m/s] (alternatively you can also use \code{z0})
#'@param wd_mean mean wind direction [deg] (meteorological convention: direction the wind comes from, clockwise from north; x=east, y=north; used to rotate flux footprint, optional). The footprint then extends from the station towards the bearing \code{wd_mean} (unrotated, i.e. along +x, if not given)
#'@param L Obukhov length [m]
#'@param v_sd standard deviation of crosswind [m/s]
#'@param ustar friction velocity [m/s]
#'@param z0 roughness length [m] (either \code{ws_mean} or \code{z0} have to be given; if both are given \code{ws_mean} is used)
#'@param blh boundary-layer height [m]
#'@param contours which contour lines should be calculated? default: \code{contours=seq(0.9,0.1,-0.1)}
#'@param nres number of grid cells used to discretize the flux footprint (integer, default: \code{nres=1000}); the grid spacing follows from the scaling and is not 1 m in general
#'@param plot logical, should the flux footprint be plotted? default \code{plot=True}
#'
#'@return dict containing all relevant flux footprint information (x, y [m], f2d [1/m^2], xcontour, ycontour [m],
#' contour_levels, crosswind_integrated [1/m], xmax [m])
#'
#'@examples
#'#unrotated (i.e. if wind direction not given):
#'#ffp=calc_flux_footprint_Kljun2015(zm=20,ws_mean=2,blh=200,L=-1.5,v_sd=0.6,ustar=0.4,contours=0.8)
#'#rotated (i.e. given wind direction):
#'#ffp=calc_flux_footprint_Kljun2015(zm=20,ws_mean=2,wd_mean=80,blh=200,L=-1.5,v_sd=0.6,ustar=0.4,contours=0.8)
def calc_flux_footprint_Kljun2015(zm, L, v_sd, ustar, blh, ws_mean=np.nan, wd_mean=np.nan, z0=np.nan,
                                  contours=np.arange(0.9, 0.05, -0.1), nres=1000, plot=True):
    nres = int(nres)
    if nres % 2 != 0:
        nres = nres + 1
        warnings.warn("`nres` has been changed to `nres + 1` as an even grid cell number is required. FFP calculation continues.")
    zm, L, v_sd, ustar, blh = (np.float64(v) for v in (zm, L, v_sd, ustar, blh))
    contours = np.atleast_1d(np.asarray(contours, dtype=float))
    #fitting parameters for crosswind-integrated footprint, see (Kljun et al., 2015) eq. 17
    a = 1.452
    b = -1.991
    c = 1.462
    d = 0.136
    xstarmax = -c / b + d #eq. 20
    #fitting parameters for crosswind footprint, see (Kljun et al., 2015) eq. 19
    ac = 2.17
    bc = 1.66
    cc = 20
    #prepare non-dimensional upwind distance
    xstar = np.linspace(d, 30, nres + 1)[1:]
    #calculate crosswind-integrated footprint
    fstar = a * (xstar - d)**b * np.exp(-c / (xstar - d)) #eq. 14
    #calculate standard deviation of crosswind distance
    sigmay_star = ac * np.sqrt(bc * xstar**2 / (1 + cc * xstar)) #eq. 18
    #calculate real scale footprint and maximum location
    with np.errstate(divide="ignore", invalid="ignore"):
        if not _isna(ws_mean): #use ws_mean if given
            aux1 = zm / (1 - zm / blh) * ws_mean / ustar * karman()
            x = xstar * aux1 #eq. 21 for all xstar
            fy_mean = fstar / aux1 #eq. 8 inverted
            xmax = xstarmax * aux1
        elif not _isna(z0):
            #uses eq. 5, stability correction function for diabatic wind profiles following Hogstroem, 1996
            if L <= 0: #unstable or neutral conditions
                xi = (1 - 19 * zm / L)**0.25
                psim = np.log((1 + xi**2) / 2) + 2 * np.log((1 + xi) / 2) - 2 * np.arctan(xi) + np.pi / 2
            else: #stable conditions
                psim = -5.3 * zm / L
            aux2 = zm / (1 - zm / blh) * (np.log(zm / z0) - psim)
            x = xstar * aux2 #eq. 22
            xmax = xstarmax * aux2
            if (np.log(zm / z0) - psim) > 0:
                fy_mean = fstar / aux2 #eq. 9
            else:
                raise ValueError("log(zm/z0)-psi has to be positive (check zm, z0, L).")
        else:
            raise ValueError("You have to know either ws_mean or z0.")
        #real-scale, coordinates, 2d footprint
        ps1 = min(1, abs(1 / (zm / L)) * 1E-5 + (0.8 if L <= 0 else 0.55))
    sigmay = sigmay_star / ps1 * zm * v_sd / ustar #eq. 13 inverted
    npos = nres // 2
    x_pos = x[:npos]
    fy_pos = fy_mean[:npos]
    sigmay_pos = sigmay[:npos]
    dx = np.nanmedian(np.diff(x_pos))
    y = -(nres / 2) * dx + np.arange(nres) * dx
    dy = np.nanmedian(np.diff(y))
    fmat_pos = (fy_pos / (np.sqrt(2 * np.pi) * sigmay_pos))[:, None] * np.exp(-y[None, :]**2 / (2 * sigmay_pos[:, None]**2)) #eq. 10
    fmat = np.vstack([np.zeros((npos, len(y))), fmat_pos])
    x = np.concatenate([-x_pos[::-1], x_pos])
    #normalize for calculating crosswind-integated flux footprint
    fmat = fmat / np.nansum(fmat * dx * dy)
    crosswind_integrated = np.nansum(fmat, axis=1) * dy
    #rotate flux footprint (rows=x, columns=y; footprint points to the wind direction)
    if not _isna(wd_mean):
        wd_mean = wd_mean + 180 if wd_mean < 180 else wd_mean - 180
        fmat = rotate_matrix(fmat, wd_mean + 90)
        fmat[np.isnan(fmat)] = 0
        fmat = fmat / np.nansum(fmat * dx * dy) #renormalize after rotation
    #footprint contours
    xcont, ycont = get_contours_from_f2d(x, y, fmat, contours=contours)
    #output
    ffp = {}
    ffp["x"] = x
    ffp["y"] = y
    ffp["f2d"] = fmat
    ffp["xcontour"] = xcont
    ffp["ycontour"] = ycont
    ffp["contour_levels"] = contours
    ffp["crosswind_integrated"] = crosswind_integrated
    ffp["xmax"] = xmax #analytical xmax
    if plot:
        try:
            plot_flux_footprint(ffp)
        except Exception as e:
            warnings.warn("An error occurred when plotting the flux footprint: %s" % e)
    return ffp


#' Flux-Footprint Calculation according to Kormann and Meixner, 2001
#'
#'@description Calculates the Flux-Footprint Parametrization (FFP) according to Kormann and Meixner, 2001
#'@param zm measurement height [m]
#'@param ws_mean mean horizontal wind speed [m/s] (alternatively you can also use \code{z0})
#'@param wd_mean mean wind direction [deg] (meteorological convention: direction the wind comes from, clockwise from north; x=east, y=north; used to rotate flux footprint, optional). The footprint then extends from the station towards the bearing \code{wd_mean} (default: along +x, i.e. like \code{wd_mean=90})
#'@param L Obukhov length [m]
#'@param v_sd standard deviation of crosswind [m/s]
#'@param ustar friction velocity [m/s]
#'@param z0 roughness length [m] (either \code{ws_mean} or \code{z0} have to be given; if both are given \code{ws_mean} is used)
#'@param contours which contour lines should be calculated? default: \code{contours=seq(0.9,0.1,-0.1)}
#'@param nres number of grid cells used to discretize the flux footprint (integer, default: \code{nres=1000} to get a domain ranging from -500 to 500)
#'@param dx resolution [m] (default: \code{dx=1})
#'@param plot logical, should the flux footprint be plotted? default \code{plot=True}
#'
#'@return dict containing all relevant flux footprint information (x, y [m], f2d [1/m^2], xcontour, ycontour [m],
#' contour_levels, crosswind_integrated [1/m], xmax [m])
#'
#'@examples
#'#unrotated (i.e. if wind direction not given):
#'#ffp=calc_flux_footprint_KM2001(zm=20,ws_mean=2,L=-1.5,v_sd=0.6,ustar=0.4,z0=0.1,contours=0.8)
#'#rotated (i.e. given wind direction):
#'#ffp=calc_flux_footprint_KM2001(zm=20,ws_mean=2,wd_mean=80,L=-1.5,v_sd=0.6,ustar=0.4,z0=0.1,contours=0.8)
def calc_flux_footprint_KM2001(zm, L, v_sd, ustar, z0=np.nan, ws_mean=np.nan, wd_mean=np.nan,
                               contours=np.arange(0.9, 0.05, -0.1), nres=1000, dx=1, plot=True):
    nres = int(nres)
    if nres % 2 != 0:
        nres = nres + 1
        warnings.warn("`nres` has been changed to `nres + 1` as an even grid cell number is required. FFP calculations continues.")
    zm, L, v_sd, ustar = (np.float64(v) for v in (zm, L, v_sd, ustar))
    if _isna(ws_mean) and _isna(z0):
        raise ValueError("You have to know either ws_mean or z0.")
    contours = np.atleast_1d(np.asarray(contours, dtype=float))
    #init + create domain
    x = -nres / 2 * dx + np.arange(nres + 1) * dx
    y = x.copy()
    nx = len(x)
    #as in R (expand.grid): x2d varies along the columns, y2d along the rows; with the rotation below f2d[i,j] belongs to (x[i],y[j])
    x2d, y2d = np.meshgrid(x, y)
    zeta = zm / L
    have_ws = not _isna(ws_mean)
    if zeta > 0: #stable
        phi = 1 + 5 * zeta #eq 33
        u = ws_mean if have_ws else ustar / karman() * (np.log(zm / z0) + 5 * zeta) #eq 31 with 35 for psi
        m = ustar / karman() * phi / u #eq 36
        n = 1 / phi #eq 36
    elif zeta == 0: #neutral
        phi = 1
        u = ws_mean if have_ws else ustar / karman() * np.log(zm / z0)
        m = ustar / karman() / u
        n = 1
    else: #unstable
        zeta2 = (1 - 16 * zeta)**0.25 #eq 35 below
        psi = -2 * np.log((1 + zeta2) / 2) - np.log((1 + zeta2**2) / 2) + 2 * np.arctan(zeta2) - np.pi / 2 #eq 35
        phi = (1 - 16 * zeta)**(-0.25) #eq 33
        u = ws_mean if have_ws else ustar / karman() * (np.log(zm / z0) + psi) #eq 31
        m = ustar / karman() * phi / u
        n = (1 - 24 * zeta) / (1 - 16 * zeta) #eq 36
    r = 2 + m - n #table 1 / shape factor
    mu = (1 + m) / r #table 1 continued
    U = u / (zm**m) #eq 11 / A1
    K = karman() * ustar * zm / phi / zm**n #A2
    xi = U * zm**r / (r**2 * K) #eq 19 / flux length scale
    gamma_mu = 0 if mu == 0 else _gamma(mu)
    gamma_1r = 0 if 1 / r == 0 else _gamma(1 / r)
    #parameters from ART footprint tool from Neftel et al, 2007
    A = 1 + mu #A9
    B = U * (zm**r) / (r**2 * K) #A10
    C = (B**mu) / gamma_mu #A11
    D = v_sd * gamma_1r * (r**2 * K / U)**(m / r) / (gamma_mu * U) #A12
    E = (r - m) / r #A13
    with np.errstate(all="ignore"):
        #crosswind-integrated flux footprint (unrotated): integral over y
        h0 = D * x2d**E
        tmp = 1 / (np.sqrt(2 * np.pi) * h0) * np.exp(-y2d**2 / (2 * h0**2)) * C * x2d**(-A) * np.exp(-B / x2d)
        crosswind_integrated = np.nansum(tmp, axis=0) * dx
        #wind direction
        wd = 90 if _isna(wd_mean) else wd_mean #default 90: footprint along +x as in Kljun2015
        x_tmp = x2d * np.cos(wd * np.pi / 180) + y2d * np.sin(wd * np.pi / 180)
        y_tmp = -x2d * np.sin(wd * np.pi / 180) + y2d * np.cos(wd * np.pi / 180)
        x_masked = (x_tmp > 0) * x_tmp
        #calculation
        h0 = D * x_masked**E
        f2d = 1 / (np.sqrt(2 * np.pi) * h0) * np.exp(-y_tmp**2 / (2 * h0**2)) * C * x_masked**(-A) * np.exp(-B / x_masked) #eq 2 in Neftel et al, 2007
    f2d[np.isnan(f2d)] = 0
    #normalize
    f2d = f2d / np.nansum(f2d * dx**2)
    #output
    ffp = {}
    ffp["x"] = x
    ffp["y"] = y
    ffp["f2d"] = f2d
    try:
        xcont, ycont = get_contours_from_f2d(x, y, f2d, contours=contours)
        ffp["xcontour"] = xcont
        ffp["ycontour"] = ycont
        ffp["contour_levels"] = contours
    except Exception as e:
        warnings.warn("An error occurred when calculating the contours: %s" % e)
    ffp["crosswind_integrated"] = crosswind_integrated
    ffp["xmax"] = x[np.argmax(crosswind_integrated)]
    if plot:
        try:
            plot_flux_footprint(ffp)
        except Exception as e:
            warnings.warn("An error occurred when plotting the flux footprint: %s" % e)
    return ffp


#' Get contours from 2D flux footprint matrix
#'
#'@description Calculates contours for given flux footprint. The contour level of fraction p is the footprint value
#' for which the cumulative sum of the sorted footprint (times cell area) is closest to p.
#'@param x x-coordinate (vector) [m]
#'@param y y-coordinate (vector) [m]
#'@param fmat 2D flux footprint (array with the dimensions matching len(x) x len(y)) [1/m^2]
#'@param contours which contours (fractions of the total footprint)? default \code{contours=seq(0.9,0.1,-0.1)}
#'
#'@return tuple (xcont, ycont) of lists with the x- and y-coordinates [m] of the contours (one array per contour level;
#' if a level consists of several pieces they are separated by NaN; empty array if no contour line exists)
def get_contours_from_f2d(x, y, fmat, contours=np.arange(0.9, 0.05, -0.1)):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    fmat = np.asarray(fmat, dtype=float)
    contours = np.atleast_1d(np.asarray(contours, dtype=float))
    fsort = np.sort(fmat.ravel())[::-1]
    fsort = fsort[~np.isnan(fsort)]
    dx = np.nanmedian(np.diff(x))
    dy = np.nanmedian(np.diff(y))
    fint = np.cumsum(fsort) * dx * dy
    gen = contour_generator(x, y, fmat.T) #contourpy expects z[iy,ix]
    xcont = []
    ycont = []
    for ci in contours:
        ind = np.argmin(np.abs(fint - ci))
        fr = fsort[ind]
        lines = gen.lines(fr)
        if len(lines) == 0:
            warnings.warn("No contour line found for level %s." % ci)
            xcont.append(np.array([]))
            ycont.append(np.array([]))
            continue
        xcont.append(np.concatenate([np.append(l[:, 0], np.nan) for l in lines])[:-1])
        ycont.append(np.concatenate([np.append(l[:, 1], np.nan) for l in lines])[:-1])
    return xcont, ycont


#' Get flux footprint area from f2d
#'
#'@description Calculates flux footprint area
#'@param fmat 2D flux footprint (array from one of the \code{calc_flux_footprint()} functions) [1/m^2]
#'@param alpha threshold for area calculation, default \code{alpha=0.8} for taking the 80 percent contour line as boundary for flux footprint area
#'@param dx x-resolution [m] (grid spacing of \code{fmat}; the Kljun2015 grid is not 1 m, use e.g. \code{np.median(np.diff(ffp["x"]))})
#'@param dy y-resolution [m]
#'
#'@return flux footprint area [m^2] (NaN if alpha is not reached)
def get_ffp_area(fmat, alpha=0.8, dx=1, dy=1):
    gridcell_area = dx * dy
    vals = np.asarray(fmat, dtype=float).ravel()
    vals = np.where(np.isnan(vals), 0, vals) #NaN carries no flux
    vals_sorted = np.sort(vals)[::-1]
    f_norm = vals_sorted / np.sum(vals_sorted * gridcell_area)
    cum_contrib = np.cumsum(f_norm * gridcell_area)
    idx = np.nonzero(cum_contrib >= alpha)[0]
    if len(idx) == 0:
        return np.nan
    return (idx[0] + 1) * gridcell_area


#' Plot flux footprint
#'
#'@description Plots Flux-Footprint Parametrization (FFP)
#'@param ffp an object returned from \code{calc_flux_footprint_[method]}
#'@param levels not used (kept for compatibility with the R version)
#'@param mode can be either \code{mode="distance"} for plotting footprint relative to station location in cartesian coordinates or \code{mode="lonlat"} for plotting in (lon,lat)-coordinates
#'@param version plot 2d or 1d flux footprint? default \code{version="2d"}
#'@param xlim range of x-axis in plot
#'@param ylim range of y-axis in plot
#'@param ax matplotlib axes to draw on (default: new figure)
#'@param ... parameters passed to the matplotlib plot function (1d version)
#'
#'@return matplotlib figure (None if nothing was plotted)
#'
#'@examples
#'#ffp=calc_flux_footprint_Kljun2015(zm=5,ws_mean=5,blh=700,L=-1.3,v_sd=1.2,ustar=0.35)
#'#plot_flux_footprint(ffp)
def plot_flux_footprint(ffp, levels=None, mode="distance", version="2d", xlim=None, ylim=None, ax=None, **kwargs):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    if ax is None:
        fig, ax = plt.subplots()
    else:
        fig = ax.figure
    if str(version) in ("2d", "2D", "2"): #2d flux footprint
        cmap = LinearSegmentedColormap.from_list("ffp", ["white", "cornflowerblue", "#0000CD", "#CD0000"], N=64)
        if mode == "distance":
            if xlim is None:
                xlim = (-200, 200)
            if ylim is None:
                ylim = (-200, 200)
            pm = ax.pcolormesh(ffp["x"], ffp["y"], np.asarray(ffp["f2d"]).T * 100, cmap=cmap, shading="auto")
            fig.colorbar(pm, ax=ax)
            ax.set_xlim(xlim)
            ax.set_ylim(ylim)
            ax.set_xlabel("x [m]")
            ax.set_ylabel("y [m]")
            ax.set_title("Flux Footprint")
            ax.plot(0, 0, "k.", markersize=8)
            for xc, yc in zip(ffp.get("xcontour", []), ffp.get("ycontour", [])):
                ax.plot(xc, yc, "k-", linewidth=1)
        elif mode == "lonlat":
            if ffp.get("x_earth") is None:
                print("The flux footprint has so far been calculated only in cartesian coordinates --\n"
                      "you need to use locate_flux_footprint to transform it to (lon,lat)-coordinates")
                plt.close(fig)
                return None
            if xlim is None:
                xlim = (np.min(ffp["x_earth"]), np.max(ffp["x_earth"]))
            if ylim is None:
                ylim = (np.min(ffp["y_earth"]), np.max(ffp["y_earth"]))
            pm = ax.pcolormesh(ffp["x_earth"], ffp["y_earth"], np.asarray(ffp["f2d"]).T * 100, cmap=cmap, shading="auto")
            fig.colorbar(pm, ax=ax)
            ax.set_xlim(xlim)
            ax.set_ylim(ylim)
            ax.set_xlabel("lon")
            ax.set_ylabel("lat")
            ax.set_title("Flux Footprint")
            for xc, yc in zip(ffp.get("xcontour_earth", []), ffp.get("ycontour_earth", [])):
                ax.plot(xc, yc, "k-", linewidth=1)
    elif str(version) in ("1d", "1D", "1"):
        kw = dict(linewidth=1.5)
        kw.update(kwargs)
        ax.plot(ffp["x"], ffp["crosswind_integrated"], **kw)
        if xlim is not None:
            ax.set_xlim(xlim)
        if ylim is not None:
            ax.set_ylim(ylim)
        ax.set_title("1d flux footprint (crosswind-integrated)")
        ax.set_xlabel("x [m]")
        ax.set_ylabel("crosswind-integrated flux footprint")
        ax.axvline(ffp["xmax"], color="#CD0000")
    else:
        warnings.warn("You have selected a plot version that is not available: It has to be either version='2d' or version='1d'.")
        plt.close(fig)
        return None
    return fig


#' Transform flux footprint from (x,y)-coordinates to (lon,lat)-coordinates through given station location
#'
#'@description Transform flux footprint from (x,y)-coordinates to (lon,lat)-coordinates through given station location (geo-reference)
#'@param ffp ffp object returned by \code{calc_flux_footprint_[method]}
#'@param lon_station lon of station location [deg]
#'@param lat_station lat of station location [deg]
#'
#'@return ffp object (dict) which contains ffp also in lon-lat coordinates [deg] (with extension _earth: x_earth, y_earth, xcontour_earth, ycontour_earth). The x-/y-distances [m] (x=east, y=north) are converted on a sphere with radius R_earth()
#'
#'@examples
#'#lon1=7.527061462
#'#lat1=60.59384155
#'#ffp=calc_flux_footprint_Kljun2015(zm=20,ws_mean=2,blh=200,L=-1.5,v_sd=0.6,ustar=0.4,contours=0.8)
#'#ffp=locate_flux_footprint(ffp,lon1,lat1)
def locate_flux_footprint(ffp, lon_station, lat_station):
    def x2lon(xmat, lon_s=lon_station, lat_s=lat_station):
        return lon_s + np.asarray(xmat) / (R_earth() * np.cos(lat_s * np.pi / 180)) * 180 / np.pi

    def y2lat(ymat, lat_s=lat_station):
        return lat_s + np.asarray(ymat) / R_earth() * 180 / np.pi
    ffp = dict(ffp)
    ffp["x_earth"] = x2lon(ffp["x"])
    ffp["y_earth"] = y2lat(ffp["y"])
    ffp["xcontour_earth"] = [x2lon(xc) for xc in ffp.get("xcontour", [])]
    ffp["ycontour_earth"] = [y2lat(yc) for yc in ffp.get("ycontour", [])]
    return ffp


#' Calculate Flux Footprint Climatology
#'
#'@description Calculates the climatology of the Flux-Footprint Parametrization (FFP), i.e. the average of the footprints of all records, according to Kljun et al., 2015 or Kormann and Meixner, 2001
#'@param zm measurement height [m]
#'@param ws_mean mean horizontal wind speed [m/s], timeseries (alternatively you can also use \code{z0}); scalars are recycled
#'@param wd_mean mean wind direction [deg] (meteorological convention, see calc_flux_footprint_Kljun2015), timeseries (used to rotate flux footprint, optional); scalars are recycled
#'@param blh boundary-layer height [m]
#'@param L Obukhov length [m]
#'@param v_sd standard deviation of crosswind [m/s]
#'@param ustar friction velocity [m/s]
#'@param z0 roughness length [m] (either \code{ws_mean} or \code{z0} have to be given; if both are given \code{ws_mean} is used)
#'@param contours which contour lines should be calculated? default: \code{contours=seq(0.9,0.1,-0.1)}
#'@param nres number of grid cells (scalar, even) of the common grid (default: \code{nres=1000}); the grid ranges from \code{-nres/2*dx} to \code{nres/2*dx}
#'@param dx horizontal resolution [m] (dx = dy) of the common grid (default: \code{dx=1})
#'@param method method used to calculate FFP: can be either \code{method="Kljun2015"} (default) or \code{method="KM2001"}
#'@param plot logical, should the flux footprint be plotted? default \code{plot=True}
#'@param ... parameters passed to plot_flux_footprint
#'
#'@return dict containing the flux footprint climatology (x, y [m], f2d [1/m^2] (mean of the normalized record footprints), xcontour, ycontour, contour_levels)
#'
#'@examples
#'#nit=2
#'#ffp=calc_flux_footprint_climatology(zm=20,ws_mean=[2]*nit,blh=[200]*nit,L=[-1.5]*nit,
#'#          v_sd=[0.6]*nit,ustar=[0.4]*nit,contours=0.8,wd_mean=[50,240],plot=False)
def calc_flux_footprint_climatology(zm, L, v_sd, ustar, ws_mean=np.nan, wd_mean=np.nan, z0=np.nan, blh=np.nan,
                                    contours=np.arange(0.9, 0.05, -0.1), nres=1000, method="Kljun2015", dx=1,
                                    plot=True, **kwargs):
    nres = int(nres)
    if nres % 2 != 0:
        nres = nres + 1
        warnings.warn("`nres` has been changed to `nres + 1` as an even grid cell number is required. FFP calculation continues.")
    n = len(np.atleast_1d(ustar)) #number of records (ws_mean may be NaN when z0 is used)
    ffp_clim = np.zeros((nres + 1, nres + 1))
    ncount = 0
    #for Kljun2015: define common grid first, as grid is adapted to wind speed, stability etc.
    xcommon = -nres / 2 * dx + np.arange(nres + 1) * dx #symmetric for x and y
    xx, yy = np.meshgrid(xcommon, xcommon, indexing="ij")
    pts = np.column_stack([xx.ravel(), yy.ravel()])
    for i in range(n):
        ws_tmp = _pick(ws_mean, i)
        wd_tmp = _pick(wd_mean, i)
        L_tmp = _pick(L, i)
        v_sd_tmp = _pick(v_sd, i)
        ustar_tmp = _pick(ustar, i)
        z0_tmp = _pick(z0, i)
        blh_tmp = _pick(blh, i)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                if method == "Kljun2015":
                    ffp_tmp = calc_flux_footprint_Kljun2015(zm=zm, ws_mean=ws_tmp, wd_mean=wd_tmp, blh=blh_tmp, L=L_tmp,
                                                            v_sd=v_sd_tmp, ustar=ustar_tmp, z0=z0_tmp, nres=nres, plot=False)
                    f2d_tmp = np.where(np.isnan(ffp_tmp["f2d"]), 0, ffp_tmp["f2d"])
                    #interpolate to common grid
                    interp = RegularGridInterpolator((ffp_tmp["x"], ffp_tmp["y"]), f2d_tmp, bounds_error=False, fill_value=np.nan)
                    f2d_tmp = interp(pts).reshape(xx.shape)
                    f2d_tmp[np.isnan(f2d_tmp)] = 0
                elif method == "KM2001":
                    ffp_tmp = calc_flux_footprint_KM2001(zm=zm, ws_mean=ws_tmp, wd_mean=wd_tmp, L=L_tmp, v_sd=v_sd_tmp,
                                                         ustar=ustar_tmp, z0=z0_tmp, nres=nres, dx=dx, plot=False)
                    f2d_tmp = ffp_tmp["f2d"]
                    f2d_tmp = np.where(np.isnan(f2d_tmp), 0, f2d_tmp)
                else:
                    raise ValueError("The requested flux footprint calculation method is not implemented: method has to be either Kljun2015 or KM2001.")
                f2d_tmp = f2d_tmp / (np.nansum(f2d_tmp) * dx**2)
            if not np.all(np.isfinite(f2d_tmp)):
                raise ValueError("footprint of the record is not finite")
            ffp_clim = ffp_clim + f2d_tmp
            ncount += 1
        except Exception as e:
            warnings.warn("An error occurred in the flux footprint climatology calculation for record %d: %s" % (i + 1, e))
    if ncount == 0:
        warnings.warn("The flux footprint could not be calculated for any record.")
    x = xcommon
    y = x.copy()
    with np.errstate(divide="ignore", invalid="ignore"):
        fmat = ffp_clim / ncount
    #output
    ffp = {}
    ffp["x"] = x
    ffp["y"] = y
    ffp["f2d"] = fmat
    try:
        xcont, ycont = get_contours_from_f2d(x, y, fmat, contours=contours)
        ffp["xcontour"] = xcont
        ffp["ycontour"] = ycont
        ffp["contour_levels"] = np.atleast_1d(np.asarray(contours, dtype=float))
    except Exception as e:
        warnings.warn("An error occurred when calculating the contours: %s" % e)
    if plot:
        try:
            plot_flux_footprint(ffp, **kwargs)
        except Exception as e:
            warnings.warn("An error occurred when plotting the flux footprint: %s" % e)
    return ffp
