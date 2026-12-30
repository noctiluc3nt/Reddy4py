import numpy as np
import warnings

#' Invariant analysis of Reynolds stress tensor
#'
#'@description Invariant analysis of Reynolds stress tensor, calculation of Lumley and barycentric map coordinates and anisotropy
#'@param a11 R11 element of Reynolds stress tensor: \code{u_sd^2}   (scalar or vector)
#'@param a12 R12 element of Reynolds stress tensor: \code{cov(u,v)} (scalar or vector)
#'@param a13 R13 element of Reynolds stress tensor: \code{cov(u,w)} (scalar or vector)
#'@param a22 R22 element of Reynolds stress tensor: \code{v_sd^2}   (scalar or vector)
#'@param a23 R23 element of Reynolds stress tensor: \code{cov(v,w)} (scalar or vector)
#'@param a33 R33 element of Reynolds stress tensor: \code{w_sd^2}   (scalar or vector)
#'
#'@param plot should the barycentric map be plotted? default \code{plot=False}
#'
#'@return dict containing \code{xb}, \code{yb}, \code{eta}, \code{xi}, all eigenvalues and eigenvectors (\code{eta}, \code{xi} are the coordinates of the Lumley triangle and \code{xb}, \code{yb} the coordinates of the barycentric map)
#'@export
#'
#'@examples
#'calc_anisotropy(1,0,0,1,0,1) #isotropic
#'calc_anisotropy(1,0,1,1,0,1) #anisotropic
#'
def calc_anisotropy(a11, a12, a13, a22, a23, a33, plot=False):
    #scalar inputs give scalar xb, yb, eta, xi, eigenvalues of shape (3,) and eigenvectors of shape (3,3),
    #vector inputs give arrays of shape (n,), (n,3) and (n,3,3). Eigenvalues are sorted in decreasing order (as in R).
    elems = [np.asarray(a, dtype=float) for a in (a11, a12, a13, a22, a23, a33)]
    scalar = all(e.ndim == 0 for e in elems)
    elems = [np.atleast_1d(e) for e in elems]
    if len(set(len(e) for e in elems)) > 1:
        warnings.warn("The given elements of the Reynolds stress tensor are not of equal length.")
        n = min(len(e) for e in elems)
        elems = [e[:n] for e in elems]
    n = len(elems[0])
    a11, a12, a13, a22, a23, a33 = elems
    #unit matrix / Kronecker delta
    delta = np.eye(3)
    #initialize (NaN for records where the invariant analysis is not possible)
    eta = np.full(n, np.nan)
    xi = np.full(n, np.nan)
    xb = np.full(n, np.nan)
    yb = np.full(n, np.nan)
    evals = np.full((n, 3), np.nan)
    evecs = np.full((n, 3, 3), np.nan)
    for i in range(n):
        #symmetry: a21=a12, a31=a13, a32=a23
        rey = np.array([[a11[i], a12[i], a13[i]],
                        [a12[i], a22[i], a23[i]],
                        [a13[i], a23[i], a33[i]]])
        if np.any(np.isnan(rey)):
            continue
        tr = np.sum(np.diag(rey))
        if tr != 0:
            B = rey/tr - 1/3*delta
            #diagonalize the anisotropy matrix (calculate the eigenvalues); B is real symmetric -> real eigenvalues
            ev, vec = np.linalg.eigh(B)
            ev = ev[::-1]
            vec = vec[:, ::-1]
            e = ev #sorted in decreasing order
            eta[i] = (1/3*(e[0]**2 + e[0]*e[1] + e[1]**2))**(1/2)
            dummyX = e[0]*e[1]*(e[0] + e[1])
            xi[i] = -np.sign(dummyX)*(0.5*abs(dummyX))**(1/3)
            #barycentric map
            C1c = e[0] - e[1]
            C3c = 3*e[2] + 1
            #coordinates
            xb[i] = C1c + 0.5*C3c
            yb[i] = C3c*np.sqrt(3)/2
            evals[i, :] = ev
            evecs[i, :, :] = vec
    if scalar:
        out = {"xb": xb[0], "yb": yb[0], "eta": eta[0], "xi": xi[0],
               "eigenvalues": evals[0], "eigenvectors": evecs[0]}
    else:
        out = {"xb": xb, "yb": yb, "eta": eta, "xi": xi, "eigenvalues": evals, "eigenvectors": evecs}
    if plot:
        plot_barycentric_map(out['xb'], out['yb'])
    return out


#' Plot in barycentric map
#'
#'@description Plots \code{(xb, yb)} from invariant analysis of Reynolds stress tensor (\code{calc_anisotropy}) in barycentric map
#'@param xb xb coordinate (e.g., from \code{calc_anisotropy})
#'@param yb yb coordinate (e.g., from \code{calc_anisotropy})
#'@param contours list containing levels of contour lines for 2d kernel density estimation, default: \code{contours=(5,10,20)}
#'@param ax matplotlib axes, default: current axes
#'@param ... arguments passed to the scatter plot
#'
#'@return axes; plots (xb, yb) in barycentric map with 2d kernel density estimation (as MASS::kde2d, 25x25 grid)
#'@export
#'
#'@examples
#'nm=100
#'example1=calc_anisotropy(np.ones(nm),np.zeros(nm),np.random.uniform(0,1,nm),
#'		np.ones(nm),np.zeros(nm),np.random.uniform(1,1.5,nm))
#'plot_barycentric_map(example1["xb"],example1["yb"])
#'
def plot_barycentric_map(xb, yb, contours=(5, 10, 20), ax=None, **kwargs):
    import matplotlib.pyplot as plt
    if ax is None:
        ax = plt.gca()
    xb = np.atleast_1d(np.asarray(xb, dtype=float))
    yb = np.atleast_1d(np.asarray(yb, dtype=float))
    ax.scatter(xb, yb, s=15, color=(0, 0, 0, 0.1), **kwargs)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, np.sqrt(3)/2)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.plot([0, 1], [0, 0], color="k", lw=2)
    ax.plot([0, 0.5], [0, np.sqrt(3)/2], color="k", lw=2)
    ax.plot([1, 0.5], [0, np.sqrt(3)/2], color="k", lw=2)
    ax.plot(0.5, np.sqrt(3)/6, marker="+", color="k", mew=2)
    ax.plot([0, 1, 0.5], [0, 0, np.sqrt(3)/2], "o", color="k", ms=10)
    #2d kde (as MASS::kde2d with bandwidth.nrd)
    notna = ~np.isnan(xb) & ~np.isnan(yb)
    x = xb[notna]
    y = yb[notna]
    if len(x) > 2 and np.std(x) > 0 and np.std(y) > 0:
        def bw_nrd(v):
            r = np.quantile(v, [0.25, 0.75])
            h = (r[1] - r[0])/1.34
            return 4*1.06*min(np.sqrt(np.var(v, ddof=1)), h)*len(v)**(-1/5)
        h = np.array([bw_nrd(x), bw_nrd(y)])/4
        if np.all(h > 0):
            gx = np.linspace(x.min(), x.max(), 25)
            gy = np.linspace(y.min(), y.max(), 25)
            ax_ = np.exp(-0.5*((gx[:, None] - x[None, :])/h[0])**2)/np.sqrt(2*np.pi)
            ay_ = np.exp(-0.5*((gy[:, None] - y[None, :])/h[1])**2)/np.sqrt(2*np.pi)
            z = ax_ @ ay_.T/(len(x)*h[0]*h[1])
            nc = len(contours)
            cols = [(0.0 + (0.804 - 0.0)*k/max(nc - 1, 1), 0.0, 0.804*(1 - k/max(nc - 1, 1))) for k in range(nc)]
            ax.contour(gx, gy, z.T, levels=list(contours), colors=cols, linewidths=2)
    return ax
