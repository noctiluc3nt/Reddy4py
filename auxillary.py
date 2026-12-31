import warnings
import numpy as np

#' Calculates circular mean
#'
#'@description calculates circular mean
#'@param x input vector, e.g. wind directions [degree]
#'@param nan_rm should NaN values be removed? default \code{nan_rm=True}
#'@return circular mean of x values
#'@export
#'
#'@examples
#'wd=[280,90]
#'calc_circular_mean(wd)
#'
def calc_circular_mean(x,nan_rm=True):
    x=np.asarray(x,dtype=float)
    x=x*np.pi/180
    if nan_rm==True:
        return((np.arctan2(np.nansum(np.sin(x)),np.nansum(np.cos(x)))*180/np.pi)%360)
    else:
        return((np.arctan2(np.sum(np.sin(x)),np.sum(np.cos(x)))*180/np.pi)%360)



#' Discrete binning
#'
#'@description discrete binning of a variable \code{var1} based on another variable \code{var2} (e.g., the stability parameter \code{zeta})
#'@param var1 vector, variable that should be binned
#'@param var2 vector, variable used for the binning
#'@param bins vector, providing the intervals of the bins of \code{var2} (a bin includes its lower and excludes its upper edge)
#'@return array of shape (\code{len(bins)-1,4}) with columns representing mean, median, q25, q75 (NaN for empty bins)
#'@export
#'
#'@examples
#'zeta_bins=np.concatenate((-10.0**np.arange(3,-4,-1),10.0**np.arange(-3,4)))
#'zeta_vals=np.random.randn(1000)
#'vals=np.random.rand(1000)
#'binned=binning(vals,zeta_vals,zeta_bins)
#'
def binning(var1,var2,bins):
    var1=np.asarray(var1,dtype=float)
    var2=np.asarray(var2,dtype=float)
    if len(var1)!=len(var2):
        raise ValueError("var1 and var2 have to have the same length.")
    bins=np.asarray(bins,dtype=float)
    nbins=len(bins)
    out=np.full((nbins-1,4),np.nan)
    for i in range(1,nbins):
        #lower bin edge is included, upper bin edge is excluded
        sub=var1[(var2>=bins[i-1])&(var2<bins[i])]
        sub=sub[~np.isnan(sub)]
        if len(sub)>0:
            out[i-1,0]=np.mean(sub)
            out[i-1,1]=np.median(sub)
            out[i-1,2]=np.quantile(sub,0.25)
            out[i-1,3]=np.quantile(sub,0.75)
    return(out)


#' Very basic constant/linear gap-filling
#'
#'@description gap-filling of a timeseries based on linear or constant interpolation (missing values before the first / after the last valid value are not filled)
#'@param var timeseries, where NaN indicates missing values that should be filled
#'@param nmissing number of allowed missing values, default \code{nmissing = 4}
#'@param method interpolation method, can be either \code{method = "linear"} for linear interpolation (default) or \code{method = "constant"} for constant interpolation (last valid value is carried forward)
#'@return gap-filled timeseries (None with a warning if there are more than \code{nmissing} missing values)
#'@export
#'
#'@examples
#'ts1=[1,2,np.nan,0]
#'gapfilling(ts1) #1,2,1,0
#'gapfilling(ts1,method="constant") #1,2,2,0
#'gapfilling(ts1,nmissing=0) #too many missing values
#'
def gapfilling(var,nmissing=4,method="linear"):
    var=np.asarray(var,dtype=float)
    if method not in ("linear","constant"):
        raise ValueError("method has to be 'linear' or 'constant'.")
    n=len(var)
    ok=~np.isnan(var)
    if n-np.sum(ok)<=nmissing:
        if not np.any(ok):
            return(var.copy())
        idx=np.arange(n)
        if method=="linear":
            out=np.interp(idx,idx[ok],var[ok],left=np.nan,right=np.nan)
        else:
            pos=np.searchsorted(idx[ok],idx,side="right")-1
            out=np.where(pos>=0,var[ok][np.clip(pos,0,None)],np.nan)
            out[idx>idx[ok][-1]]=np.nan
            out[ok]=var[ok]
        return(out)
    else:
        warnings.warn("The timeseries contains more missing values than desired (specified in nmissing).")
        return(None)


#' Accumulating / Averaging
#'
#'@description accumulating/averaging of a timeseries (non-overlapping windows starting at the first value; an incomplete trailing window gives NaN; NaN values within a window are ignored)
#'@param var timeseries
#'@param tres1 time resolution [s] of the given timeseries \code{var}, default \code{tres1 = 0.05} (for 20 Hz)
#'@param tres2 desired time resolution(s) [s] of the averaged timeseries (scalar or vector), default \code{tres2 = (60,600,1800)} (for 1, 10 and 30 minutes)
#'@return dict containing lists (one array per desired time interval) of mean, sd (n-1), max, min, median and sum of the timeseries, the averaging time in minutes and the number of averaged values
#'@export
#'
#'@examples
#'ts=np.random.randn(10*60*20) #10 minutes of 20 Hz measurements
#'accumulate_timeseries(ts,0.05,10*60)
#'
def accumulate_timeseries(var,tres1=0.05,tres2=(60,600,1800)):
    var=np.asarray(var,dtype=float)
    tres2=np.atleast_1d(np.asarray(tres2,dtype=float))
    n=len(var)
    if n<(np.max(tres2)/tres1):
        warnings.warn("The timeseries is not long enough for the desired (maximum) averaging time.")
    nav=np.round(tres2/tres1).astype(int) #number of values to be averaged
    keys=["mean","sd","max","min","median","sum"]
    averaged={k:[] for k in keys}
    for nv in nav:
        starts=np.arange(0,n,nv)
        res={k:np.full(len(starts),np.nan) for k in keys}
        for j,s in enumerate(starts):
            if s+nv>n: #incomplete window
                continue
            w=var[s:s+nv]
            w=w[~np.isnan(w)]
            res["sum"][j]=np.sum(w)
            if len(w)>0:
                res["mean"][j]=np.mean(w)
                res["max"][j]=np.max(w)
                res["min"][j]=np.min(w)
                res["median"][j]=np.median(w)
            if len(w)>1:
                res["sd"][j]=np.std(w,ddof=1)
        for k in keys:
            averaged[k].append(res[k])
    averaged["averaging_time_min"]=tres2/60
    averaged["number_of_averaged_values"]=nav
    return(averaged)


#' Shades area between two functions
#'
#'@description Shades area between two functions given in form of x1, x2, f1, f2
#'@param x1 x-coordinates of f1
#'@param x2 x-coordinates of f2
#'@param f1 y-coordinates of f1
#'@param f2 y-coordinates of f2
#'@param ax matplotlib axes, default: current axes
#'@param ... arguments passed to matplotlib's \code{Axes.fill} (e.g. \code{color}, \code{alpha})
#'@return the created polygon(s)
#'@export
#'
def shade_between(x1,x2,f1,f2,ax=None,**kwargs):
    import matplotlib.pyplot as plt
    if ax is None:
        ax=plt.gca()
    x=np.concatenate((np.asarray(x1,dtype=float),np.asarray(x2,dtype=float)[::-1]))
    y=np.concatenate((np.asarray(f1,dtype=float),np.asarray(f2,dtype=float)[::-1]))
    return(ax.fill(x,y,**kwargs))
