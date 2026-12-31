import numpy as np
from scipy import stats

#' Plotting of surface energy balance and calculation of surface energy balance unclosure
#'
#'@description Plotting of surface energy balance and calculation of surface energy balance unclosure as residual flux and closure ratio
#'@param sw_in incoming shortwave radiation [W/m^2] (as vector of time)
#'@param sw_out outgoing shortwave radiation [W/m^2] (as vector of time)
#'@param lw_in incoming longwave radiation [W/m^2] (as vector of time)
#'@param lw_out outgoing longwave radiation [W/m^2] (as vector of time)
#'@param sh sensible heat flux [W/m^2] (as vector of time, positive upward) -- if measured, otherwise assumed to be 0
#'@param lh latent heat flux [W/m^2] (as vector of time, positive upward) -- if measured, otherwise assumed to be 0
#'@param gh ground heat flux [W/m^2] (as vector of time, positive into the ground) -- if measured, otherwise assumed to be 0
#'@param time_vector times used as x-axis (optional)
#'@param print_fit should the fit summary be printed? default: \code{print_fit=True}
#'@param ... optional keyword arguments passed to both plot calls
#'
#'@return dict with the figure (\code{fig}), the regression (\code{slope}, \code{intercept}, \code{r2}, \code{p_value}, \code{stderr}), the mean closure ratio \code{cr_mean} and the mean residual flux \code{residual_mean} [W/m^2]
#'@export
#'
def plot_seb(sw_in,sw_out,lw_in,lw_out,sh=None,lh=None,gh=None,time_vector=None,print_fit=True,**kwargs):
    import matplotlib.pyplot as plt
    sw_in=np.asarray(sw_in,dtype=float)
    sw_out=np.asarray(sw_out,dtype=float)
    lw_in=np.asarray(lw_in,dtype=float)
    lw_out=np.asarray(lw_out,dtype=float)
    #check which fluxes are given
    n=len(sw_in)
    sh=np.zeros(n) if sh is None else np.asarray(sh,dtype=float)
    lh=np.zeros(n) if lh is None else np.asarray(lh,dtype=float)
    gh=np.zeros(n) if gh is None else np.asarray(gh,dtype=float)
    #balances
    rad_balance=sw_in-sw_out+lw_in-lw_out #radiation balance
    seb_balance=rad_balance-gh-sh-lh #surface energy balance (residual flux)
    with np.errstate(divide="ignore",invalid="ignore"):
        cr=(sh+lh)/(rad_balance-gh) #closure ratio
    cr=np.where(np.isfinite(cr),cr,np.nan)
    if time_vector is None:
        time_vector=np.arange(1,n+1)
    fig,(ax1,ax2)=plt.subplots(1,2,figsize=(12,5))
    ax1.plot(time_vector,rad_balance,lw=2,color="gray",label="R",**kwargs)
    ax1.plot(time_vector,gh,lw=2,color="peru",label="GH")
    ax1.plot(time_vector,sh,ls="",marker="+",mew=2,color=(0.4,0,0.5,0.5),label="SH")
    ax1.plot(time_vector,lh,ls="",marker="x",mew=2,color=(0,0.7,0,0.5),label="LH")
    ax1.plot(time_vector,seb_balance,ls="",marker="o",ms=4,color="k",label="Res")
    ax1.axhline(0,ls="--",color="k")
    ax1.set_title("Surface Energy Balance")
    ax1.set_xlabel("index")
    ax1.set_ylabel("surface energy balance fluxes")
    ax1.legend(loc="upper right",facecolor="white")
    y=sh+lh
    x=rad_balance-gh
    ax2.scatter(x,y,s=30,color=(0,0,0,0.4),**kwargs)
    ax2.set_title("Surface Energy Balance Closure")
    ax2.set_xlabel("R-G")
    ax2.set_ylabel("SH+LH")
    ok=~np.isnan(x)&~np.isnan(y)
    fit=stats.linregress(x[ok],y[ok])
    xx=np.array([np.nanmin(x),np.nanmax(x)])
    ax2.plot(xx,fit.intercept+fit.slope*xx,lw=2,color="r",ls="--",label="linear regression")
    ax2.plot(xx,xx,lw=2,color="k",label="1:1")
    ax2.grid(True)
    h,l=ax2.get_legend_handles_labels()
    ax2.legend([h[1],h[0]],[l[1],l[0]],loc="upper left")
    cr_mean=np.nanmean(cr)
    res_mean=np.nanmean(seb_balance)
    if print_fit:
        print("Linear regression (SH+LH ~ R-G): intercept = %.4g (se %.3g), slope = %.4g (se %.3g), R^2 = %.4f, p = %.3g, n = %d"
              %(fit.intercept,fit.intercept_stderr,fit.slope,fit.stderr,fit.rvalue**2,fit.pvalue,np.sum(ok)))
        print("mean closure ratio: ",round(cr_mean,2))
        print("mean residual flux: ",round(res_mean),"W/m^2")
    return({"fig":fig,"slope":fit.slope,"intercept":fit.intercept,"r2":fit.rvalue**2,"p_value":fit.pvalue,
            "stderr":fit.stderr,"cr_mean":cr_mean,"residual_mean":res_mean})
