import numpy as np
import pandas as pd
import warnings

from .anisotropy import *
from .auxillary import *
from .diagnostics_meteorology import *
from .diagnostics_turbulence import *
from .ec_processing import *
from .ec_processing_routine import _nan_stat


#' Eddy-covariance post-processing of virtual measurements from high-frequency model output
#'
#'@description Straightforward eddy-covariance post-processing routine for virtual measurements, assuming a given timeseries with the length of the desired averaging time (port of \code{EC_processing_virtual_measurements})
#'@param u u-wind [m/s]
#'@param v v-wind [m/s]
#'@param w w-wind [m/s]
#'@param theta potential temperature [K]
#'@param s scalar concentration [arbitrary unit] (optional)
#'@param measurement_height measurement height [m], only used for calculation of the stability parameter \code{zeta}
#'@param do_detrending logical, should the data be linearly detrended (mean is kept)? default \code{False}
#'@param do_double_rotation logical, should the wind data be double rotated? default \code{True}
#'@param do_flagging logical, should the data be flagged? default \code{True}, i.e. several flags are calculated, but no data is removed, can be used for quality analysis
#'@details The vertical-wind flag uses the mean w before rotation (after double rotation the mean w is zero by construction). Missing values are ignored in means, standard deviations and covariances. The Obukhov length uses cov(w,theta) with potential temperature, i.e. no humidity (virtual) correction. The stationarity flag uses sub-intervals of length \code{len(u)//6}.
#'
#'@return pandas DataFrame (one row) of post-processed eddy-covariance data
#'@export
#'
def ec_processing_virtual_measurements(u,v,w,theta,s=None,measurement_height=1,do_detrending=False,do_double_rotation=True,do_flagging=True):
    u,v,w,theta=[np.array(x,dtype=float,copy=True) for x in (u,v,w,theta)]
    do_scalar=s is not None
    if do_scalar:
        s=np.array(s,dtype=float,copy=True)
    ndata=len(u)
    column_names=["u_mean","v_mean","w_mean","theta_mean","s_mean",
                  "u_sd","v_sd","w_sd","theta_sd","s_sd",
                  "wd","ws",
                  "tke","ustar","L","zeta","xb","yb",
                  "cov_uw","cov_vw","cov_uv","cov_thetaw","cov_sw",
                  "flag_all","flag_stationarity","flag_w","flag_itc",
                  "rotation_angle1","rotation_angle2",
                  "ampl_res_u","ampl_res_v","ampl_res_w","ampl_res_theta","ampl_res_s"]
    out=pd.DataFrame(np.full((1,len(column_names)),np.nan),columns=column_names)
    mean=lambda x: _nan_stat(np.nanmean,x)
    sd=lambda x: _nan_stat(np.nanstd,x,ddof=1)
    #amplitude resolution
    out["ampl_res_u"]=get_amplitude_resolution(u)
    out["ampl_res_v"]=get_amplitude_resolution(v)
    out["ampl_res_w"]=get_amplitude_resolution(w)
    out["ampl_res_theta"]=get_amplitude_resolution(theta)
    if do_scalar: out["ampl_res_s"]=get_amplitude_resolution(s)
    w_mean_raw=mean(w)
    #wind (before rotation, assumes that the sonic is oriented towards north as indicated on the instrument)
    out["ws"]=mean(calc_windspeed(u,v))
    out["wd"]=calc_circular_mean(calc_windDirection(u,v))
    #double rotation
    if do_double_rotation:
        rot=rotate_double(u,v,w)
        out["rotation_angle1"]=rot[3]
        out["rotation_angle2"]=rot[4]
        u,v,w=rot[0:3]
    #flagging: stationarity
    if do_flagging:
        out["flag_stationarity"]=flag_stationarity(theta,w,nsub=int(ndata/6))
    #detrending
    if do_detrending:
        u,v,w,theta=[detrend_keep_mean(x) for x in (u,v,w,theta)]
        if do_scalar: s=detrend_keep_mean(s)
    #averaging
    out["u_mean"]=mean(u)
    out["u_sd"]=sd(u)
    out["v_mean"]=mean(v)
    out["v_sd"]=sd(v)
    out["w_mean"]=mean(w)
    out["w_sd"]=sd(w)
    out["theta_mean"]=mean(theta)
    out["theta_sd"]=sd(theta)
    if do_scalar:
        out["s_mean"]=mean(s)
        out["s_sd"]=sd(s)
    out["cov_uw"]=calc_cov_pairwise_complete(u,w)
    out["cov_uv"]=calc_cov_pairwise_complete(u,v)
    out["cov_vw"]=calc_cov_pairwise_complete(v,w)
    out["cov_thetaw"]=calc_cov_pairwise_complete(w,theta)
    if do_scalar: out["cov_sw"]=calc_cov_pairwise_complete(s,w)
    #calculate turbulence statistics
    g=lambda c: out.at[0,c]
    out["tke"]=calc_tke(g("u_sd"),g("v_sd"),g("w_sd"))
    out["ustar"]=calc_ustar(g("cov_uw"),g("cov_vw"))
    out["L"]=calc_L(g("ustar"),g("theta_mean"),g("cov_thetaw"))
    out["zeta"]=calc_zeta(measurement_height,g("L"))
    aniso=calc_anisotropy(g("u_sd")**2,g("cov_uv"),g("cov_uw"),g("v_sd")**2,g("cov_vw"),g("w_sd")**2)
    out["xb"]=aniso["xb"]
    out["yb"]=aniso["yb"]
    #flagging: the other flags
    if do_flagging:
        out["flag_itc"]=float(flag_most(g("w_sd"),g("ustar"),g("zeta")))
        out["flag_w"]=float(flag_w(w_mean_raw))
        out["flag_all"]=out[["flag_stationarity","flag_itc","flag_w"]].max(axis=1,skipna=True)
    return out
