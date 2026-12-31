import numpy as np
import pandas as pd
import logging
import warnings

from .anisotropy import *
from .auxillary import *
from .constants import *
from .diagnostics_meteorology import *
from .diagnostics_turbulence import *
from .ec_processing import *

#from Reddy4py.anisotropy import *
#from Reddy4py.auxillary import *
#from Reddy4py.constants import *
#from Reddy4py.diagnostics_meteorology import *
#from Reddy4py.diagnostics_turbulence import *
#from Reddy4py.ec_processing import *


def ec_processing_rt(dat,TIMESTAMP,convert_sos2Ts=True,
                     measurement_height=4.4,do_log=True,pressure=101325,
                     do_SNDcorrection=True,do_WPLcorrection=True,A=7/8,B=7/8):
    """
    eddy-covariance post-processing of high-frequency data from Finse 

    @input numpy array with columns: u-v-w-Ts-h2o-co2(-ch4) (high-frequency data from table {station}_HFData)
    @return post-processed, quality-controlled, averaged fluxes and co (for inserting back to table ch_{station}postproc)

    Units (same processing as the R routine EC_processing_realtime):
    u, v, w [m/s]; Ts [K] (or speed of sound [m/s] if convert_sos2Ts);
    h2o: dry mole fraction [mmol/mol] and co2: dry mole fraction [umol/mol = ppm] -> no WPL correction is needed;
    ch4 (optional): density [mg/m^3] -> WPL correction is applied (do_WPLcorrection=True).
    Output: SH, LH [W/m^2], ET [kg/(m^2 s)], CF (CO2 flux) [umol/(m^2 s)], CH4F [mg/(m^2 s)]; means and sd of gases in input units.
    pressure: air pressure [Pa] used for the air densities.
    do_SNDcorrection: SND and cross-wind correction of the sensible heat flux; the Obukhov length uses the buoyancy flux
    (cross-wind correction only, no humidity correction).
    """
    dat = np.array(dat,dtype=float,copy=True)
    if dat.shape[1] not in (6,7):
        raise ValueError("expected 6 columns (u, v, w, SOS/Ts, H2O, CO2) or 7 columns with CH4")
    #units
    if convert_sos2Ts:
        dat[:,3]=sos2Ts(dat[:,3])
    do_methane=(dat.shape[1]>6)
    #despiking (range) + spike counting; limits as in the R routine
    limits={0:(-15,15),1:(-15,15),2:(-4,4),3:(230,300),4:(0,70),5:(300,600),6:(0,12)}
    nr_spikes={}
    for i in range(dat.shape[1]):
        nr_spikes[i]=count_spikes(dat[:,i],*limits[i])
        dat[:,i]=despiking(dat[:,i],*limits[i])
    nr_spikes_u,nr_spikes_v,nr_spikes_w,nr_spikes_Ts,nr_spikes_h2o,nr_spikes_co2=[nr_spikes[i] for i in range(6)]
    #amplitude resolution
    ampl_res_u,ampl_res_v,ampl_res_w,ampl_res_Ts,ampl_res_h2o,ampl_res_co2=[get_amplitude_resolution(dat[:,i]) for i in range(6)]
    #wind direction + mean
    wd_mean=calc_circular_mean(calc_windDirection(dat[:,0],dat[:,1]))
    ws_mean=np.nanmean(calc_windspeed(dat[:,0],dat[:,1]))
    #double rotation
    w_mean_raw=np.nanmean(dat[:,2]) #mean w before rotation (after rotation it vanishes by construction)
    wind_rotated=rotate_double(dat[:,0],dat[:,1],dat[:,2])
    dat[:,0],dat[:,1],dat[:,2]=wind_rotated[0:3]
    dr_rot1=wind_rotated[3]
    dr_rot2=wind_rotated[4]
    #means and standard deviations
    means=np.nanmean(dat,axis=0)
    sds=np.nanstd(dat,axis=0,ddof=1)
    u_mean,v_mean,w_mean,Ts_mean,h2o_mean,co2_mean=means[:6]
    u_sd,v_sd,w_sd,Ts_sd,h2o_sd,co2_sd=sds[:6]
    if do_methane:
        ch4_mean=means[6]
        ch4_sd=sds[6]
        nr_spikes_ch4=nr_spikes[6]
        ampl_res_ch4=get_amplitude_resolution(dat[:,6])
    #covariances (pairwise complete observations; gases with maximized cross-correlation, i.e. lag-time corrected)
    cov_uw=calc_cov_pairwise_complete(dat[:,0],dat[:,2])
    cov_uv=calc_cov_pairwise_complete(dat[:,0],dat[:,1])
    cov_vw=calc_cov_pairwise_complete(dat[:,1],dat[:,2])
    cov_wTs=calc_cov_pairwise_complete(dat[:,2],dat[:,3])
    cov_h2ow=calc_cov(dat[:,2],dat[:,4],maxlag=120)["cov_maximized"]
    cov_co2w=calc_cov(dat[:,2],dat[:,5],maxlag=120)["cov_maximized"]
    cov_ch4w=calc_cov(dat[:,2],dat[:,6],maxlag=120)["cov_maximized"] if do_methane else None
    #fluxes: H2O, CO2 as dry mole fractions (no WPL), CH4 as density (WPL)
    fl=calc_ec_fluxes(Ts_mean,u_mean,v_mean,cov_uw,cov_vw,cov_wTs,
                      h2o_mean,cov_h2ow,co2_mean,cov_co2w,
                      ch4_mean if do_methane else None,cov_ch4w,
                      pressure=pressure,do_SNDcorrection=do_SNDcorrection,
                      do_WPLcorrection=do_WPLcorrection,A=A,B=B)
    T_mean=fl["Tair"]
    sh=fl["sh"]
    lh=fl["lh"]
    et=fl["evap"]
    cf=fl["co2_flux"]
    cov_wT=fl["cov_wTb"] #buoyancy flux for the Obukhov length
    #some more internal turbulence quantities
    br=calc_br(sh,lh)
    tke=calc_tke(u_sd,v_sd,w_sd)
    ustar=calc_ustar(cov_uw,cov_vw)
    z0=ustar2z0(ustar)
    dshear=calc_dshear(cov_uw,cov_vw)
    obukhov_length=calc_L(ustar,fl["Tv"],cov_wT)
    zeta=calc_zeta(measurement_height,obukhov_length)
    flux_intermittency=calc_flux_intermittency(dat[:,3],nsub=max(len(dat)//6,2)) #intermittency in temperature, sub-intervals of 1/6 of the period (6000 samples for 30 min at 20 Hz)
    #quality flags
    qf_w=int(flag_w(w_mean_raw))
    qf_most=int(flag_most(w_sd,ustar,zeta))
    qf_stationarity=2
    try:
        qf_stationarity=int(flag_stationarity(dat[:,2],dat[:,3],nsub=max(len(dat)//12,2))) #stationarity flag for w'Ts' (sub-intervals of 1/12 of the averaging period: 3000 samples for 30 min at 20 Hz)
    except:
        print("An error in stationary flag calculation occurred.")
        if do_log:
            logging.exception("Stationarity flag calculation failed for %s", TIMESTAMP)
    qf_all=int(max(qf_w,qf_most,qf_stationarity))
    #anisotropy
    xb=0
    yb=0
    try:
        aniso=calc_anisotropy(u_sd**2,cov_uv,cov_uw,v_sd**2,cov_vw,w_sd**2)
        xb=aniso['xb']
        yb=aniso['yb']
    except:
        print("An error in anisotropy calculation occurred.")
        if do_log:
            logging.exception("Anisotropy calculation failed for %s", TIMESTAMP)
        xb=np.nan
        yb=np.nan
    ### return
    dr_rot1 = np.int32(-1) if np.isnan(dr_rot1) else np.int32(dr_rot1)
    dr_rot2 = np.int32(-1) if np.isnan(dr_rot2) else np.int32(dr_rot2)
    row=pd.DataFrame([TIMESTAMP,u_mean,v_mean,w_mean,Ts_mean,T_mean,h2o_mean,co2_mean,
                     u_sd,v_sd,w_sd,Ts_sd,h2o_sd,co2_sd,
                     cov_uw,cov_vw,cov_uv,wd_mean,ws_mean,
                     ustar,tke,dshear,z0,
                     sh,lh,et,br,cf,
                     obukhov_length,zeta,xb,yb,flux_intermittency,
                     dr_rot1,dr_rot2,nr_spikes_u,nr_spikes_v,nr_spikes_w,
                     nr_spikes_Ts,nr_spikes_h2o,nr_spikes_co2,
                     ampl_res_u,ampl_res_v,ampl_res_w,ampl_res_Ts,ampl_res_h2o,ampl_res_co2,
                     qf_most,qf_stationarity,qf_w,qf_all]).T
    row.columns=["time","u_mean","v_mean","w_mean","Ts_mean","T_mean","h2o_mean","co2_mean",
                     "u_sd","v_sd","w_sd","Ts_sd","h2o_sd","co2_sd",
                     "cov_uw","cov_vw","cov_uv","wd_mean","ws_mean",
                     "ustar","tke","dshear","z0",
                     "SH","LH","ET","BR","CF",
                     "L","zeta","xb","yb","flux_intermittency",
                     "dr_rot1","dr_rot2","nr_spikes_u","nr_spikes_v","nr_spikes_w",
                     "nr_spikes_Ts","nr_spikes_h2o","nr_spikes_co2",
                     "ampl_res_u","ampl_res_v","ampl_res_w","ampl_res_Ts","ampl_res_h2o","ampl_res_co2",
                     "qf_most","qf_stationarity","qf_w","qf_all"]
    if do_methane:
        row["ch4_mean"] = ch4_mean
        row["ch4_sd"] = ch4_sd
        row["CH4F"] = fl["ch4_flux"]
        row["nr_spikes_ch4"] = nr_spikes_ch4
        row["ampl_res_ch4"] = ampl_res_ch4
    if do_log:
        logging.debug("Output row:\n%s", row)
    return(row)


#' Apply quality control on high-frequency data (e.g. as post-processing for MRD or quadrant analysis)
#'
#'@description Despiking, rotation and detrending of high-frequency data (port of \code{apply_quality_control} from the R code)
#'@param u,v,w wind components [m/s] (sonic)
#'@param temp sonic temperature [K]
#'@param h2o H2O dry mole fraction [mmol/mol] (optional)
#'@param co2 CO2 dry mole fraction [umol/mol] (optional)
#'@param ch4 CH4 density [mg/m^3] (optional)
#'@param do_despiking logical, should the data be despiked? default \code{True}
#'@param despike_u,despike_v,despike_w,despike_temp,despike_h2o,despike_co2,despike_ch4 sequences with 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis (see \code{despiking}); \code{None} for no despiking of the gases. A failed skewness/kurtosis test only gives a message (\code{remove_block=False}).
#'@param do_double_rotation logical, should the wind data be double rotated? default \code{True}
#'@param do_planar_fit logical, should the wind data be rotated with the planar fit method? default \code{False} (not together with double rotation)
#'@param do_detrending logical, should the data be linearly detrended (mean is kept)? default \code{False}
#'
#'@return dictionary with the quality-controlled time series \code{u, v, w, Ts} (and \code{h2o, co2, ch4} if given)
#'@export
#'
def apply_quality_control(u,v,w,temp,h2o=None,co2=None,ch4=None,
                          do_despiking=True,despike_u=(-15,15,10,2,8),despike_v=(-15,15,10,2,8),despike_w=(-4,4,10,2,8),
                          despike_temp=(230,300,10,2,8),despike_h2o=(0,70,10,2,8),despike_co2=(300,600,10,4,10),despike_ch4=(0,12,10,2,8),
                          do_double_rotation=True,do_planar_fit=False,do_detrending=False):
    do_h2o=h2o is not None
    do_co2=co2 is not None
    do_ch4=ch4 is not None
    if do_double_rotation and do_planar_fit:
        raise ValueError("Either double rotation or planar fit can be applied, not both.")
    u,v,w,temp=[np.array(x,dtype=float,copy=True) for x in (u,v,w,temp)]
    if do_h2o: h2o=np.array(h2o,dtype=float,copy=True)
    if do_co2: co2=np.array(co2,dtype=float,copy=True)
    if do_ch4: ch4=np.array(ch4,dtype=float,copy=True)
    #despiking
    if do_despiking:
        u=_despike(u,despike_u)
        v=_despike(v,despike_v)
        w=_despike(w,despike_w)
        temp=_despike(temp,despike_temp)
        if do_h2o and despike_h2o is not None: h2o=_despike(h2o,despike_h2o)
        if do_co2 and despike_co2 is not None: co2=_despike(co2,despike_co2)
        if do_ch4 and despike_ch4 is not None: ch4=_despike(ch4,despike_ch4)
    #rotation
    if do_double_rotation:
        u,v,w=rotate_double(u,v,w)[0:3]
    if do_planar_fit:
        u,v,w=rotate_planar(u,v,w)[0:3]
    #detrending
    if do_detrending:
        u,v,w,temp=[detrend_keep_mean(x) for x in (u,v,w,temp)]
        if do_h2o: h2o=detrend_keep_mean(h2o)
        if do_co2: co2=detrend_keep_mean(co2)
        if do_ch4: ch4=detrend_keep_mean(ch4)
    out={"u":u,"v":v,"w":w,"Ts":temp}
    if do_h2o: out["h2o"]=h2o
    if do_co2: out["co2"]=co2
    if do_ch4: out["ch4"]=ch4
    return out


def _despike(x,th):
    """despiking with a 5-element threshold vector (low, up, MAD factor, skewness, kurtosis), skewness/kurtosis failure only gives a message"""
    return despiking(x,(th[0],th[1]),th[2],th[3],th[4],remove_block=False)


_EC_COLUMNS=["u_mean","v_mean","w_mean","Ts_mean","h2o_mean","co2_mean","ch4_mean",
             "u_sd","v_sd","w_sd","Ts_sd","h2o_sd","co2_sd","ch4_sd",
             "wd","ws",
             "tke","ustar","L","zeta",
             "cov_uw","cov_vw","cov_uv","cov_wTs","cov_vTs","cov_h2ow","cov_co2w","cov_ch4w",
             "cov_wT_snd",
             "sh","lh","co2_flux","ch4_flux",
             "flag_all","flag_stationarity","flag_distortion","flag_w","flag_itc",
             "rotation_angle1","rotation_angle2",
             "nr_spikes_u","nr_spikes_v","nr_spikes_w","nr_spikes_Ts","nr_spikes_h2o","nr_spikes_co2","nr_spikes_ch4",
             "ampl_res_u","ampl_res_v","ampl_res_w","ampl_res_Ts","ampl_res_h2o","ampl_res_co2","ampl_res_ch4"]


def _nan_stat(f,x,**kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        return f(x,**kw)


def _mean(x):
    return _nan_stat(np.nanmean,x)


def _sd(x):
    return _nan_stat(np.nanstd,x,ddof=1)


def _flux_columns(out,i,measurement_height,do_h2o,do_co2,do_ch4,pressure,do_SNDcorrection,do_WPLcorrection,A,B):
    """fluxes, turbulence statistics of row i of the data frame out (port of the internal R function calc_ec_fluxes + the following statistics)"""
    g=lambda c: out.at[i,c]
    fl=calc_ec_fluxes(g("Ts_mean"),g("u_mean"),g("v_mean"),g("cov_uw"),g("cov_vw"),g("cov_wTs"),
                      g("h2o_mean") if do_h2o else None,g("cov_h2ow") if do_h2o else None,
                      g("co2_mean") if do_co2 else None,g("cov_co2w") if do_co2 else None,
                      g("ch4_mean") if do_ch4 else None,g("cov_ch4w") if do_ch4 else None,
                      pressure=pressure,do_SNDcorrection=do_SNDcorrection,do_WPLcorrection=do_WPLcorrection,A=A,B=B)
    if do_SNDcorrection:
        out.at[i,"cov_wT_snd"]=fl["cov_wT"]
    out.at[i,"sh"]=fl["sh"]
    if do_h2o: out.at[i,"lh"]=fl["lh"]
    if do_co2: out.at[i,"co2_flux"]=fl["co2_flux"]
    if do_ch4: out.at[i,"ch4_flux"]=fl["ch4_flux"]
    out.at[i,"tke"]=calc_tke(g("u_sd"),g("v_sd"),g("w_sd"))
    out.at[i,"ustar"]=calc_ustar(g("cov_uw"),g("cov_vw"))
    out.at[i,"L"]=calc_L(g("ustar"),fl["Tv"],fl["cov_wTb"]) #Obukhov length from the buoyancy flux
    out.at[i,"zeta"]=calc_zeta(measurement_height,g("L"))


def _store_output(out,store,format_out,filename):
    if not store:
        return
    if filename is None:
        filename="ec-processing_Reddy_"+pd.Timestamp.now("UTC").strftime("%Y-%m-%d_%H%M%S")+"."+format_out
    if format_out in ("txt","dat"):
        out.to_csv(filename,sep=" ",index=False,na_rep="NA")
    elif format_out=="csv":
        out.to_csv(filename,index=False,na_rep="NA")
    else:
        warnings.warn("You chose an output format that is not available by default in this function (txt, dat, csv). But you can store the returned data frame in the desired format yourself.")


#' Eddy-covariance post-processing for near-real-time analysis (several averaging intervals)
#'
#'@description An example for an eddy-covariance post-processing routine utilizing the functions from ec_processing.py (port of \code{EC_processing_realtime}). Units of the gas data: H2O and CO2 have to be given as \bold{dry mole fractions} (H2O in mmol/mol, CO2 in umol/mol = ppm), so that no WPL correction is needed; CH4 has to be given as \bold{density} (mg/m^3), for which the WPL correction is applied (default). The fluxes are returned as: sensible and latent heat flux in W/m^2, CO2 flux in umol/(m^2 s), CH4 flux in mg/(m^2 s). The covariances are calculated per averaging interval (sample covariance, pairwise complete observations, no lag-time shift) in the units of the input data.
#'@param u,v,w wind components [m/s] (sonic)
#'@param temp sonic temperature [K] (sonic)
#'@param h2o H2O dry mole fraction [mmol/mol] (gas analyzer, optional)
#'@param co2 CO2 dry mole fraction [umol/mol] (gas analyzer, optional)
#'@param ch4 CH4 density [mg/m^3] (gas analyzer, optional)
#'@param time_resolution time resolution of the measurements [s], default 20 Hz = 0.05 s
#'@param time_averaging desired time averaging for flux calculations [min], default 30 minutes
#'@param measurement_height measurement height [m], only used for calculation of the stability parameter \code{zeta}
#'@param do_despiking logical, should the data be despiked (separately for each averaging interval)? default \code{True}. A failed skewness/kurtosis test of an interval only gives a message (data are kept, \code{remove_block=False})
#'@param despike_u,despike_v,despike_w,despike_temp,despike_h2o,despike_co2,despike_ch4 sequences with 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis (see \code{despiking}); defaults as in the R code, \code{None} for no despiking of the gases
#'@param do_detrending logical, should the data be linearly detrended (per averaging interval, the mean is kept)? default \code{False}
#'@param do_double_rotation logical, should the wind data be double rotated (per interval)? default \code{True}
#'@param do_flagging logical, should the data be flagged? default \code{True}; no data is removed. The vertical velocity flag is based on the mean vertical velocity before rotation.
#'@param dir_blocked sequence with 2 elements: wind directions blocked through mast or tower, used in flow distortion flag only, default \code{None} (flag is then 0)
#'@param do_SNDcorrection logical, should SND correction be applied? default \code{True}. The Obukhov length is calculated from the buoyancy flux (cross-wind correction only); the sensible heat flux uses the SND corrected flux.
#'@param A,B constants used in SND correction, default \code{7/8} for CSAT3 sonic
#'@param do_WPLcorrection logical, should the WPL correction be applied to the CH4 density flux? default \code{True}
#'@param store logical, should the output be stored? default \code{False} (R: \code{TRUE})
#'@param format_out file format of the output, \code{txt}, \code{dat} (blank separated) or \code{csv}, only used if \code{store=True}
#'@param filename desired output filename, default \code{None} (date and time of the run is used), only used if \code{store=True}
#'@param pressure air pressure [Pa] used for the conversion to air densities, default 101325
#'@param nsub_stationarity length of the sub-intervals [number of samples] for the stationarity flag, default \code{None} for 1/6 of the averaging interval
#'
#'@return pandas DataFrame (one row per complete averaging interval) of post-processed eddy-covariance data. Means are in the units of the input data.
#'@export
#'
def ec_processing_realtime(u,v,w,temp,h2o=None,co2=None,ch4=None,
                           time_resolution=0.05,time_averaging=30,measurement_height=1,
                           do_despiking=True,despike_u=(-15,15,10,2,8),despike_v=(-15,15,10,2,8),despike_w=(-4,4,10,2,8),
                           despike_temp=(230,300,10,2,8),despike_h2o=(0,70,10,2,8),despike_co2=(300,600,10,4,10),despike_ch4=(0,12,10,2,8),
                           do_detrending=False,do_double_rotation=True,
                           do_flagging=True,dir_blocked=None,
                           do_SNDcorrection=True,A=7/8,B=7/8,do_WPLcorrection=True,
                           store=False,format_out="csv",filename=None,
                           pressure=101325,nsub_stationarity=None):
    do_h2o=h2o is not None
    do_co2=co2 is not None
    do_ch4=ch4 is not None
    u,v,w,temp=[np.array(x,dtype=float,copy=True) for x in (u,v,w,temp)]
    if do_h2o: h2o=np.array(h2o,dtype=float,copy=True)
    if do_co2: co2=np.array(co2,dtype=float,copy=True)
    if do_ch4: ch4=np.array(ch4,dtype=float,copy=True)
    #check length of data, time resolution, desired averaging time and their consistence
    ndata=len(u)
    if not all(len(x)==ndata for x in (v,w,temp)+tuple(x for x in (h2o,co2,ch4) if x is not None)):
        raise ValueError("All time series have to be of the same length.")
    nint=ndata*time_resolution/(time_averaging*60) #number of output values
    if nint<1:
        raise ValueError("The measurement time is too short for the desired averaging time -- check time resolution and desired averaging time.")
    nint=int(np.floor(nint+1e-9)) #only complete averaging intervals are processed
    lint=int(round(time_averaging*60/time_resolution)) #length of averaging interval, i.e. number of measurements to be averaged
    if nsub_stationarity is None:
        nsub_stationarity=lint//6
    interval=lambda i: slice(i*lint,(i+1)*lint)
    per_interval=lambda x,f: [f(x[interval(i)]) for i in range(nint)] #apply f to each averaging interval
    out=pd.DataFrame(np.full((nint,len(_EC_COLUMNS)),np.nan),columns=_EC_COLUMNS)
    #despiking (spikes are counted per interval before they are removed; despiking is done separately for each interval)
    if do_despiking:
        def despike_each(x,th):
            for i in range(nint):
                x[interval(i)]=_despike(x[interval(i)],th)
            return x
        count_each=lambda x,th: per_interval(x,lambda xi: count_spikes(xi,(th[0],th[1])))
        out["nr_spikes_u"]=count_each(u,despike_u)
        out["nr_spikes_v"]=count_each(v,despike_v)
        out["nr_spikes_w"]=count_each(w,despike_w)
        out["nr_spikes_Ts"]=count_each(temp,despike_temp)
        if do_h2o and despike_h2o is not None: out["nr_spikes_h2o"]=count_each(h2o,despike_h2o)
        if do_co2 and despike_co2 is not None: out["nr_spikes_co2"]=count_each(co2,despike_co2)
        if do_ch4 and despike_ch4 is not None: out["nr_spikes_ch4"]=count_each(ch4,despike_ch4)
        u=despike_each(u,despike_u)
        v=despike_each(v,despike_v)
        w=despike_each(w,despike_w)
        temp=despike_each(temp,despike_temp)
        if do_h2o and despike_h2o is not None: h2o=despike_each(h2o,despike_h2o)
        if do_co2 and despike_co2 is not None: co2=despike_each(co2,despike_co2)
        if do_ch4 and despike_ch4 is not None: ch4=despike_each(ch4,despike_ch4)
    #amplitude resolution (per interval)
    out["ampl_res_u"]=per_interval(u,get_amplitude_resolution)
    out["ampl_res_v"]=per_interval(v,get_amplitude_resolution)
    out["ampl_res_w"]=per_interval(w,get_amplitude_resolution)
    out["ampl_res_Ts"]=per_interval(temp,get_amplitude_resolution)
    if do_h2o: out["ampl_res_h2o"]=per_interval(h2o,get_amplitude_resolution)
    if do_co2: out["ampl_res_co2"]=per_interval(co2,get_amplitude_resolution)
    if do_ch4: out["ampl_res_ch4"]=per_interval(ch4,get_amplitude_resolution)
    #loop over intervals: wind statistics, double rotation, stationarity flag, detrending
    w_mean_raw=np.zeros(nint) #mean vertical velocity before rotation
    for i in range(nint):
        ii=interval(i)
        #wind (before rotation, assumes that the sonic is oriented towards north as indicated on the instrument)
        out.at[i,"ws"]=_mean(calc_windspeed(u[ii],v[ii]))
        out.at[i,"wd"]=calc_circular_mean(calc_windDirection(u[ii],v[ii]))
        w_mean_raw[i]=_mean(w[ii])
        if do_flagging:
            out.at[i,"flag_distortion"]=0 if dir_blocked is None else flag_distortion(u[ii],v[ii],dir_blocked)
        #double rotation
        if do_double_rotation:
            rot=rotate_double(u[ii],v[ii],w[ii])
            out.at[i,"rotation_angle1"]=rot[3]
            out.at[i,"rotation_angle2"]=rot[4]
            u[ii],v[ii],w[ii]=rot[0:3]
        #flagging: stationarity
        if do_flagging:
            out.at[i,"flag_stationarity"]=flag_stationarity(temp[ii],w[ii],nsub=nsub_stationarity)
        #detrending (per averaging interval, mean is kept)
        if do_detrending:
            u[ii]=detrend_keep_mean(u[ii])
            v[ii]=detrend_keep_mean(v[ii])
            w[ii]=detrend_keep_mean(w[ii])
            temp[ii]=detrend_keep_mean(temp[ii])
            if do_h2o: h2o[ii]=detrend_keep_mean(h2o[ii])
            if do_co2: co2[ii]=detrend_keep_mean(co2[ii])
            if do_ch4: ch4[ii]=detrend_keep_mean(ch4[ii])
    #averaging (only complete intervals)
    for name,x in (("u",u),("v",v),("w",w),("Ts",temp),("h2o",h2o),("co2",co2),("ch4",ch4)):
        if x is None: continue
        out[name+"_mean"]=per_interval(x,_mean)
        out[name+"_sd"]=per_interval(x,_sd)
    #covariances (sample covariances per interval using pairwise complete observations)
    cov_int=lambda x,y: [calc_cov_pairwise_complete(x[interval(i)],y[interval(i)]) for i in range(nint)]
    out["cov_uw"]=cov_int(u,w)
    out["cov_uv"]=cov_int(u,v)
    out["cov_vw"]=cov_int(v,w)
    out["cov_wTs"]=cov_int(w,temp)
    out["cov_vTs"]=cov_int(v,temp)
    if do_h2o: out["cov_h2ow"]=cov_int(w,h2o)
    if do_co2: out["cov_co2w"]=cov_int(w,co2)
    if do_ch4: out["cov_ch4w"]=cov_int(w,ch4)
    #fluxes and turbulence statistics
    for i in range(nint):
        _flux_columns(out,i,measurement_height,do_h2o,do_co2,do_ch4,pressure,do_SNDcorrection,do_WPLcorrection,A,B)
    #flagging: the other flags
    if do_flagging:
        out["flag_itc"]=[flag_most(out.at[i,"w_sd"],out.at[i,"ustar"],out.at[i,"zeta"]) for i in range(nint)]
        out["flag_w"]=[float(flag_w(x)) for x in w_mean_raw]
        out["flag_all"]=out[["flag_stationarity","flag_distortion","flag_itc","flag_w"]].max(axis=1,skipna=True)
    _store_output(out,store,format_out,filename)
    return out


#' Eddy-covariance post-processing of one data file (one averaging interval)
#'
#'@description An example for an eddy-covariance post-processing routine utilizing the functions from ec_processing.py, applied to one file/interval (port of \code{EC_processing_per_file}). Units of the gas data as in \code{ec_processing_realtime}: H2O and CO2 as \bold{dry mole fractions} (mmol/mol and umol/mol, no WPL correction), CH4 as \bold{density} (mg/m^3, WPL corrected by default). Fluxes: sensible and latent heat flux in W/m^2, CO2 flux in umol/(m^2 s), CH4 flux in mg/(m^2 s). Nothing is stored by this function.
#'@param u,v,w wind components [m/s] (sonic)
#'@param temp sonic temperature [K] (sonic)
#'@param h2o H2O dry mole fraction [mmol/mol] (gas analyzer, optional)
#'@param co2 CO2 dry mole fraction [umol/mol] (gas analyzer, optional)
#'@param ch4 CH4 density [mg/m^3] (gas analyzer, optional)
#'@param measurement_height measurement height [m], only used for calculation of the stability parameter \code{zeta}
#'@param do_despiking,despike_u,despike_v,despike_w,despike_temp,despike_h2o,despike_co2,despike_ch4,do_detrending,do_double_rotation,do_flagging,dir_blocked,do_SNDcorrection,A,B,do_WPLcorrection,pressure see \code{ec_processing_realtime}
#'@param do_shift2maxccf logical, should the time series be shifted to maximize their cross-correlation (lag-time correction) for the covariances? default \code{True}
#'@param maxlag maximum lag used in \code{shift2maxccf()} [number of samples], default 20 (i.e. 1 s when sampling in 20 Hz)
#'@param nsub_stationarity length of the sub-intervals [number of samples] for the stationarity flag, default \code{None} for 1/6 of the data
#'
#'@return pandas DataFrame (one row) of post-processed eddy-covariance data
#'@export
#'
def ec_processing_per_file(u,v,w,temp,h2o=None,co2=None,ch4=None,
                           measurement_height=1,
                           do_despiking=True,despike_u=(-15,15,10,2,8),despike_v=(-15,15,10,2,8),despike_w=(-4,4,10,2,8),
                           despike_temp=(230,300,10,2,8),despike_h2o=(0,70,10,2,8),despike_co2=(300,600,10,4,10),despike_ch4=(0,12,10,2,8),
                           do_detrending=False,do_double_rotation=True,
                           do_flagging=True,dir_blocked=None,
                           do_SNDcorrection=True,A=7/8,B=7/8,do_WPLcorrection=True,
                           do_shift2maxccf=True,maxlag=20,
                           pressure=101325,nsub_stationarity=None):
    do_h2o=h2o is not None
    do_co2=co2 is not None
    do_ch4=ch4 is not None
    u,v,w,temp=[np.array(x,dtype=float,copy=True) for x in (u,v,w,temp)]
    if do_h2o: h2o=np.array(h2o,dtype=float,copy=True)
    if do_co2: co2=np.array(co2,dtype=float,copy=True)
    if do_ch4: ch4=np.array(ch4,dtype=float,copy=True)
    if nsub_stationarity is None:
        nsub_stationarity=len(u)//6
    out=pd.DataFrame(np.full((1,len(_EC_COLUMNS)),np.nan),columns=_EC_COLUMNS)
    #despiking (spikes are counted before they are removed)
    if do_despiking:
        count=lambda x,th: count_spikes(x,(th[0],th[1]))
        out["nr_spikes_u"]=count(u,despike_u)
        out["nr_spikes_v"]=count(v,despike_v)
        out["nr_spikes_w"]=count(w,despike_w)
        out["nr_spikes_Ts"]=count(temp,despike_temp)
        if do_h2o and despike_h2o is not None: out["nr_spikes_h2o"]=count(h2o,despike_h2o)
        if do_co2 and despike_co2 is not None: out["nr_spikes_co2"]=count(co2,despike_co2)
        if do_ch4 and despike_ch4 is not None: out["nr_spikes_ch4"]=count(ch4,despike_ch4)
        u=_despike(u,despike_u)
        v=_despike(v,despike_v)
        w=_despike(w,despike_w)
        temp=_despike(temp,despike_temp)
        if do_h2o and despike_h2o is not None: h2o=_despike(h2o,despike_h2o)
        if do_co2 and despike_co2 is not None: co2=_despike(co2,despike_co2)
        if do_ch4 and despike_ch4 is not None: ch4=_despike(ch4,despike_ch4)
    #amplitude resolution
    out["ampl_res_u"]=get_amplitude_resolution(u)
    out["ampl_res_v"]=get_amplitude_resolution(v)
    out["ampl_res_w"]=get_amplitude_resolution(w)
    out["ampl_res_Ts"]=get_amplitude_resolution(temp)
    if do_h2o: out["ampl_res_h2o"]=get_amplitude_resolution(h2o)
    if do_co2: out["ampl_res_co2"]=get_amplitude_resolution(co2)
    if do_ch4: out["ampl_res_ch4"]=get_amplitude_resolution(ch4)
    #wind (before rotation, assumes that the sonic is oriented towards north as indicated on the instrument)
    out["ws"]=_mean(calc_windspeed(u,v))
    out["wd"]=calc_circular_mean(calc_windDirection(u,v))
    w_mean_raw=_mean(w) #mean vertical velocity before rotation
    if do_flagging:
        out["flag_distortion"]=0 if dir_blocked is None else flag_distortion(u,v,dir_blocked)
    #double rotation
    if do_double_rotation:
        rot=rotate_double(u,v,w)
        out["rotation_angle1"]=rot[3]
        out["rotation_angle2"]=rot[4]
        u,v,w=rot[0:3]
    #flagging: stationarity
    if do_flagging:
        out["flag_stationarity"]=flag_stationarity(temp,w,nsub=nsub_stationarity)
    #detrending
    if do_detrending:
        u,v,w,temp=[detrend_keep_mean(x) for x in (u,v,w,temp)]
        if do_h2o: h2o=detrend_keep_mean(h2o)
        if do_co2: co2=detrend_keep_mean(co2)
        if do_ch4: ch4=detrend_keep_mean(ch4)
    #averaging
    for name,x in (("u",u),("v",v),("w",w),("Ts",temp),("h2o",h2o),("co2",co2),("ch4",ch4)):
        if x is None: continue
        out[name+"_mean"]=_mean(x)
        out[name+"_sd"]=_sd(x)
    #covariances
    if do_shift2maxccf:
        def cov(x,y):
            shifted=shift2maxccf(x,y,maxlag=maxlag)
            return calc_cov_pairwise_complete(shifted["var1_shifted"],shifted["var2_shifted"])
    else:
        cov=calc_cov_pairwise_complete
    out["cov_uw"]=cov(u,w)
    out["cov_uv"]=cov(u,v)
    out["cov_vw"]=cov(v,w)
    out["cov_wTs"]=cov(temp,w)
    out["cov_vTs"]=cov(temp,v)
    if do_h2o: out["cov_h2ow"]=cov(h2o,w)
    if do_co2: out["cov_co2w"]=cov(co2,w)
    if do_ch4: out["cov_ch4w"]=cov(ch4,w)
    #fluxes and turbulence statistics
    _flux_columns(out,0,measurement_height,do_h2o,do_co2,do_ch4,pressure,do_SNDcorrection,do_WPLcorrection,A,B)
    #flagging: the other flags
    if do_flagging:
        out["flag_itc"]=float(flag_most(out.at[0,"w_sd"],out.at[0,"ustar"],out.at[0,"zeta"]))
        out["flag_w"]=float(flag_w(w_mean_raw))
        out["flag_all"]=out[["flag_stationarity","flag_distortion","flag_itc","flag_w"]].max(axis=1,skipna=True)
    return out
