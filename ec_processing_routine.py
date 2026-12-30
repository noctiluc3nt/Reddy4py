import numpy as np
import pandas as pd
import logging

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
    flux_intermittency=calc_flux_intermittency(dat[:,3]) #intermittency in temperature (NaN if the data is too short)
    #quality flags
    qf_w=flag_w(w_mean_raw)
    qf_most=flag_most(w_sd,ustar,zeta)
    qf_stationarity=2
    try:
        qf_stationarity=flag_stationarity(dat[:,2],dat[:,3]) #stationarity flag for w'Ts'
    except:
        print("An error in stationary flag calculation occurred.")
        if do_log:
            logging.exception("Stationarity flag calculation failed for %s", TIMESTAMP)
    qf_all=max(qf_w,qf_most,qf_stationarity)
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
    print(row)
    if do_log:
        logging.debug("Output row:\n%s", row)
    return(row)