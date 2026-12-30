import numpy as np
import pandas as pd
import math
import warnings
from scipy import signal
from .constants import *

#os.chdir("./Reddy4py/")
#from auxillary import *
#from constants import *
#from diagnostics_meteorology import *
#from diagnostics_turbulence import *
#from ec_processing import *

#' Despiking
#'
#'@description Applies (up to) three despiking methods based on pre-defined thresholds
#'@param ts timeseries that shall be despiked
#'@param thresholds vector with two elements representing lower and upper bounds for despiking (pre-defined thresholds)
#'
#'@return despiked timeseries
#'@export
#'
#'@examples
#'set.seed(5)
#'ts1=rnorm(100)
#'despiking(ts1,thresholds=c(-1,1))
#'
#'ts2=rexp(1000)
#'despiking(ts2)
#'
def despiking(ts,threshold_low,threshold_up):
    vec=np.where(ts<threshold_low,np.nan,ts)
    vec=np.where(vec>threshold_up,np.nan,vec)
    return vec

#' Count spikes
#'
#'@description Counts spikes in timeseries
#'
#'@param ts time series
#'@param thresholds vector with lower and upper threshold, e.g. c(0,10)
#'
#'@return number of spikes in timeseries (i.e. values lower than lower threshold and higher than upper threshold)
#'@export
#'
def count_spikes(ts,threshold_low,threshold_up):
    nr_spikes = np.sum(ts<threshold_low) + np.sum(ts>threshold_up)
    return nr_spikes

#' Amplitude resolution
#'
#'@description Gives amplitude resolution of time series (i.e. number of different values in time series)
#'
#'@param ts time series
#'
#'@return number of different values in time series
#'
def get_amplitude_resolution(ts):
    ts=np.asarray(ts,dtype=float)
    return len(np.unique(ts[~np.isnan(ts)]))

#' Set everything smaller than machine epsilon to zero
#'
#'@description Calculates machine epsilon (machine-dependent) and sets everything smaller to exactly zero
#'@param vec vector/time series
#'
#'@return vector of same length, just all values smaller than machine epsilon are set to exactly zero
#'@export
#'
#'@examples
#'ts=c(1,0.1,1e-15,1e-16,1e-17,1e-18,1e-19)
#'ts=smaller_than_machine_epsilon(ts)
#'
def smaller_than_machine_epsilon(vec):
    epsilon=np.finfo(float).eps
    #2.22044604925e-16
    vec=np.where(np.abs(vec)<epsilon,0.0,vec)
    return vec

#' Double rotation
#'
#'@description Double rotation (i.e., sonic coordinate system will be aligned with streamlines)
#'@param u u-wind (levelled sonic)
#'@param v v-wind (levelled sonic)
#'@param w w-wind (levelled sonic)
#'
#'@return list containing the wind in a natural coordinate system (streamwise, crosswise, vertical) and the two rotation angles theta and phi
#'@export
#'
#'@examples
#'wind_rotated=rotate_double(4,3,1) #double rotation can be applied instantenously
#'
def rotate_double(u,v,w):
    u=np.asarray(u,dtype=float)
    v=np.asarray(v,dtype=float)
    w=np.asarray(w,dtype=float)
    #horizontal
    theta=math.atan2(np.nanmean(v),np.nanmean(u))
    u1=u*np.cos(theta) + v*np.sin(theta)
    v1=-u*np.sin(theta) + v*np.cos(theta)
    w1=w
    #vertical
    phi=math.atan2(np.nanmean(w1),np.nanmean(u1))
    u2=u1*np.cos(phi) + w1*np.sin(phi)
    v2=v1
    w2=-u1*np.sin(phi)+w1*np.cos(phi)
    return u2, smaller_than_machine_epsilon(v2), smaller_than_machine_epsilon(w2), (theta*180/np.pi+360)%360, (phi*180/np.pi+360)%360

#' Unit conversion of "parts-per" (molar mixing ratio) to density (for closed-path gas analyzer)
#'
#'@description Unit conversion of "parts-per" to density (for closed-path gas analyzer)
#'@param ppt measurement in parts per thousand [ppt]
#'@param T_mean temperature [K]
#'@param pres pressure [Pa]
#'@param e water vapor pressure [Pa]
#'@param gas which gas? can be either \code{H2O}, \code{CO2}, \code{CH4} (if \code{CO2}/\code{CH4} is selected, make sure that it's still in ppt and not ppm as usual)
#'
#'@return density of the gas [kg/m^3]
#'@export
#'
def ppt2rho(ppt,T_mean=288.15, pres = 101325, e = 0, gas="H2O"):
    Vd=Runiversal()*T_mean/(pres-e) #volume of dry air [m^3/mol]
    if gas == "H2O":
        return ppt/1000*M_H2O()/Vd
    elif gas == "CO2":
        return ppt/1000*M_CO2()/Vd
    elif gas == "CH4":
        return ppt/1000*M_CH4()/Vd
    else:
        raise ValueError("Gas must be one of 'H2O', 'CO2', 'CH4'.")

#' Conversion of molar concentration to density
#'
#'@description Conversion of molar concentration to density
#'@param c molar concentration in mol/m^3
#'@param gas which gas? can be either \code{H2O}, \code{CO2}, \code{CH4}
#'
#'@return density of the gas [kg/m^3]
#'@export
#'
def molarconcentration2density(c, gas="H2O"):
    if gas == "H2O":
        return(c*M_H2O())
    elif gas == "CO2":
        return(c*M_CO2())
    elif gas == "CH4":
        return(c*M_CH4())
    else:
        raise ValueError("You selected a gas which is not available for the conversion here.")
     
#' Conversion of density to mixing ratio
#'
#'@description Conversion of density to mixing ratio
#'@param rho density [kg/m^3]
#'
#'@return mixing ratio of the gas [kg/kg]
#'@export
#'
def density2mixingratio(rho):
    return(rho/rhoAir())


#' Ts2T
#'
#'@description Converts sonic temperature Ts to temperature T
#'
#'@param Ts sonic temperature [K] (similar as virtual temperature)
#'@param q specific humidity [kg/kg]
#'
#'@return temperature [K]
#'@export
#'
def Ts2T(Ts,q):
    return Ts/(1+0.51*q) #same humidity factor as used in the SND correction (SNDcorrection)

#' SND and cross-wind correction of sensible heat flux
#'
#'@description SND and cross-wind correction of sensible heat flux: converts the buoyancy flux cov(w,Ts) (based on sonic temperature Ts) to sensible heat flux
#'@param Ts_mean sonic temperature [K] (averaged)
#'@param u_mean u-wind [m/s] (averaged)
#'@param v_mean v-wind [m/s] (averaged)
#'@param cov_uw cov(u,w) [m^2/s^2]
#'@param cov_vw cov(v,w) [m^2/s^2]
#'@param cov_wTs cov(Ts,w) [K*m/s] (buoyancy flux)
#'@param cov_qw cov(q,w) [kg/kg*m/s] (optional)
#'@param A constant used in cross-wind correction, default \code{A = 7/8} for CSAT3
#'@param B constant used in cross-wind correction, default \code{B = 7/8} for CSAT3
#'@param sos speed of sound [m/s], default \code{sos = csound()} corresponding to 343 m/s
#'
#'@return SND correction of sensible heat flux
#'@export
#'
def SNDcorrection(Ts_mean,u_mean,v_mean,cov_uw,cov_vw,cov_wTs,cov_qw=None,A=7/8,B=7/8):
    if cov_qw is not None:
        #cross-wind and SND correction
        return cov_wTs - 0.51*Ts_mean*cov_qw + 2*Ts_mean/csound()**2*(A*u_mean*cov_uw + B*v_mean*cov_vw)
    else:
        #only cross-wind correction
        return cov_wTs + 2*Ts_mean/csound()**2*(A*u_mean*cov_uw + B*v_mean*cov_vw)


#' WPL correction
#'
#'@description WPL correction (Webb et al., 1980): density correction for trace gas fluxes (i.e., converts volume- to mass-related quantity). The returned flux is a mass flux [kg/(m^2*s)], i.e. it must not be multiplied by the air density again.
#'@param Ts_mean air temperature [K] (the actual temperature, e.g. from \code{Ts2T}, is preferable to the sonic temperature)
#'@param q_mean mass mixing ratio of water vapor rhow/rhod [kg/kg]
#'@param cov_wTs covariance cov(w,T) [m/s*K]
#'@param rhow_mean measured water vapor density [kg/m^3]
#'@param cov_wrhow covariance cov (w,rhow) [m/s*kg/m^3]
#'@param rhoc_mean measured trace gas density [kg/m^3] (only for another gas than water vapor, e.g. CO2, default \code{None})
#'@param cov_wrhoc covariance cov (w,rhoc) [m/s*kg/m^3] (only for another gas than water vapor, default \code{None})
#'@param rhod_mean dry air density [kg/m^3] (only used for the trace gas flux), default \code{None} for using \code{rhoAir()-rhow_mean}
#'
#'@return WPL-corrected flux [kg/(m^2*s)]
#'@export
#'
def WPLcorrection(Ts_mean,q_mean,cov_wTs,rhow_mean,cov_wrhow,rhoc_mean=None,cov_wrhoc=None,rhod_mean=None):
    mu=Runiversal()/Rd()/M_H2O() #molar mass ratio dry air / water vapor (= 1.607, "1.61" in Webb et al., 1980)
    if rhoc_mean is None: #water vapor flux
        return((1+mu*q_mean)*(cov_wrhow+rhow_mean/Ts_mean*cov_wTs))
    if rhod_mean is None:
        rhod_mean=rhoAir()-rhow_mean
    r_mean=rhow_mean/rhod_mean #mixing ratio of water vapor
    return(cov_wrhoc+mu*rhoc_mean/rhod_mean*cov_wrhow+(1+mu*r_mean)*rhoc_mean/Ts_mean*cov_wTs)



### speed of sound to sonic temperature ###
#' Converts speed of sound (sos) to sonic temperature
#'
#'@description Converts speed of sound (sos) to sonic temperature
#'@param sos speed of sound [m/s]
#'
#'@return sonic temperature (virtual temperature) [K]
#'@export
#' 
def sos2Ts(sos):
	return(sos**2/(cpcv()*Rd()))


#' Vertical Velocity Flag
#'
#'@description Vertical velocity flag according to Mauder et al., 2013: After rotation the vertical velocity should vanish, this flag flags high remaining vertical velocities.
#'@param w vertical velocity
#'@param thresholds_w vector containing 2 elements to distinguish between flag=0 and flag=1, as well as flag=1 and flag=2, default: \code{c(0.1,0.15)}
#'
#'@return vertical velocity flags (0: in full agreement with the criterion ... 2: does not fulfill the criterion)
#'@export
#'
#'@examples
#'flag_w(0.01)
#'
def flag_w(w,thresholds_w=[0.1,0.15]):
    if (len(thresholds_w)!=2):
        raise ValueError("thresholds_w has to be a vector of length 2.")
    w=abs(w)
    flag=np.where(w<thresholds_w[0],0,np.where(w<thresholds_w[1],1,2))
    return(flag)



#' Integral Turbulence Characteristics Flag 
#'
#'@description Integral Turbulence Characteristics Flag: Tests the consistency with Monin-Obukhov similarity theory using the scaling functions from Panofsky and Dutton, 1984.
#'@param w_sd standard deviation of vertical velocity
#'@param ustar friction velocity
#'@param zeta stability parameter \code{zeta = z/L}
#'@param thresholds_most vector containing 2 elements to distinguish between flag=0 and flag=1, as well as flag=1 and flag=2, default: \code{c(0.3,0.8)}
#'
#'@return integral turbulence characteristics flags (0: in full agreement with the criterion ... 2: does not fulfill the criterion)
#'@export
#'
#'@examples
#'itc_flag=flag_most(0.2,0.4,-0.3)
#'
def flag_most(w_sd,ustar,zeta,thresholds_most=[0.3,0.8]):
    if (len(thresholds_most)!=2):
        raise ValueError("thresholds_most has to be a vector of length 2.")
    if np.any(np.isnan(ustar)) or np.any(np.isnan(zeta)) or np.any(np.isnan(w_sd)):
        warnings.warn("ustar, zeta or w_sd is NaN, flag is set to 2.")
        return(2)
    parameterized=1.3*(1+3*abs(zeta))**(1/3) #w_sd/ustar parametrized according to scaling function based on zeta (increases with instability)
    itc=abs((w_sd/ustar-parameterized)/parameterized)
    flag=np.where(itc<thresholds_most[0],0,np.where(itc<thresholds_most[1],1,2))
    return(flag)


#' Stationarity Flag
#'
#'@description Stationarity Flag according to Foken and Wichura, 1996 based on the assumption that the covariance of two variables (\code{var1} and \code{var2}, one usually representing vertical velocity) calculated for blocks (of length \code{nsub}) does not differ to much from the total covariance
#'@param var1 variable 1 
#'@param var2 variable 2 (same length as \code{var1}, usually either \code{var1} or \code{var2} represent vertical velocity)
#'@param nsub number of elements used for subsampling (\code{nsub < length(var1)}) 
#'@param thresholds_stationarity vector containing 2 elements to distinguish between flag=0 and flag=1, as well as flag=1 and flag=2, default: \code{c(0.3,1)}
#'
#'@return stationarity flags (0: in full agreement with the criterion ... 2: does not fulfill the criterion)
#'@export
#'
#'@examples
#'set.seed(5)
#'ts1=rnorm(30)
#'ts2=rnorm(30)
#'flag_stationarity(ts1,ts2,nsub=6)
#'
def flag_stationarity(var1, var2, nsub=3000, thresholds_stationarity=(0.3,1)):
    if len(var1) != len(var2):
        raise ValueError("var1 and var2 have to be of equal length.")
    if len(thresholds_stationarity) != 2:
        raise ValueError("thresholds_stationarity has to be a vector of length 2.")
    nint = len(var1)//nsub
    if nint <= 1:
        raise ValueError("nsub is chosen too large.")
    var1 = np.asarray(var1, dtype=float)
    var2 = np.asarray(var2, dtype=float)
    rnfs = np.empty(nint)
    cov_complete = calc_cov_pairwise_complete(var1, var2)
    if np.isnan(cov_complete) or cov_complete == 0:
        warnings.warn("The total covariance is NaN or 0, flag set to 2.")
        return 2
    for i in range(nint):
        isub = slice(i * nsub, (i + 1) * nsub)
        cov_sub = calc_cov_pairwise_complete(var1[isub], var2[isub])
        rnfs[i] = abs((cov_complete - cov_sub) / cov_complete)
    rnf = np.nanmean(rnfs)
    if np.isnan(rnf):
        return 2
    if rnf < thresholds_stationarity[0]:
        flag = 0
    elif rnf < thresholds_stationarity[1]:
        flag = 1
    else:
        flag = 2
    return flag


### fluxes (unit conversion) ###
#' Converts cov(w,T) to sensible heat flux SH
#'
#'@description Converts cov(T,w) to sensible heat flux SH
#'@param cov_wT covariance cov(w,T) [K m/s]
#'@param rho density of air [kg/m^3] (optional)
#'
#'@return sensible heat flux [W/m^2]
#'@export
#'
def cov2sh(cov_wT,rho=None):
	if rho is None:
		rho = rhoAir()
	return(rho*cp()*cov_wT)


#' Converts cov(w,q) to latent heat flux LH
#'
#'@description Converts cov(w,q) to latent heat flux LH
#'@param cov_wq covariance cov(w,q) [m/s]
#'@param rho density of air [kg/m^3] (optional)
#'
#'@return latent heat flux [W/m^2]
#'@export
#'
def cov2lh(cov_wq,rho=None):
	if (rho is None):
		rho = rhoAir()
	return(rho*Lv()*cov_wq)


#' Converts cov(co2,w) to CO2 flux
#'
#'@description Converts cov(co2,w) to CO2 flux
#'@param cov_co2w covariance cov(co2,w) [m/s]
#'@param rho density of air [kg/m^3] (optional)
#'
#'@return CO2 flux [kg/(m^2*s)]
#'@export
#'
def cov2cf(cov_co2w,rho=None):
    if rho is None:
        rho = rhoAir()
    return(rho*cov_co2w)


#' Calculates covariance based on pairwise complete obs
#'
#'@description calculates covariance by ignoring np.nan
#'@param x vector, first timeseries
#'@param y vector, second timeseries
#'
def calc_cov_pairwise_complete(x,y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    valid = np.isfinite(x) & np.isfinite(y)
    if valid.sum() < 2:
        return np.nan
    return np.cov(x[valid],y[valid],ddof=1)[0,1]


#' Turbulent fluxes from averaged data and covariances
#'
#'@description Converts averaged data and covariances to fluxes (port of \code{calc_ec_fluxes} from the R code). H2O and CO2 are \bold{dry mole fractions} (H2O in mmol/mol, CO2 in umol/mol): their covariances with w, multiplied with the dry air density, directly give the fluxes (no WPL correction necessary). CH4 is a \bold{density} (mg/m^3), for which the WPL correction (Webb et al., 1980) is applied.
#'@param Ts_mean,u_mean,v_mean mean sonic temperature [K] and (rotated) wind components [m/s]
#'@param cov_uw,cov_vw,cov_wTs covariances [m^2/s^2, m^2/s^2, K m/s]
#'@param h2o_mean,cov_h2ow H2O dry mole fraction [mmol/mol] and its covariance with w (\code{None}: dry air assumed)
#'@param co2_mean,cov_co2w CO2 dry mole fraction [umol/mol] and its covariance with w (\code{None}: no CO2 flux)
#'@param ch4_mean,cov_ch4w CH4 density [mg/m^3] and its covariance with w (\code{None}: no CH4 flux)
#'@param pressure air pressure [Pa]
#'@param do_SNDcorrection logical, apply SND and cross-wind correction
#'@param do_WPLcorrection logical, apply WPL correction to the CH4 density flux
#'@param A,B constants of the cross-wind correction
#'
#'@return dictionary with \code{Tair} [K], \code{Tv} [K], \code{cov_wTb} (buoyancy flux, cross-wind correction only, to be used for the Obukhov length), \code{sh} [W/m^2], \code{lh} [W/m^2], \code{evap} [kg/(m^2 s)], \code{co2_flux} [umol/(m^2 s)], \code{ch4_flux} [mg/(m^2 s)]
#'@export
#'
def calc_ec_fluxes(Ts_mean,u_mean,v_mean,cov_uw,cov_vw,cov_wTs,
                   h2o_mean=None,cov_h2ow=None,co2_mean=None,cov_co2w=None,ch4_mean=None,cov_ch4w=None,
                   pressure=101325,do_SNDcorrection=True,do_WPLcorrection=True,A=7/8,B=7/8):
    Md=Runiversal()/Rd() #molar mass of dry air [kg/mol]
    Mw=M_H2O()
    mu=Md/Mw
    do_h2o=h2o_mean is not None and cov_h2ow is not None
    if do_h2o:
        r_w=h2o_mean*1e-3 #dry mole fraction [mmol/mol] -> [mol/mol]
        cov_rw=cov_h2ow*1e-3*Mw/Md #cov(w,r) with the mass mixing ratio r [kg/kg*m/s]
    else:
        r_w=0.0 #dry air assumed
        cov_rw=None
    r=r_w*Mw/Md #mass mixing ratio [kg/kg]
    q=r/(1+r) #specific humidity [kg/kg]
    Tair=Ts2T(Ts_mean,q)
    Tv=Tair*(1+0.61*q)
    n_d=pressure/(Runiversal()*Tair)/(1+r_w) #molar density of dry air [mol/m^3]
    rho_d=n_d*Md #density of dry air [kg/m^3]
    rho_air=rho_d*(1+r) #density of moist air [kg/m^3]
    #buoyancy flux (cross-wind correction only) and sensible heat (SND corrected)
    if do_SNDcorrection:
        cov_wTb=SNDcorrection(Ts_mean,u_mean,v_mean,cov_uw,cov_vw,cov_wTs,None,A,B)
        cov_qw=cov_rw/(1+r)**2 if do_h2o else None #cov(w,q) [kg/kg*m/s]
        cov_wT=SNDcorrection(Ts_mean,u_mean,v_mean,cov_uw,cov_vw,cov_wTs,cov_qw,A,B)
    else:
        cov_wTb=cov_wTs
        cov_wT=cov_wTs
    out={"Tair":Tair,"Tv":Tv,"cov_wTb":cov_wTb,"cov_wT":cov_wT,"sh":cov2sh(cov_wT,rho_air),
         "lh":np.nan,"evap":np.nan,"co2_flux":np.nan,"ch4_flux":np.nan}
    #H2O and CO2: dry mole fractions, no WPL correction necessary
    if do_h2o:
        out["evap"]=rho_d*cov_rw #[kg/(m^2 s)]
        out["lh"]=Lv(Tair)*out["evap"] #[W/m^2]
    if co2_mean is not None and cov_co2w is not None:
        out["co2_flux"]=n_d*cov_co2w #[umol/(m^2 s)]
    #CH4: density [mg/m^3], flux [mg/(m^2 s)]
    if ch4_mean is not None and cov_ch4w is not None:
        if do_WPLcorrection:
            if not do_h2o:
                warnings.warn("No H2O data given: the WPL correction of the CH4 flux assumes dry air.")
            rho_w=rho_d*r #water vapor density [kg/m^3]
            E=out["evap"] if do_h2o else 0.0 #evaporation (already density-corrected since derived from dry mole fractions)
            cov_wrhow=E/(1+mu*r)-rho_w/Tair*cov_wT #measured cov(w,rho_w), inverse of the WPL correction of the H2O flux
            out["ch4_flux"]=WPLcorrection(Tair,r,cov_wT,rho_w,cov_wrhow,ch4_mean*1e-6,cov_ch4w*1e-6,rho_d)*1e6
        else:
            out["ch4_flux"]=cov_ch4w
    return out


#' Shifting two timeseries to match maximum cross-correlation
#'
#'@description Shifts two timeseries to match their maximum cross-correlation (can be used e.g. for lag-time correction)
#'@param var1 vector, first timeseries
#'@param var2 vector, second timeseries
#'@param maxlag maximum number of lags to be shifted (number of samples, not time), default \code{maxlag=0} (no shift)
#'@param plot logical, should the cross-correlation be plotted? default \code{plot = FALSE}
#'@return a list containing the timeseries \code{var1} and \code{var2} after shifting to the maximum cross-correlation and the lag
#'@export
#'
def shift2maxccf(var1,var2,maxlag=120,plot=False):
    var1 = np.asarray(var1, dtype=float)
    var2 = np.asarray(var2, dtype=float)
    if (len(var1) != len(var2)):
        raise ValueError("The two timeseries have different lengths.")
    notna = np.isfinite(var1) & np.isfinite(var2)
    n=len(var1)
    if notna.sum() < 2:
        raise ValueError("Need at least two paired non-missing observations.")
    #missing values are set to zero (after centering) so that the time alignment of the samples is preserved
    x_centered = np.where(notna, var1 - np.mean(var1[notna]), 0.0)
    y_centered = np.where(notna, var2 - np.mean(var2[notna]), 0.0)
    #calc ccf
    ccf_values = signal.correlate(x_centered,y_centered,mode="full",method="auto")
    lags = signal.correlation_lags(len(x_centered),len(y_centered),mode="full")
    denom = np.sqrt(np.sum(x_centered**2) * np.sum(y_centered**2))
    if denom == 0:
        ccf_values = np.full_like(ccf_values, np.nan, dtype=float)
    else:
        ccf_values = ccf_values / denom
    #find max abs ccf
    allowed = np.abs(lags) <= maxlag
    ccf_allowed = ccf_values[allowed]
    lags_allowed = lags[allowed]
    if denom == 0 or np.all(np.isnan(ccf_allowed)):
        maxcc = np.nan
        lag = 0
    else:
        max_index = np.nanargmax(np.abs(ccf_allowed))
        maxcc = ccf_allowed[max_index]
        lag = int(lags_allowed[max_index])
    #optional plot
    #if plot:
    #    import matplotlib.pyplot as plt
    #    plt.figure(figsize=(8, 4))
    #    plt.stem(lags, ccf_values, basefmt=" ")
    #    plt.scatter(lag, maxcc, color="red", s=80, zorder=3)
    #    plt.xlabel("Lag")
    #    plt.ylabel("Cross-correlation")
    #    plt.title("Cross-correlation function")
    #    plt.show()
    #    print(f"lag: {lag}; maximum cross-correlation: {maxcc}")
    #compare to maxlag
    print(
        f"time lag for maximum absolute cross-correlation: "
        f"{lag}; CCF = {maxcc:.4f}"
    )
    #if abs(lag) > maxlag:
    #    print(
    #       "Note: the calculated lag is larger than the given maximum "
    #       "lag for shifting the time series (maxlag)."
    #   )
    #   lag = int(maxlag)
    #else:
    #    print(f"time lag for maximizing cross-correlation: {lag}")
    #shift timeseries
    if lag > 0:
        var1_shifted = np.concatenate([var1, np.full(lag, np.nan)])
        var2_shifted = np.concatenate([np.full(lag, np.nan),var2])
    else:
        lag_abs = abs(lag)
        var1_shifted = np.concatenate([np.full(lag_abs, np.nan),var1[:n]])
        var2_shifted = np.concatenate([var2,np.full(lag_abs, np.nan)])
    return {
        "var1_shifted": var1_shifted,
        "var2_shifted": var2_shifted,
        "lag": lag,
        "maxlag": maxlag
    }


#' Calculates covariance and maximized covariance of two timeseries using pair-wise complete observations
#'
#'@description Calculates cov(x,y)
#'@param x timeseries 1
#'@param y timeseries 2
#'@param maxlag maximum lag for shifting the timeseries (in records), default \code{maxlag=120} (= 6 s for 20 Hz sampling frequency), optional
#'
#'@return list containing the covariance cov(x,y), the maximized covariance and the lag
#'@export
#'
def calc_cov(x,y,maxlag=120):
    mat = shift2maxccf(x,y,maxlag=maxlag)
    return {
        "cov": calc_cov_pairwise_complete(x, y),
        "cov_maximized": calc_cov_pairwise_complete(
            mat["var1_shifted"],
            mat["var2_shifted"]
        ),
        "lag": mat["lag"]
    }

