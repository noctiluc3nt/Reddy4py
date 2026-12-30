import numpy as np
from scipy.optimize import curve_fit

from .constants import *


def _fit_result(func,p,cov,names,x,y,args):
    #collect the nls-like fit information
    stderr=np.sqrt(np.diag(cov))
    res=y-func(*args,*p)
    return {"params":dict(zip(names,p)),"stderr":dict(zip(names,stderr)),"covariance":cov,
            "residuals":res,"sigma":np.sqrt(np.sum(res**2)/(len(y)-len(p))),
            "predict":lambda *xnew: func(*xnew,*p)}


#' Fit Arrhenius-type temperature-respiration model
#'
#'@description Fit Arrhenius-type temperature-respiration model, e.g. applied to fit for nighttime (when Reco = NEE) and use this further to estimate GPP
#'@param Reco ecosystem respiration [mu mol CO2/(m^2 s)] (during nighttime: Reco = NEE, CO2-flux), timeseries
#'@param temp temperature [K], timeseries corresponding to Reco
#'@param Tref reference temperature [K], default \code{Tref=283.15}
#'
#'@return dict with the non-linear least squares fit (scipy \code{curve_fit}) of \code{R0} [mu mol CO2/(m^2 s)] and \code{activation_energy} [J/mol] for the model R0*exp(-E/Runiversal*(1/temp-1/Tref)): \code{params}, \code{stderr}, \code{covariance}, \code{residuals}, \code{sigma} (residual standard error) and the function \code{predict(temp)}
#'@export
#'
def fit_respiration_temperature_relation(Reco,temp,Tref=283.15):
    Reco=np.asarray(Reco,dtype=float)
    temp=np.asarray(temp,dtype=float)
    if len(Reco)!=len(temp):
        raise ValueError("The timeseries of Reco and temp have to be of the same length.")
    ok=~np.isnan(Reco)&~np.isnan(temp)
    Reco=Reco[ok]
    temp=temp[ok]
    Reco0=np.median(Reco)
    def model(temp,R0,activation_energy):
        return(R0*np.exp(-activation_energy/Runiversal()*(1/temp-1/Tref)))
    p,cov=curve_fit(model,temp,Reco,p0=[Reco0,60000.0],maxfev=10000)
    return(_fit_result(model,p,cov,["R0","activation_energy"],temp,Reco,(temp,)))


#' Fit light-response curve
#'
#'@description Fit light-response curve (rectangular-hyperbola) of NEE based on PAR (for daytime conditions)
#'@param NEE net ecosystem exchange [mu mol CO2/(m^2 s)] (during daytime), timeseries
#'@param PAR PAR (or shortwave incoming radiation) [mu mol photons/(m^2 s)], timeseries corresponding to NEE
#'
#'@return dict with the non-linear least squares fit (scipy \code{curve_fit}) of \code{Reco}, \code{alpha}, \code{Amax} for the model NEE = Reco-(alpha*PAR*Amax)/(alpha*PAR+Amax): \code{params}, \code{stderr}, \code{covariance}, \code{residuals}, \code{sigma} (residual standard error) and the function \code{predict(PAR)}
#'@export
#'
def fit_light_response_curve(NEE,PAR):
    NEE=np.asarray(NEE,dtype=float)
    PAR=np.asarray(PAR,dtype=float)
    if len(NEE)!=len(PAR):
        raise ValueError("The timeseries of NEE and PAR have to be of the same length.")
    ok=~np.isnan(NEE)&~np.isnan(PAR)
    NEE=NEE[ok]
    PAR=PAR[ok]
    Reco0=np.median(NEE)
    alpha0=0.01
    Amax0=abs(np.min(NEE))
    def model(PAR,Reco,alpha,Amax):
        return(Reco-(alpha*PAR*Amax)/(alpha*PAR+Amax))
    p,cov=curve_fit(model,PAR,NEE,p0=[Reco0,alpha0,Amax0],maxfev=10000)
    return(_fit_result(model,p,cov,["Reco","alpha","Amax"],PAR,NEE,(PAR,)))
