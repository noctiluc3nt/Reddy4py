### parameterizations of turbulence ###
import numpy as np
import pandas as pd
import warnings

from .constants import *
from .diagnostics_turbulence import *


# helpers: R's ifelse() equivalent, evaluated without warnings for the unused branch
def _ifelse(cond, yes, no):
	cond = np.asarray(cond)
	out = np.where(cond, yes, no)
	return(float(out) if out.ndim == 0 else out)


def _asfloat(x):
	return(np.asarray(x, dtype=float))


### scaling functions used for flux-variance relations ###

#' Scaling function for horizontal windspeed Phi_u
#'
#'@description scaling function Phi_u 
#'@param zeta stability parameter [-]
#'@param method defining from which paper the scaling function should be used, default \code{method="PD1984"} for Panofsky and Dutton, 1984
#'
#'@return Phi_u
#'@export
#'
def scale_phiu(zeta,method="PD1984"):
	zeta = _asfloat(zeta)
	if method == "PD1984":
		with np.errstate(all="ignore"):
			return(_ifelse(zeta<=0,2.55*(1-3*zeta)**(1/3),2.55*(1+3*zeta)**(1/3)))


#' Scaling function for vertical windspeed Phi_w
#'
#'@description scaling function Phi_w
#'@param zeta stability parameter [-]
#'@param method defining from which paper the scaling function should be used, default \code{method="PD1984"} for Panofsky and Dutton, 1984
#'
#'@return Phi_w
#'@export
#'
def scale_phiw(zeta,method="PD1984"):
	zeta = _asfloat(zeta)
	if method == "PD1984":
		with np.errstate(all="ignore"):
			return(_ifelse(zeta<=0,1.25*(1-3*zeta)**(1/3),1.25*(1+3*zeta)**(1/3)))


#' Scaling function for temperature Phi_T
#'
#'@description scaling function Phi_T
#'@param zeta stability parameter [-]
#'@param method defining from which paper the scaling function should be used, default \code{method="SC2018"} for Stiperski and Calaf, 2018, other options \code{method="K1994"} for Katul, 1994 and \code{method="W1971"}
#'
#'@return Phi_T
#'@export
#'
def scale_phiT(zeta,method="SC2018"):
	zeta = _asfloat(zeta)
	with np.errstate(all="ignore"):
		if method == "K1994":
			return(_ifelse(zeta<=0,0.95*(-zeta)**(-1/3),0.95*(zeta)**(-1/3)))
		elif method == "SC2018":
			return(_ifelse(zeta<=0,0.99*(0.067-zeta)**(-1/3),1.76+0.15*(zeta)**(-1)))
		elif method == "W1971":
			return(_ifelse(zeta<=0,0.99*(2.5-zeta)**(-1/3),1.76+0.15*(zeta)**(-1)))


#' Scaling function for passive scalar concentrations Phi_C
#'
#'@description scaling function Phi_C
#'@param zeta stability parameter [-]
#'@param C scaling constants used in K1994 stability correction function: C * abs(zeta)^(-1/3), default \code{C=0.95}
#'@param method defining from which paper the scaling function should be used, default \code{method="K1994"}
#'
#'@return Phi_C
#'@export
#'
def scale_phic(zeta,C=0.95,method="K1994"):
	zeta = _asfloat(zeta)
	with np.errstate(all="ignore"):
		if method == "":
			return(_ifelse(zeta<=0,(1-16*zeta)**(-1/3),1+5*zeta))
		elif method == "K1994":
			out = C*np.abs(zeta)**(-1/3)
			return(float(out) if out.ndim == 0 else out)


### Scaling functions for flux-profile relations ###

#' Scaling function for momentum Phi_m
#'
#'@description scaling function Phi_m
#'@param zeta stability parameter [-]
#'@param method defining from which paper the scaling function should be used, default \code{method="ecmwf"} for the ones used in ECMWF-IFS, other options: \code{method="B1971"} for Businger et al., 1971, and \code{DH1970} for Dyer and Hicks, 1970
#'
#'@return Phi_m
#'@export
#'
#'@examples
#'scale_phim(-1)
#'scale_phim(1,method="B1971")
#'
def scale_phim(zeta,method="ecmwf"):
	zeta = _asfloat(zeta)
	with np.errstate(all="ignore"):
		if method == "ecmwf" or method == "DH1970":
			return(_ifelse(zeta<0,(1-16*zeta)**(-1/4),1+5*zeta))
		if method == "B1971":
			return(_ifelse(zeta<0,(1-15*zeta)**(-1/4),1+4.7*zeta))


#' Scaling function for heat Phi_h
#'
#'@description scaling function Phi_h
#'@param zeta stability parameter [-]
#'@param method defining from which paper the scaling function should be used, default \code{method="ecmwf"} for the ones used in ECMWF-IFS, other options: \code{method="B1971"} for Businger et al., 1971, and \code{DH1970} for Dyer and Hicks, 1970
#'
#'@return Phi_h
#'@export
#'
#'@examples
#'scale_phih(-1)
#'scale_phih(1,method="B1971")
#'
def scale_phih(zeta,method="ecmwf"):
	zeta = _asfloat(zeta)
	with np.errstate(all="ignore"):
		if method == "ecmwf":
			return(_ifelse(zeta<=0,(1-16*zeta)**(-1/2),(1+4*zeta)**2))
		if method == "DH1970":
			return(_ifelse(zeta<=0,(1-16*zeta)**(-1/2),1+5*zeta))
		if method == "B1971":
			return(_ifelse(zeta<=0,0.74*(1-9*zeta)**(-1/2),0.74+4.7*zeta))


### calculate scaling parameters for flux-profile relations ###

#' Calculates Phi_m
#'
#'@description calculates scaling function Phi_m (for momentum)
#'@param U1 wind speed at the lower level [m/s]
#'@param U2 wind speed at the upper level [m/s]
#'@param ustar friction velocity [m/s]
#'@param zm measurement/scaling height [m]
#'@param dz height difference of the two measurements [m]
#'
#'@return Phi_m
#'@export
#'
def calc_phim(U1,U2,ustar,zm,dz):
	dUbar_dz=(_asfloat(U2)-_asfloat(U1))/dz
	with np.errstate(all="ignore"):
		phi=karman()*zm*np.abs(dUbar_dz)/ustar
	return(phi)


#' Calculates Phi_h
#'
#'@description calculate scaling function Phi_h (for heat)
#'@param T1 temperature at the lower level [K]
#'@param T2 temperature at the upper level [K]
#'@param cov_wT covariance cov(w,T) [K m/s]
#'@param ustar friction velocity [m/s]
#'@param zm measurement/scaling height [m]
#'@param dz height difference of the two measurements [m]
#'
#'@return Phi_h
#'@export
#'
def calc_phih(T1,T2,cov_wT,ustar,zm,dz):
	tstar=-calc_xstar(cov_wT,ustar)
	dTbar_dz=(_asfloat(T2)-_asfloat(T1))/dz
	with np.errstate(all="ignore"):
		phi=karman()*zm*dTbar_dz/tstar #no abs(): the sign of the gradient is needed (Phi_h<0 would indicate inconsistent flux and gradient)
	return(phi)


#' Calculates xstar (denominator for general flux-variance relation)
#'
#'@description calculates xstar = x/ustar (for general flux-variance relation)
#'@param x variable that should be scaled
#'@param ustar friction velocity [m/s]
#'
#'@return xstar = x/ustar
#'@export
#'
def calc_xstar(x,ustar):
	with np.errstate(all="ignore"):
		return(_asfloat(x)/_asfloat(ustar))


#' Calculates Phi_x (general flux-variance relation)
#'
#'@description calculates Phi_x = sigma_x/xstar (for general flux-variance relation)
#'@param x_sd standard deviation of x
#'@param x variable that should be scaled, e.g. vertical flux of x with x = T or x = q
#'@param ustar friction velocity [m/s]
#'
#'@return Phi_x = sigma_x/xstar
#'@export
#'
def calc_phix(x_sd,x,ustar):
	xstar=calc_xstar(x,ustar)
	with np.errstate(all="ignore"):
		return(_asfloat(x_sd)/xstar)


#' Stability correction function for momentum (FM), used for calculating momentum diffusivity
#'
#'@description stability correction function FM -- so far for stable conditions only (Ri > 0)
#'@param Ri bulk Richardson number [-]
#'@param method defining from which paper the stability correction function should be used, default \code{method="LTG"} for the ones used in HARMONIE-AROME, other options: \code{method="L1979"} for Louis, 1979, \code{method="LTGrevised"} for Viterbo et al, 1999, \code{method="UKMO"} for UK MetOffice, \code{method="G1988"} (or \code{"BD"}) for Geleyn, 1988 / Businger-Dyer (1/(1+5 zeta)) and \code{method="D1991"} for Duynkerke, 1991; the G1988/D1991 variants convert Ri to zeta with \code{Ri2zeta()} and are only valid for Ri < 0.2
#'
#'@return FM, or \code{None} with a warning if the method is not available
#'@export
#'
#'@examples
#'calc_FM(0.1)
#'calc_FM(0.1,method="L1979")
#'calc_FM(0.1,method="UKMO")
#'
def calc_FM(Ri,method="LTG"):
	Ri = _asfloat(Ri)
	with np.errstate(all="ignore"):
		if method == "L1979" or method == "Louis1979":
			#Louis, 1979
			out = 1/(1+4.7*Ri)**2
		elif method in ("LTG","LTG1982","AROME","arome"):
			#LTG / HARMONIE-AROME
			out = 1/(1+10*Ri/(np.sqrt(1+5*Ri)))
		elif method == "LTGrevised":
			#LTG revised / Viterbo, 1999 / ECMWF until 2007
			out = 1/(1+10*Ri/(np.sqrt(1+Ri)))
		elif method == "UKMO":
			#UKMO (from Cuxart et al, 2006)
			out = 1/(1+10*Ri)
		elif method in ("G1988","Geleyn1988","BD"):
			#Geleyn, 1988 / Businger-Dyer relation
			zeta=Ri2zeta(Ri)
			out = 1/(1+5*zeta)
		elif method in ("D1991","Duynkerke1991"):
			#Duynkerke, 1991 -- uses orignally local stability parameter
			zeta=Ri2zeta(Ri)
			out = 1/(1+5*zeta*(1+5/0.8*zeta)**(0.2))
		else:
			warnings.warn("The chosen method to calculate FM is not available.")
			return(None)
	return(float(out) if np.ndim(out) == 0 else out)


#' Stability correction function for heat (FH), used for calculating heat diffusivity
#'
#'@description stability correction function FH -- so far for stable conditions only (Ri > 0)
#'@param Ri bulk Richardson number [-]
#'@param method defining from which paper the stability correction function should be used, default \code{method="LTG"} for the ones used in HARMONIE-AROME, other options: \code{method="L1979"} for Louis, 1979, \code{method="LTGrevised"} for Viterbo et al, 1999, \code{method="UKMO"} for UK MetOffice, \code{method="G1988"} (or \code{"BD"}) for Geleyn, 1988 / Businger-Dyer (1/(1+5 zeta)) and \code{method="D1991"} for Duynkerke, 1991; the G1988/D1991 variants convert Ri to zeta with \code{Ri2zeta()} and are only valid for Ri < 0.2
#'
#'@return FH, or \code{None} with a warning if the method is not available
#'@export
#'
#'@examples
#'calc_FH(0.1)
#'calc_FH(0.1,method="L1979")
#'calc_FH(0.1,method="UKMO")
#'
def calc_FH(Ri,method="LTG"):
	Ri = _asfloat(Ri)
	with np.errstate(all="ignore"):
		if method == "L1979" or method == "Louis1979":
			#Louis, 1979
			out = 1/(1+4.7*Ri)**2
		elif method in ("LTG","LTG1982","AROME","arome"):
			#LTG / HARMONIE-AROME
			out = 1/(1+15*Ri*(np.sqrt(1+5*Ri)))
		elif method == "LTGrevised":
			#LTG revised / Viterbo, 1999 / ECMWF until 2007
			out = 1/(1+10*Ri*(np.sqrt(1+Ri)))
		elif method == "UKMO":
			#UKMO (from Cuxart et al, 2006)
			out = 1/(1+10*Ri)
		elif method in ("G1988","Geleyn1988","BD"):
			#Geleyn, 1988 / Businger-Dyer relation
			zeta=Ri2zeta(Ri)
			out = 1/(1+5*zeta)
		elif method in ("D1991","Duynkerke1991"):
			#Duynkerke, 1991 -- uses orignally local stability parameter
			zeta=Ri2zeta(Ri)
			out = 1/(1+5*zeta*(1+5/0.8*zeta)**(0.2))
		else:
			warnings.warn("The chosen method to calculate FH is not available.")
			return(None)
	return(float(out) if np.ndim(out) == 0 else out)


#' Diffusivity of momentum
#'
#'@description calculates momentum diffusivity
#'@param Ri bulk Richardson number [-]
#'@param z measurement height [m]
#'@param z0 roughness length for momentum [m] 
#'@param method defining from which paper the stability correction function should be used, details see function \code{calc_FM}
#'
#'@return CM, momentum diffusivity coefficient
#'@export
#'
#'@examples
#'calc_CM(0.1)
#'
def calc_CM(Ri,z=10,z0=0.001,method="LTG"):
	CN=(karman()/np.log(z/z0)) #diffusivity under neutral conditions
	FM=calc_FM(Ri,method=method)
	if FM is None:
		return(None)
	return(FM*CN)


#' Diffusivity of heat
#'
#'@description calculates heat diffusivity
#'@param Ri bulk Richardson number [-]
#'@param z measurement height [m]
#'@param z0 roughness length for momentum [m] 
#'@param z0H roughness length for heat [m], default \code{z0H=None} for using z0H = z0/10 (as in HARMONIE-AROME)
#'@param method defining from which paper the stability correction function should be used, details see function \code{calc_FH}
#'
#'@return CH, diffusivity coefficient of heat
#'@export
#'
#'@examples
#'calc_CH(0.1)
#'
def calc_CH(Ri,z=10,z0=0.001,z0H=None,method="LTG"):
	if z0H is None:
		z0H=z0/10 #z0H used instead of z0 for the calculation
	CN=(karman()/np.log(z/z0H)) #diffusivity under neutral conditions
	FH=calc_FH(Ri,method=method)
	if FH is None:
		return(None)
	return(FH*CN)


#' Wind profile from Monin-Obukhov similarity theory
#'
#'@description Calculates vertical profile of horizontal wind speed following Monin-Obukhov similarity theory
#'@param zs scalar or vector, heights [m] at which the horizontal wind speed should be calculated 
#'@param ustar friction velocity [m/s]
#'@param z0 surface roughness length [m], default \code{z0=0.0001} (note: it could be an option to calculate z0 from ustar with \code{ustar2z0()})
#'@param d displacement height [m], optional, default \code{d=0} (i.e. no displacement)
#'@param zeta stability parameter [-] to correct for stability effects, default \code{zeta=0} (i.e. no stability correction, resulting in classical logarithmic wind profile)
#'
#'@return data frame containing the requested heights \code{zs} and the calculated wind speed [m/s] there
#'@export
#'
#'@examples
#'zs=np.arange(1,101)
#'ustar=0.2
#'u_neutral=calc_windprofile(zs,ustar)
#'u_unstable=calc_windprofile(zs,ustar,zeta=-0.2)
#'u_stable=calc_windprofile(zs,ustar,zeta=0.2)
#'
def calc_windprofile(zs,ustar,z0=0.0001,d=0,zeta=0):
	zs=np.atleast_1d(_asfloat(zs))
	Psi=-5.3*zeta #integral form of Phim following BD relation
	with np.errstate(all="ignore"):
		uz=ustar/karman()*(np.log((zs-d)/z0)-Psi)
	return(pd.DataFrame({"height":zs,"windspeed":uz}))


#' Temperature profile from Monin-Obukhov similarity theory
#'
#'@description Calculates vertical profile of temperature following Monin-Obukhov similarity theory
#'@param zs scalar or vector, heights [m] at which the temperature should be calculated 
#'@param Tstar temperature scale [K], e.g. \code{Tstar = -cov_wT/ustar}
#'@param z0H surface roughness length for heat [m], default \code{z0H=0.0001}
#'@param d displacement height [m], optional, default \code{d=0} (i.e. no displacement)
#'@param zeta stability parameter [-] to correct for stability effects, default \code{zeta=0} (i.e. no stability correction, resulting in a logarithmic temperature profile)
#'@param T0 reference temperature [K], default \code{T0=273.15}
#'
#'@return data frame containing the requested heights \code{zs} and the calculated temperature [K] there
#'@export
#'
#'@examples
#'zs=np.arange(1,101)
#'Tstar=0.2
#'T_neutral=calc_tempprofile(zs,Tstar)
#'T_unstable=calc_tempprofile(zs,Tstar,zeta=-0.2)
#'T_stable=calc_tempprofile(zs,Tstar,zeta=0.2)
#'
def calc_tempprofile(zs,Tstar,z0H=0.0001,d=0,zeta=0,T0=273.15):
	zs=np.atleast_1d(_asfloat(zs))
	Psi=-8/0.95*zeta #integral form of Phih following BD relation
	with np.errstate(all="ignore"):
		Tz=T0+Tstar/karman()*(np.log((zs-d)/z0H)-Psi)
	return(pd.DataFrame({"height":zs,"temperature":Tz}))


#' Calculates T2m diagnostic from surface temperature and temperature at first model level using the Geleyn, 1988 interpolation (used in HARMONIE-AROME)
#'
#'@description Calculates T2m diagnostic from surface temperature and temperature at first model level using the Geleyn, 1988 interpolation (used in HARMONIE-AROME)
#'@param z height [m] to be interpolated at, for T2m \code{z=2} (2 m)
#'@param za height of first atmospheric model level [m] (or measurement height when applied to observations)
#'@param Ta temperature [K] at za
#'@param Ts surface temperature [K]
#'@param Ri Richardson number [-]
#'@param z0 roughness length for momentum [m]
#'@param z0H roughness length for heat [m], default \code{z0H=None} for using z0H = z0/10 (as in HARMONIE-AROME)
#'@param method method used to calculate stability correction functions FM and FH, default \code{method="LTG"}
#'
#'@return interpolated temperature at z (e.g. T2m for z = 2 m)
#'@export
#'
#'@examples
#'T2m=calc_T2m_diagnostic(2,12,288,285,0.1,0.001)
#'
def calc_T2m_diagnostic(z=2,za=10,Ta=None,Ts=None,Ri=None,z0=None,z0H=None,method="LTG"):
	if z0H is None and z0 is not None:
		z0H=z0/10
	kappa=0.4
	Ta=_asfloat(Ta); Ts=_asfloat(Ts)
	with np.errstate(all="ignore"):
		CN=(kappa/(np.log((za+z0)/z0)))**2
		CD=CN*calc_FM(Ri,method=method)
		CH=CN*calc_FH(Ri,method=method)
		bN=kappa/np.sqrt(CN)
		bH=kappa*np.sqrt(CD)/CH
		si=1/bH*(np.log(1+z/za*(np.exp(bN)-1)) - z/za*(bN-bH))
		Tz=Ts+si*(Ta-Ts)
	return(float(Tz) if np.ndim(Tz) == 0 else Tz)


#' Converts stability parameter zeta to Richardson number Ri using Businger-Dyer relations
#'
#'@description converts zeta to Ri using Businger-Dyer relations
#'@param zeta stability parameter [-]
#'
#'@return Richardson number [-]
#'@export
#'
#'@examples
#'Ri_transformed=zeta2Ri(0.1)
#'
def zeta2Ri(zeta):
	zeta = _asfloat(zeta)
	zn=np.minimum(zeta,0) #avoids NaN warnings in the branch that is not used
	zp=np.maximum(zeta,0)
	with np.errstate(all="ignore"):
		return(_ifelse(zeta<=0,0.74*zeta*np.sqrt(1-15*zn)/np.sqrt(1-9*zn),zeta*(0.74+4.7*zp)/(1+4.7*zp)**2)) #unstable: Phi_h/Phi_m^2 * zeta; stable (B1971): analogous with Phi_h = 0.74+4.7*zeta, Phi_m = 1+4.7*zeta


#' Converts Richardson number Ri to stability parameter zeta using the relation from Holtslag et al, 2014
#'
#'@description converts Ri to zeta using the relation from Holtslag et al, 2014
#'@param Ri Richardson number [-] (bulk or gradient, see argument \code{gradient_method}) 
#'@param gradient_method method to calculate vertical gradient, either \code{gradient_method="bulk"} for surface to atmosphere or \code{gradient_method="gradient"} for two atmospheric levels
#'
#'@return stability parameter zeta [-]
#'@export
#'
#'@examples
#'zeta_transformed=Ri2zeta(0.1)
#'
def Ri2zeta(Ri,gradient_method="bulk"):
	Ri = _asfloat(Ri)
	with np.errstate(all="ignore"):
		if gradient_method == "bulk":
			return(_ifelse(Ri<0,10*Ri,10*Ri/(1-5*Ri)))
		elif gradient_method == "gradient" or gradient_method == "grad":
			return(_ifelse(Ri<0,Ri,Ri/(1-5*Ri)))
		else:
			warnings.warn("The chosen calculation method for the gradients is not available.")
			return(None)


########################################################
#' Transform time (difference) to space (difference) using Taylor hypothesis
#'
#'@description Transform time difference to space difference using Taylor hypothesis
#'@param dt time (difference) [s]
#'@param ws wind speed [m/s]
#'
#'@return space (difference) dx [m]
#'@export
#'
#'@examples
#'dx=dt2dx_taylor(0.1,3)
#'
def dt2dx_taylor(dt,ws):
	return(dt*ws)
