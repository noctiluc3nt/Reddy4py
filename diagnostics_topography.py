import numpy as np

from .constants import *
from .model_utils import calc_distance
from .diagnostics_turbulence import ustar2z0 #(defined in diagnostics_topography.R in the R version)


#' Calculates the slope-based direction-dependent terrain parameter Sx that indicates the degree of shelter or exposure of a point of interest from a given digital elevation model, according to Winstral and Marks, 2002
#'
#'@description Calculates the slope-based direction-dependent terrain parameter Sx from a digital elevation model
#'@param xi x-coordinate of point of interest
#'@param yi y-coordinate of point of interest
#'@param elevi elevation of point of interest
#'@param x x-coordinates (2-dimensional field)
#'@param y y-coordinates (2-dimensional field)
#'@param elev elevations (2-dimensional field)
#'@param wd wind direction [deg] (meteorological convention: direction the wind is coming from, clockwise from north)
#'@param dmax maximum fetch distance considered (same unit as x, y in cartesian mode, [m] in lonlat mode)
#'@param mode either \code{mode="cartesian"} (default) or \code{mode="lonlat"} depending on whether (x, y) are in cartesian coordinates or representing longitude, latitude
#'@param dwd half-width of the upwind sector [deg] around \code{wd} in which grid points are considered, default \code{dwd=15}
#'
#'@return Sx (with Sx>0 indicating shelter and Sx<0 exposure; NaN if no grid point lies in the upwind sector)
#'@export
#'
def calc_Sx(xi,yi,elevi,x,y,elev,wd,dmax=1000,mode="cartesian",dwd=15):
    x=np.asarray(x,dtype=float)
    y=np.asarray(y,dtype=float)
    elev=np.asarray(elev,dtype=float)
    if mode=="cartesian":
        angles=(np.arctan2(x-xi,y-yi)*180/np.pi)%360 #compass bearing from the point of interest to the grid points (north = 0, clockwise)
        dists=np.sqrt((x-xi)**2+(y-yi)**2)
    elif mode=="lonlat":
        dists=calc_distance(x,y,xi,yi)
        dlon=(x-xi)*np.pi/180
        lat1=yi*np.pi/180
        lat2=y*np.pi/180
        angles=(np.arctan2(np.sin(dlon)*np.cos(lat2),np.cos(lat1)*np.sin(lat2)-np.sin(lat1)*np.cos(lat2)*np.cos(dlon))*180/np.pi)%360 #initial great-circle bearing
    else:
        raise ValueError("The mode has to be either cartesian or lonlat.")
    #upwind sector around wd (angular difference wrapped to [-180,180]), excluding the point itself
    cond=(dists<dmax)&(dists>0)&(np.abs(((angles-wd+180)%360)-180)<=dwd)
    vals=np.arctan2(elev[cond]-elevi,dists[cond])
    if np.all(np.isnan(vals)):
        return(np.nan)
    return(np.nanmax(vals))


#' Calculates the topographic position index TPI
#'
#'@description Calculates the topographic position index TPI (direction-independent)
#'@param xi x-coordinate of point of interest
#'@param yi y-coordinate of point of interest
#'@param elevi elevation of point of interest
#'@param x x-coordinates (2-dimensional field)
#'@param y y-coordinates (2-dimensional field)
#'@param elev elevations (2-dimensional field)
#'@param dmax maximum fetch distance considered (same unit as x, y in cartesian mode, [m] in lonlat mode)
#'@param mode either \code{mode="cartesian"} (default) or \code{mode="lonlat"} depending on whether (x, y) are in cartesian coordinates or representing longitude, latitude
#'
#'@return TPI (with TPI>0 indicating exposure and TPI<0 shelter, i.e. elevation lower than average)
#'@export
#'
def calc_TPI(xi,yi,elevi,x,y,elev,dmax=1000,mode="cartesian"):
    x=np.asarray(x,dtype=float)
    y=np.asarray(y,dtype=float)
    elev=np.asarray(elev,dtype=float)
    if mode=="cartesian":
        dists=np.sqrt((x-xi)**2+(y-yi)**2)
    elif mode=="lonlat":
        dists=calc_distance(x,y,xi,yi)
    else:
        raise ValueError("The mode has to be either cartesian or lonlat.")
    cond=(dists<dmax)
    return(elevi-np.nanmean(elev[cond]))


#' Calculates the 'deviation from mean elevation' (DEV)
#'
#'@description Calculates the 'deviation from mean elevation' (DEV) (direction-independent) as TPI/SD (normalized)
#'@param xi x-coordinate of point of interest
#'@param yi y-coordinate of point of interest
#'@param elevi elevation of point of interest
#'@param x x-coordinates (2-dimensional field)
#'@param y y-coordinates (2-dimensional field)
#'@param elev elevations (2-dimensional field)
#'@param dmax maximum fetch distance considered (same unit as x, y in cartesian mode, [m] in lonlat mode)
#'@param mode either \code{mode="cartesian"} (default) or \code{mode="lonlat"} depending on whether (x, y) are in cartesian coordinates or representing longitude, latitude
#'
#'@return DEV (with DEV>0 indicating exposure and DEV<0 shelter, i.e. elevation lower than average)
#'@export
#'
def calc_DEV(xi,yi,elevi,x,y,elev,dmax=1000,mode="cartesian"):
    x=np.asarray(x,dtype=float)
    y=np.asarray(y,dtype=float)
    elev=np.asarray(elev,dtype=float)
    TPI=calc_TPI(xi,yi,elevi,x,y,elev,dmax=dmax,mode=mode)
    if mode=="cartesian":
        dists=np.sqrt((x-xi)**2+(y-yi)**2)
    else:
        dists=calc_distance(x,y,xi,yi)
    cond=(dists<dmax)
    SD=np.nanstd(elev[cond],ddof=1)
    return(TPI/SD)
