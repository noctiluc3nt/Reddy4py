import numpy as np

from .constants import *

#' deaccumulation
#'
#'@description hourly deaccumulation, e.g. for fluxes from model output (the first time step is not deaccumulated, only multiplied by \code{factor})
#'@param dat array with dimension time (1d) or (x, y, time) (3d, time is the last axis)
#'@param factor factor for unit and sign conversion, default: \code{factor = -1/3600} for converting hour to seconds and adapting the sign convention
#'@return array hourly deaccumulated (same dimension as input)
#'@export
#'
def deaccumulate1h(dat,factor=-1/3600):
    dat=np.asarray(dat,dtype=float)
    out=dat.copy()
    #deaccumulate hourly (along the last axis = time)
    out[...,1:]=dat[...,1:]-dat[...,:-1]
    return(out*factor) #time unit conversion


################ coordinates #################################
#' Converts hybrid (terrain-following) sigma levels to physical heights
#'
#'@description Converts hybrid (terrain-following) sigma levels to physical heights
#'@param hybrid scalar or vector, hybrid sigma levels
#'@param Tv mean virtual temperature of the layer [K], default \code{Tv=273.15}
#'@return hybrid levels converted to physical height [m]
#'@export
#'
#'@examples
#'sigma2height(0.1)
#'sigma2height(0.1,288)
#'
def sigma2height(hybrid,Tv=273.15):
    return(-Rd()*Tv/g()*np.log(hybrid))


#' Converts height to pressure
#'
#'@description Converts physical height to pressure based on given surface pressure and temperature (inverse of \code{pres2height})
#'@param height height/elevation [m]
#'@param pres0 surface pressure [Pa], default \code{pres0=101325}
#'@param temp0 reference temperature [K], default \code{temp0=288.15}
#'@return pressure [Pa] (at the given height levels)
#'@export
#'
#'@examples
#'height2pres([10,100,1000],pres0=99900)
#'
def height2pres(height,pres0=101325,temp0=288.15):
    height=np.asarray(height,dtype=float)
    return(pres0*(1-height*0.0065/temp0)**5.255)


###################### derivatives ###########################

#' df_dx
#'
#'@description Calculates x-derivative for equidistant grid (one-sided differences at the boundaries, centered differences in the interior)
#'@param fld input field with dimension (x,y)
#'@param xres resolution in x-direction
#'@return x-derivative of fld (same dimensions)
#'@export
#'
#'@examples
#'field=np.random.randn(4,4)
#'df_dx(field,10)
#'
def df_dx(fld,xres=1):
    fld=np.asarray(fld,dtype=float)
    nx=fld.shape[0]
    out=np.full(fld.shape,np.nan)
    out[0,:]=(fld[1,:]-fld[0,:])/xres #left boundary
    out[nx-1,:]=(fld[nx-1,:]-fld[nx-2,:])/xres #right boundary
    out[1:nx-1,:]=(fld[2:,:]-fld[:nx-2,:])/(2*xres) #interior
    return(out)


#' df_dy
#'
#'@description Calculates y-derivative for equidistant grid (one-sided differences at the boundaries, centered differences in the interior)
#'@param fld input field with dimension (x,y)
#'@param yres resolution in y-direction
#'@return y-derivative of fld (same dimensions)
#'@export
#'
#'@examples
#'field=np.random.randn(4,4)
#'df_dy(field,10)
#'
def df_dy(fld,yres=1):
    fld=np.asarray(fld,dtype=float)
    ny=fld.shape[1]
    out=np.full(fld.shape,np.nan)
    out[:,0]=(fld[:,1]-fld[:,0])/yres #lower boundary
    out[:,ny-1]=(fld[:,ny-1]-fld[:,ny-2])/yres #upper boundary
    out[:,1:ny-1]=(fld[:,2:]-fld[:,:ny-2])/(2*yres) #interior
    return(out)


#################### distance ######################################
#' Calculates distance between two points on a sphere given in (lon, lat)-coordinates
#'
#'@description Calculates distance between two (lon, lat)-points on a sphere (haversine formula, sphere radius \code{R_earth()}, i.e. the equatorial radius)
#'@param lon1 longitude location 1 [deg]
#'@param lat1 latitude location 1 [deg]
#'@param lon2 longitude location 2 [deg]
#'@param lat2 latitude location 2 [deg]
#'@return distance between two points [m]
#'@export
#'
#'@examples
#'calc_distance(8,60,8,61)
#'
def calc_distance(lon1,lat1,lon2,lat2):
    lon1=np.asarray(lon1,dtype=float)*np.pi/180
    lat1=np.asarray(lat1,dtype=float)*np.pi/180
    lon2=np.asarray(lon2,dtype=float)*np.pi/180
    lat2=np.asarray(lat2,dtype=float)*np.pi/180
    dlon=lon2-lon1
    dlat=lat2-lat1
    h1=np.sin(dlat/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin(dlon/2)**2
    h2=2*np.arctan2(np.sqrt(h1),np.sqrt(1-h1))
    return(R_earth()*h2)


#' Find closest grid point
#'
#'@description Finds the closest grid point from a given point (lon_loc, lat_loc) to a given grid (lons,lats) (Euclidean distance in degrees, as in R)
#'@param lons longitudes of a grid (vector or matrix) [deg]
#'@param lats latitudes of a grid (vector or matrix) [deg]
#'@param lon_loc longitude of the location [deg]
#'@param lat_loc latitude of the location [deg]
#'@return 0-based array index of lons, lats that represents the closest grid point to lon_loc, lat_loc: for vectors an array of indices, for matrices an array of shape (k, ndim) (k>1 in case of ties)
#'@export
#'
def find_closest_grid_point(lons,lats,lon_loc,lat_loc):
    lons=np.asarray(lons,dtype=float)
    lats=np.asarray(lats,dtype=float)
    dist=np.sqrt((lons-lon_loc)**2+(lats-lat_loc)**2)
    ind=np.argwhere(dist==np.nanmin(dist))
    if dist.ndim==1:
        ind=ind[:,0]
    return(ind)
