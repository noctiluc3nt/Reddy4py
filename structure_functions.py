import numpy as np

#' Structure functions
#'
#'@description Calculates the structure function of given timeseries and given order, S := < |ts[t+dt] - ts[t]|^order > (dt = one time step)
#'@param ts timeseries
#'@param order order of the structure function, typically order = 2, 3, 4
#'@return structure function
#'@export
#'
#'@examples
#'ts=np.random.randn(100)
#'S2_ts=calc_structure_function(ts,2)
#'
def calc_structure_function(ts,order=2):
    ts=np.asarray(ts,dtype=float)
    return(np.nanmean(np.abs(np.diff(ts))**order))
