#!/usr/bin/env Rscript
# Runs the R version of the real-time eddy-covariance processing on a CSV file with the columns
# u,v,w,temp,h2o,co2,ch4 and writes the result as CSV.
# usage: Rscript run_reddy_R.R <repo_root> <input.csv> <output.csv> [do_despiking(TRUE/FALSE)]
args = commandArgs(trailingOnly=TRUE)
root = args[1]; infile = args[2]; outfile = args[3]
do_despiking = if (length(args)>=4) as.logical(args[4]) else TRUE
suppressMessages(library(pracma))
suppressMessages(library(RcppRoll))
for (f in list.files(file.path(root,"Reddy","R"),pattern="\\.[rR]$",full.names=TRUE)) {
    try(suppressWarnings(source(f)),silent=TRUE)
}
source(file.path(root,"ec-processing-real-time.R"))
d = read.csv(infile)
out = invisible(capture.output(res <- EC_processing_realtime(d$u,d$v,d$w,d$temp,d$h2o,d$co2,d$ch4,
        time_resolution=0.05,time_averaging=30,measurement_height=4.4,
        do_despiking=do_despiking,store=FALSE,pressure=101325)))
write.csv(res,outfile,row.names=FALSE)
