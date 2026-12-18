#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

Calculate Daily Autocorrelation using XRCorr

Created on Thu Aug 27 09:46:58 2026

@author: gliu
"""


import sys
import time
import numpy as np
import numpy.ma as ma
import matplotlib.pyplot as plt
import xarray as xr
import sys
import tqdm
import glob 
import scipy as sp
import cartopy.crs as ccrs
import matplotlib.gridspec as gridspec
from scipy.io import loadmat
import matplotlib as mpl
import climlab
import importlib

from tqdm import tqdm

#%% Import Custom Modules
amvpath = "/home/niu4/gliu8/scripts/commons"

sys.path.append(amvpath)
from amv import proc,viz

ensopath = "/home/niu4/gliu8/scripts/ensobase"
sys.path.append(ensopath)
import utils as ut

st_all = time.time()
#%% Open view of OISST (8GB for global)

nday           = 5 # None for no smoothing, number of nday smoothed (see: smooth_daily_oisst,py)
spatial_smooth = True

st             = time.time()
ncpath = "/home/niu4/gliu8/share/OISST/mergetest/anom_detrend2_19820101-20251231/"
ncname = "oisst_day_1_sst_anom.nc"
if nday is not None:
    smooth_str = "_%idaysmoothed" % nday
    print("Load %i-day smoothed data" % nday)
    ncname = proc.addstrtoext(ncname,smooth_str)
if spatial_smooth:
    print("Calculating for case with spatial smoothing")
    spstr = "_binomsmoothspace"
    ncname = proc.addstrtoext(ncname,spstr)

dsview  = xr.open_dataset(ncpath+ncname).load()
xrname  = '__xarray_dataarray_variable__'
dsview  = dsview.convert_calendar('noleap') # Remove Leap Year
print("Loaded Data in %.2fs" % (time.time()-st))
print(dsview)

winsize  = 15
verbose  = False
calcname = "winsize%02i" % (winsize) #"#_%s_%s" % (smooth)str
if nday is not None:
    calcname = "%s%s" % (calcname,smooth_str) #proc.addstrtoext(calcname,smooth_str)
if spatial_smooth:
    calcname = "%s%s" % (calcname,spstr)#proc.addstrtoext(calcname,spstr)

outdir  = "/home/niu4/gliu8/projects/mesaclip/memory/oisst_byday/%s/" % calcname
proc.makedir(outdir)

# Indicate which DOYs to loop over
doy_all   = np.arange(1,366)
nchunk    = 5 # Number of Chunks. Set to None to loop over all doy at once...
ichunk    = 0 # Change this on each run of the script

if nchunk is not None:
    chunksize= int(len(doy_all) / nchunk) # Size of each Chunk
    doychunks = [np.arange(ii*chunksize,(ii+1)*chunksize)+1 for ii in range(nchunk)] # Doys by chunk
    doyloop   = doychunks[ichunk] 
    print("Running script for doys %i to %i" % (doyloop[0],doyloop[-1]))
else:
    doyloop   = doy_all
    print("Running for all DOYs")

#%%

#doyall  = ds.time.dt.dayofyear
nlags   = 365
lags    = np.arange(nlags+1)
days    = np.arange(1,366)
ds      = dsview.squeeze()[xrname]

years   = ds.time.dt.year
ystart  = years[0].data.item()
yend    = years[-1].data.item()

if winsize == 0:
    
    #lagcorr_alldoys = []
    for doybase in tqdm(np.arange(1,366)):
        
        base_var    = ds.sel(time=ds.time.dt.dayofyear.isin(doybase))
        
        lagcorr_day = []
        for ll in range(nlags):
            
            # Select Lag Variable
            doylag = doybase + ll
            if doylag > 365:
                doylag = doylag % 365
                year_cross = True
            else:
                year_cross = False
            lag_var  = ds.sel(time=ds.time.dt.dayofyear.isin(doylag))
            
            if year_cross:
                base_slice  = ["%04i-01-01" % (ystart), "%04i-12-31" % (yend-1)] 
                lag_slice   = ["%04i-01-01" % (ystart+1), "%04i-12-31" % (yend)] 
                
                base_var_in = base_var.sel(time=slice(*base_slice))
                lag_var_in  = lag_var.sel(time=slice(*lag_slice))
            
            else:
                base_var_in = base_var
                lag_var_in  = lag_var
            
            lag_var_in['time'] = base_var_in['time']
            
            corrout = xr.corr(base_var_in,lag_var_in,dim='time')
            lagcorr_day.append(corrout)
        
        lagcorr_day = xr.concat(lagcorr_day,dim='lag')
        
        outname = "%sdaily_acf_lagmax%i_nowindow_doy%03i.nc" % (outdir,nlags,doybase)
        if nday is not None:
            outname = proc.addstrtoext(outname,smooth_str)
        lagcorr_day.to_netcdf(outname)
else:
    print("Running script with window size")
    
    for doybase in tqdm(doyloop):
        
        
        # Construct Base Window
        st          = time.time()
        baseinfo    = proc.construct_window_doy(doybase,winsize,verbose=False)
        if verbose:   
            print("Completed base window construction in %.2fs" % (time.time()-st))
        
        lagcorr_day = []
        for ll in tqdm(range(nlags)):
            
            # Select Lag Variable
            doylag = doybase + ll
            if doylag > 365:
                doylag = doylag % 365
                year_cross = True
            else:
                year_cross = False
            
            # Construct Lag Widnow
            st          = time.time()
            laginfo        = proc.construct_window_doy(doylag,winsize,verbose=False)
            if verbose:   
                print("Completed lag window construction in %.2fs" % (time.time()-st))
            
            # Perform Indexing
            st          = time.time()
            basevar,lagvar = proc.index_year_base_lag_xr(ds,baseinfo,laginfo,ll,verbose=False)
            if verbose:   
                print("Completed lag indexing in %.2fs" % (time.time()-st))
            
            # Calcualte xrcorr
            st          = time.time()
            lagvar['time'] = basevar['time']
            corrout = xr.corr(basevar,lagvar,dim='time')
            lagcorr_day.append(corrout)
            if verbose:   
                print("Calculated Lag Correlation in %.2fs" % (time.time()-st))
        
        lagcorr_day = xr.concat(lagcorr_day,dim='lag')
        outname = "%sdaily_acf_lagmax%i_winsize%02i_doy%03i.nc" % (outdir,nlags,winsize,doybase)
        if nday is not None:
            outname = proc.addstrtoext(outname,smooth_str)
        if spatial_smooth:
            outname = proc.addstrtoext(outname,spstr)
        lagcorr_day.to_netcdf(outname)
        
        # End DOY Loop
# 
print("Completed Script in %.2fs" % (time.time()-st_all))


#%% Scrap below
# #%% Quick Test if I just use xrcorr

# doy_monstart = proc.get_doy_monstart()

# st          = time.time()
# ll      = 1

# doybase = ds.sel(time=ds.time.dt.dayofyear.isin(1))

# print("Caluclated Lag in %.2fs" % (time.time()-st))

#%% Try Construct

# dsview['dayofyear'] = dsview.time.dt.dayofyear
# constr = dsview.rolling(doy=30)

# dsview=dsview.swap_dims(dict(time='dayofyear'))
# constr = dsview.rolling(doy=30)
# dsview = dsview.assign_coords(dict(doy=dsview.time.dt.dayofyear))


# dsgroup = dsview.groupby(['time.dayofyear','time.year'])
