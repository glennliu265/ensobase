#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

Lo-res version of postprocess_extreme_events because I keep disconnecting

----

Postprocess Identified Extreme Events for a given [procname]
Copied from visualize_oisst_mhw_events.ipynb

Created on Fri Oct  2 11:34:24 2026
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

import xskillscore as xs

#%% Helper Functions

def get_nclist(ncsearch):
    nclist = glob.glob(ncsearch)
    nclist.sort()
    nfiles = len(nclist)
    print("Found %i files." % nfiles)
    return nclist,nfiles
    
def reformat_hires(ds):
    renamedict = dict(
    nlat='lat',
    nlon='lon')
    ds = ds.rename(renamedict)
    ds['lon'] = np.arange(0,360,1)
    ds['lat'] = np.arange(-90,90,1)
    return ds

def calc_annual_freq_np(eventid,dstime,ystart=np.nan,yend=np.nan,verbose=False):
    # First Detect Year
    if np.isnan(ystart):# is None:
        ystart = dstime[0].year
    if np.isnan(yend):#yend is None:
        yend   = dstime[-1].year
    years = np.arange(ystart,yend+1)
    
    # Cull NaNs from Events
    eventid     = eventid[~np.isnan(eventid)].astype(int)
    if len(eventid) == 0:
        #print("NaN Point Dected")
        return np.nan * np.ones(len(years))
    
    # Then get times, years, counts
    event_times      = dstime[eventid]
    event_times_year = [tt.year for tt in event_times]
    ybins,ycounts    = np.unique(event_times_year,return_counts=True)
    
    # Looping by year, retrieve count or replace with zero
    count = np.zeros(len(years))  # [years]
    for yy in range(len(years)):
        year = years[yy]
        try:
            iyear     = list(ybins).index(year)
            count[yy] = ycounts[iyear]
        except:
            if verbose:
                print("No Count found for year %s" % year)
            continue
    return count

# Apply as xarray array
def count_events_byyear(dsin,dstime,ystart=None,yend=None):
    # Took 11.3 sec (compared to 911.58 sec)      
    # dstime = xr.DataArray(dstime,coords=dict(time=dstime),
    #                       dims=dict(time=dstime))
    
    if ystart is None:
        ystart = dstime[0].year
    if yend is None:
        yend   = dstime[-1].year
    years  = np.arange(ystart,yend+1)
    funcinb = lambda a,b: calc_annual_freq_np(a,b,ystart,yend)
    
    st = time.time()
    count_out = xr.apply_ufunc(
        funcinb,
        dsin,
        dstime, 
        input_core_dims=[['eventid'],['time']],
        output_core_dims=[['year']],
        vectorize=True
        )
    print("Counted events in %.2fs" % (time.time()-st))
    return count_out

def get_max_mean(ds,dstime,sign='positive',min_duration=1,countevents=True,load_cumulative=True):
    # Composite information across events
    # Update [2026.10.02] Add First and Last Id
    # Update [2026.09.11] Add Cumulative Intensity
    # Update [2026.09.16] Make loading cumulative Intensity optional (for older calculations)
    
    if min_duration > 1: # Set values shorter than min duration to NaN
        print("Dropping events less than %i days" % min_duration)
        ds            = xr.where(ds.duration <= min_duration,np.nan,ds)
        # Recount the Frequency
        frequency  = xr.where(~np.isnan(ds.duration),1,np.nan)
        frequency  = frequency.sum('eventid').rename('frequency')
        frequency =  xr.where(frequency == 0.,np.nan,frequency)
    else:
        frequency     = ds.nevents.rename('frequency')
    
    # Get Max and Mean for Key Variables (intensity, duration, frequency)
    mean_intensity = ds.event_mean.mean('eventid').rename('mean_intensity')

    max_intensity  = ds.event_max.mean('eventid').rename('max_intensity')
    # if sign == 'positive':
    #     max_intensity  = ds.event_max.max('eventid').rename('max_intensity')
    # else: # Take most negative/minimum for negative events
    #     max_intensity  = ds.event_max.min('eventid').rename('max_intensity')

    # Composite Cumulative Intensity (take mean across all events)
    if load_cumulative:
        mean_cumulative_intensity = ds.cumulative_intensity.mean('eventid')
    
    mean_duration = ds.duration.mean('eventid').rename('mean_duration')
    max_duration  = ds.duration.max('eventid').rename('max_duration')

    if load_cumulative:
        dslist = [mean_intensity,max_intensity,mean_duration,max_duration,mean_cumulative_intensity,frequency]
    else:
        dslist = [mean_intensity,max_intensity,mean_duration,max_duration,frequency]
    # Also Calculate the Annual Frequency
    if countevents:
        count_by_year = count_events_byyear(ds.id_max,dstime).mean('year').rename('count_by_year')
        dslist = dslist + [count_by_year,]
        #return xr.merge([mean_intensity,max_intensity,mean_duration,max_duration,frequency,count_by_year])
    return xr.merge(dslist)

# Pattern Correlation Functions
def get_latweights(ds,sqrt=False,check_arr=None,fillna=True):
    xx,yy       = np.meshgrid(ds.lon,ds.lat)
    weights     = np.cos(np.deg2rad(yy))# * xr.ones_like(weights)
    if sqrt: # Take squareroot if option is set
        weights = np.sqrt(weights)
    
    if fillna:
        # Set NaN points to NaN
        weights     = xr.where(np.isnan(ds),np.nan,weights)
        if check_arr is not None: # Loop through list of dataarrs and fill NaN with zero
            for arrin in check_arr:
                weights     = xr.where(np.isnan(arrin),np.nan,weights)
        # Fill NaN values with zero
        weights = weights.fillna(0)
    return weights

def xr_patterncorr_xs(ds1,ds2,weighted=True):
    if weighted:
        weightsin = get_latweights(ds1,check_arr=[ds2])
        R         = xs.pearson_r(ds1,ds2,dim=('lat','lon'),weights=weightsin,skipna=True)
    else:
        R         = xs.pearson_r(ds1,ds2,dim=('lat','lon'),weights=None,skipna=True)
    return R


def standardize_names(ds):
    renamedict = dict(
        nlat='lat',
        nlon='lon')
    return ds.rename(renamedict)

loadcumu = True

#%% Overall Settings

min_duration   = 5 # minimum duration in days
tol            = 2 # (for OISST)
rolling        = 15 #None # 15 # Rolling Wsindow for Threshold
procname       = "anom_detrend1_19820101-20251231_climatology1985to2014" # "anom_detrend2_19820101-20251231"
event_path     = "/home/niu4/gliu8/projects/mesaclip/events"
signs          = ['positive',]#["negative","positive"]

metname        = "Metrics_monthlybaseline0_rolling15_tol02_10to90Pct_cullfirst0"
##"Metrics_monthlybaseline1_rolling%02i_tol%02i_10to90Pct_integratedintensity0" % (rolling,tol)


cesm_expnames = [,"mesaclip_lores",] #["mesaclip_hires","mesaclip_lores"]
countevents   = True

#%% Get Timeseries for Calculations

# Get Timeseries for calculations
dstime_monthly = xr.date_range('1982-01-01','2025-12-31',freq="MS",use_cftime=True,)#calendar="noleap"
dstime_daily   = xr.date_range('1982-01-01','2025-12-31',freq="D",use_cftime=True,)#calendar="noleap"

# Check with file
fullfile = xr.open_dataset("/home/niu4/gliu8/share/OISST/mergetest/anom_detrend2_19820101-20251231/oisst_day_1_sst_anom.nc")
print("Checking Timeseries Length (# days)...")
print(len(fullfile.time))
print(len(dstime_daily))
    
# =============================================================================
#%% OISST Daily
# =============================================================================

#% Postprocess Daily OISST
if rolling is None:
    datpath      = "%s/%s/Metrics_monthlybaseline1_tol%02i_10to90Pct/" % (event_path,procname,tol)
    #datpath      = "/home/niu4/gliu8/projects/mesaclip/events/anom_detrend2_19820101-20251231/Metrics_monthlybaseline1_tol%02i_10to90Pct/" % tol
else:
    datpath      = "%s/%s/%s/" % (event_path,procname,metname)
    #datpath      = "/home/niu4/gliu8/projects/mesaclip/events/anom_detrend2_19820101-20251231/Metrics_monthlybaseline1_rolling%02i_tol%02i_10to90Pct/" % (rolling,tol)
# expname      = "oisst"


# #%% Load OISST

# st = time.time()
# dsall = []
# for sign in signs:
#     if rolling is None:
#         ncname = "%s%s_day_1_sst_anom_%s_events.nc" % (datpath,expname,sign)
#     else: # Added Tolerance to the Output name ... :( ...
#         ncname = "%s%s_day_1_sst_anom_tol%02i_%s_events.nc" % (datpath,expname,tol,sign)
#     ds     = xr.open_dataset(ncname).load()
#     dsall.append(ds)
# print("Loaded OISST Events in %.2fs" % (time.time()-st))

# #%%# Cull Events Less than 5 days and obtain Composite MHW Metrics

# st = time.time()
# if rolling is None:
#     loadcumu=False
# else:
#     loadcumu=True
    
# oisst_metrics = []
# for ss in tqdm(range(len(signs))):#sign in signs:
#     met = get_max_mean(dsall[ss],dstime_daily,sign=signs[ss],min_duration=min_duration,load_cumulative=loadcumu)
#     oisst_metrics.append(met)
# print("Composited OISST Events in %.2fs" % (time.time()-st))

#%% Save Events
st = time.time()
comp_path = "%scomposites/" % (datpath)
proc.makedir(comp_path)

# for ss in tqdm(range(len(signs))):
#     outds = oisst_metrics[ss]
#     sign  = signs[ss]
#     # Make NetCDF Path (note does not support legacy rolling=None, includes tol in name now...)
#     ncname = "%s%s_day_1_sst_anom_tol%02i_%s_mindur%02i_event_composites.nc" % (comp_path,expname,tol,sign,min_duration)
#     outds.to_netcdf(ncname)
# print("Saved OISST Composites in %.2fs" % (time.time()-st))

# =============================================================================
#%% MESACLIP LR and HR
# =============================================================================
st= time.time()

for expname in cesm_expnames:
# Looping for each experiemnt
    # Get Number of Ensemble Members
    if "lores" in expname:
        nens = 40
    else:
        nens = 10
    
    ds_bysign = []
    for sign in signs:
        
        # Get Path (No Tolerance Issue in ncname with this one... not sure why OISST has it)
        ncsearch = "%s%s_day_1_SST_anom_*_%s_events.nc" % (datpath,expname,sign)
        nclist   = glob.glob(ncsearch)
        nclist.sort()
        
        ds_byens = []
        for ee in tqdm(range(len(nclist))):
            ds      = xr.open_dataset(nclist[ee])
            
            if expname == "mesaclip_hires":
                ds        = standardize_names(ds)
                ds['lon'] = np.arange(0,360,1)
                ds['lat'] = np.arange(-90,90,1)
                
            
            dsproc  = get_max_mean(ds,dstime_daily,sign=sign,min_duration=min_duration,countevents=countevents,load_cumulative=loadcumu)
            ds_byens.append(dsproc)
            del ds
        ds_byens = xr.concat(ds_byens,dim='ens')
        ds_bysign.append(ds_byens)
        
    
    for ss in tqdm(range(len(signs))):
        outds = ds_bysign[ss]
        sign  = signs[ss]
        # Make NetCDF Path (note does not support legacy rolling=None, includes tol in name now...)
        ncname = "%s%s_day_1_sst_anom_%s_mindur%02i_event_composites.nc" % (comp_path,expname,sign,min_duration)
        outds.to_netcdf(ncname)
print("Saved %s Composites in %.2fs" % (expname,time.time()-st))

# # =============================================================================
# #%% MESACLIP LR and HR, Subsurface Monthly
# # =============================================================================

# metname_monthly   = "Metrics_monthlybaseline1_MonthlyResolution_tol01_10to90Pct"
# datpath_monthly   = "%s/%s/%s/" % (event_path,procname,metname_monthly,)
# comp_path_monthly =  "%scomposites/" % (datpath_monthly)
# proc.makedir(comp_path_monthly)

# # Level Settings
# levels       = [50,100,200,500,1000]
# nlvls        = len(levels)
# vname_3d     = "TEMP"
# zname     = 'z_t'
# zname_set = "level"


# for expname in cesm_expnames:
# # Looping for each experiemnt
#     # Get Number of Ensemble Members
#     if "lores" in expname:
#         nens = 40
#     else:
#         nens = 10
    
#     ds_bysign = []
#     for sign in signs: # Loop by Sign
        
#         ds_bylvl = [] # Loop by Level
#         for ll in range(nlvls):
            
#             # Set Variable name Based on Level
#             level        = levels[ll]
#             vname_in     = "%s%s" % (vname_3d,level)
                
#             # Get Path (No Tolerance Issue in ncname with this one... not sure why OISST has it)
#             ncsearch = "%s%s_month_1_%s_anom_*_%s_events.nc" % (datpath_monthly,expname,vname_in,sign)
#             nclist   = glob.glob(ncsearch)
#             nclist.sort()
            
#             ds_byens = []  # Loop by Ens.
#             for ee in tqdm(range(len(nclist))):
                
#                 # open Dataset
#                 ds      = xr.open_dataset(nclist[ee])
            
#                 # Correct Coords
#                 if expname == "mesaclip_hires":
#                     ds        = standardize_names(ds)
#                     ds['lon'] = np.arange(0,360,1)
#                     ds['lat'] = np.arange(-90,90,1)
                
#                 # Make Composite
#                 dsproc  = get_max_mean(ds,dstime_daily,sign=sign,min_duration=min_duration,countevents=countevents,load_cumulative=loadcumu)
#                 ds_byens.append(dsproc)
#                 del ds
                
#                 # End Ens Loop ---
                
#             # Concatenate by Ens
            
#             ds_byens = xr.concat(ds_byens,dim='ens')
            
#             ds_bylvl.append(ds_byens)
#             #  End Level Loop ---
        
#         # Concatenate by Lvl
#         ds_bylvl = xr.concat(ds_bylvl,dim=zname)
#         ds_bylvl = ds_bylvl.rename({zname:zname_set})
#         #ds_bylvl['level'] = levels
#         ds_bysign.append(ds_bylvl)
        
#         # End End Sign Loop ---
    
#     for ss in tqdm(range(2)):
#         outds = ds_bysign[ss]
#         sign  = signs[ss]
#         # Make NetCDF Path (note does not support legacy rolling=None, includes tol in name now...)
#         ncname = "%s%s_month_1_TEMP_anom_%s_mindur%02i_event_composites.nc" % (comp_path_monthly,expname,sign,min_duration)
#         outds.to_netcdf(ncname)
# print("Saved %s Composites in %.2fs" % (expname,time.time()-st))


# # =============================================================================
# #%% ORAS5, Subsurface Monthly
# # =============================================================================

# st        = time.time()
# expname   = "oras5"
# zname     = 'depth_t'
# zname_set = "level"
# for sign in signs: # Loop by Sign
    
#     ds_bylvl = [] # Loop by Level
#     for ll in range(nlvls):
        
#         # Set Variable name Based on Level
#         level        = levels[ll]
#         vname_in     = "%s%s" % (vname_3d,level)
            
#         # Get Path (No Tolerance Issue in ncname with this one... not sure why OISST has it)
#         ncname    = "%s%s_month_1_%s_anom_%s_events.nc" % (datpath_monthly,expname,vname_in,sign)

        
#         # open Dataset
#         ds      = xr.open_dataset(ncname)
        
#         # Make Composite
#         dsproc  = get_max_mean(ds,dstime_daily,sign=sign,min_duration=min_duration,countevents=countevents,load_cumulative=loadcumu)
#         del ds
        
#         # Append
#         ds_bylvl.append(dsproc)
#         #  End Level Loop ---
    
#     # Concatenate by Lvl
#     ds_bylvl = xr.concat(ds_bylvl,dim=zname)
#     ds_bylvl = ds_bylvl.rename({zname:zname_set})
#     #ds_bylvl['level'] = levels
    
#     # End End Sign Loop ---

#     outds  = ds_bylvl 
#     # Make NetCDF Path (note does not support legacy rolling=None, includes tol in name now...)
#     ncname = "%s%s_month_1_TEMP_anom_%s_mindur%02i_event_composites.nc" % (comp_path_monthly,expname,sign,min_duration)
#     outds.to_netcdf(ncname)
# print("Saved %s Composites in %.2fs" % (expname,time.time()-st))

