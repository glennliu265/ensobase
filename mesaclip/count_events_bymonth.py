#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

Script to Count MHW Events by Month
Also Identify Month of Maximum

Created on Mon Nov 16 14:06:58 2026

@author: gliu
"""

# import sys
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
from datetime import datetime

from tqdm import tqdm

#%% Import Custom Modules
amvpath = "/home/niu4/gliu8/scripts/commons"

sys.path.append(amvpath)
from amv import proc,viz

ensopath = "/home/niu4/gliu8/scripts/ensobase"
sys.path.append(ensopath)
import utils as ut

import metpy.calc as mpcalc

#%% Functions

# Inputs
def count_months_by_event(startid,endid,times,verbose=False):
    # Limit to Event Only and Convert to Int
    ntotal  = len(startid)
    nevents = len(startid[~np.isnan(startid)])
    sid     = startid[:nevents].astype(int)
    eid     = endid[:nevents].astype(int)
    
    # Quick Check to make sure sid and eid are the same
    nevents_end = len(endid[~np.isnan(endid)])
    if (nevents_end != nevents) and verbose:
        print("WARNING! # of ending indices (%i) does not match starting indices (%i). Errors may result..." % (nevents_end,nevents))
    
    
    # For Each Event, Determine the count
    month_by_event = np.zeros((12,ntotal)) * np.nan
    for ee in range(nevents):
        
        # Get Months of Event Between Start and End Date
        eventids    = np.arange(sid[ee],eid[ee]+1)
        eventdates  = times[eventids]
        eventmonths = np.array([tt.month for tt in eventdates]) #eventdates.month
        
        # Get Counts and write to array
        emons,ecounts = np.unique(eventmonths,return_counts=True)
        for nm in range(len(emons)): #emon in emons:
            emon  = emons[nm]
            count = ecounts[nm]
            month_by_event[emon-1,ee] = count
    return month_by_event


def calculate_save_maxmon(ncname,dstime_daily,dsin=None):
    # if ds is already loaded, provide as argument dsin
    # uses ncname to save output composites
    
    # Load Output 
    st            = time.time()
    if dsin is None:
        dsin          = xr.open_dataset(ncname).load()
    else:
        dsin          = dsin
    print("Data Loaded in %.2fs" % (time.time()-st))

    #% Count Months for each Event

    st            = time.time()
    countens = xr.apply_ufunc(
            count_months_by_event,# Pass the function
            dsin.id_first.squeeze(),
            dsin.id_last.squeeze(),
            dstime_daily,
            input_core_dims=[['eventid'],['eventid'],['time']],
            output_core_dims=[['month','eventid'],],  # Output Dimension
            vectorize=True,  # True to loop over non-core dims
        )
    print("Counted Monthly Frequency for each event in %.2fs" % (time.time()-st))

    #% Calculate and Save Max Count

    st             = time.time()
    countens_nonan = xr.where(np.isnan(countens),0,countens) # Replace NaN with 0 to prevent errors
    maxcountmon    = countens_nonan.reduce(np.nanargmax,dim='month') + 1
    maxcountmon    = xr.where(np.isnan(dsin.id_first.squeeze()),np.nan,maxcountmon)
    print("Determined Max Month for each event in %.2fs" % (time.time()-st))

    #% Save the Output


    st             = time.time()
    outname_counts = proc.addstrtoext(ncname,"_CountByMonth")
    outname_maxmon = proc.addstrtoext(ncname,"_CountMaxMonth")
    countens.to_netcdf(outname_counts)
    maxcountmon.to_netcdf(outname_maxmon)
    print("Saved Output in %.2fs" % (time.time()-st))

    return countens,maxcountmon

def calculate_save_maxmon_dummy(ncname,dstime_daily):
    
    # For Checking Names, Delete Later
    # Load Output 
    st            = time.time()
    # dsin          = xr.open_dataset(ncname).load()
    # print("Data Loaded in %.2fs" % (time.time()-st))


    # #% Count Months for each Event

    # st            = time.time()
    # countens = xr.apply_ufunc(
    #         count_months_by_event,# Pass the function
    #         dsin.id_first.squeeze(),
    #         dsin.id_last.squeeze(),
    #         dstime_daily,
    #         input_core_dims=[['eventid'],['eventid'],['time']],
    #         output_core_dims=[['month','eventid'],],  # Output Dimension
    #         vectorize=True,  # True to loop over non-core dims
    #     )
    # print("Counted Monthly Frequency for each event in %.2fs" % (time.time()-st))

    # #% Calculate and Save Max Count

    # st             = time.time()
    # countens_nonan = xr.where(np.isnan(countens),0,countens) # Replace NaN with 0 to prevent errors
    # maxcountmon    = countens_nonan.reduce(np.nanargmax,dim='month') + 1
    # maxcountmon    = xr.where(np.isnan(dsin.id_first.squeeze()),np.nan,maxcountmon)
    # print("Determined Max Month for each event in %.2fs" % (time.time()-st))

    # #% Save the Output


    # st             = time.time()
    outname_counts = proc.addstrtoext(ncname,"_CountByMonth")
    outname_maxmon = proc.addstrtoext(ncname,"_CountMaxMonth")
    print(outname_counts)
    print(outname_maxmon)
    print("\n")
    # countens.to_netcdf(outname_counts)
    # maxcountmon.to_netcdf(outname_maxmon)
    # print("Saved Output in %.2fs" % (time.time()-st))

    return None,None
    


#%% User Edits

datpath                        = "/home/niu4/gliu8/projects/mesaclip/events/anom_detrend2_19820101-20251231"
sign                           = "positive" # Just Load 1 Sign for Now
cumulative_intensity_criterion = np.arange(4)

# Other Necessary Variables/Paths
# Date Time (MAKE SURE IS NO LEAP--must match with original indices from id_events_oisst....etc)
dstime_daily   = xr.date_range('1982-01-01','2025-12-31',freq="D",use_cftime=True,calendar="noleap")
dstime_monthly = xr.date_range('1982-01-01','2025-12-31',freq="MS",use_cftime=True,calendar="noleap")

figpath        = "/home/niu4/gliu8/figures/bydate/2026-12-29-CGC/"
proc.makedir(figpath)

#procname      = "winsize0_monthres"
winsize        = 15
min_duration   = 5




#%%
# Load 3 cases

# Indicate Experiments
procpath = "/home/niu4/gliu8/projects/mesaclip/events/anom_detrend2_19820101-20251231/"
ci       = 1

expstrs  = (
    "Metrics_monthlybaseline0_rolling15_efolding_winsize15_10to90Pct_cumulativeintensity%i_BaselineOnly_cullfirst0_signonly0" % ci,
    "Metrics_monthlybaseline0_rolling15_5daysmoothed_10to90Pct_cumulativeintensity%i_BaselineOnly_cullfirst0_signonly0" % ci,
    "Metrics_monthlybaseline0_rolling15_efoldmonfix_10to90Pct_cumulativeintensity%i_BaselineOnly_cullfirst0_signonly0" % ci,
    "Metrics_monthlybaseline0_rolling15_efoldmoninterp_10to90Pct_cumulativeintensity%i_BaselineOnly_cullfirst0_signonly0" % ci,
    )

expnames = (
    "oisst_day_1_sst_anom_efolding_winsize15_positive_events.nc",
    "oisst_day_1_sst_anom_5daysmoothed_positive_events.nc",
    "oisst_day_1_sst_anom_efoldmonfix_positive_events.nc",
    "oisst_day_1_sst_anom_efoldmoninterp_positive_events.nc",
    )

expnames_long = (
    "Unsmoothed Daily",
    "5-day Smoothed Daily",
    "Monthly Fixed",
    "Monthly Interp",
    )

nexps = len(expstrs)

dsevents_all = []
for ex in tqdm(range(nexps)):
    ncname = "%s/%s/%s" % (procpath,expstrs[ex],expnames[ex],)
    print(ncname)
    ds     = xr.open_dataset(ncname).load()
    dsevents_all.append(ds)
    
#%% Calculate Monthly Composites

for ex in tqdm(range(4)):
    stall  = time.time()
    
    ncname = "%s/%s/%s" % (procpath,expstrs[ex],expnames[ex],)
    dsin   = dsevents_all[ex]
    _,_,   = calculate_save_maxmon(ncname,dstime_daily,dsin=dsin)
    
    print("Processed Set %i in %.2fs" % (ex,time.time()-stall))
    






#%% Load data

# Start by Testing with the hobday Defi
procpath      = "Metrics_monthlybaseline1_rolling15_tol02_10to90Pct_cumulativeintensity0_BaselineOnly"
ncname        = "%s/%s/oisst_day_1_sst_anom_tol02_%s_events.nc" % (datpath,procpath,sign)

_,_ = calculate_save_maxmon(ncname,dstime_daily)

# Just Load Positive Events

baseline_only=True
for cc in tqdm(range(4)):
    stall = time.time()
    if baseline_only and cc > 0:
        procpath = "Metrics_monthlybaseline1_rolling15_efolding_winsize15_10to90Pct_cumulativeintensity%i_BaselineOnly" % (cc)
    else:
        procpath = "Metrics_monthlybaseline1_rolling15_efolding_winsize15_10to90Pct_cumulativeintensity%i" % (cc)
    ncname = "%s/%s/oisst_day_1_sst_anom_efolding_winsize%02i_%s_events.nc" % (datpath,procpath,winsize,sign)
    
    _,_, = calculate_save_maxmon(ncname,dstime_daily)
    
    print("Processed Set %i in %.2fs" % (cc,time.time()-stall))
    
    

