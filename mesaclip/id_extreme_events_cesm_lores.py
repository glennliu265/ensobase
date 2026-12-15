#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

Copied from identify mhw_events.ipynb

Note: Currently only supports Hobday-style calculation (no e-folding threshold)

Created on Mon Aug  3 21:51:19 2026

Updates
 - [2026.09.30] Added threshold loading option and copied functions over from id_extrem_events_oisst.py

@author: gliu

"""

import time
import numpy as np
import matplotlib.pyplot as plt
import xarray as xr
import glob
import os
import sys

#%% Indicate Paths


mhwpath = "/glade/u/home/glennliu/scripts/mhw_tools/"
sys.path.append(mhwpath)
import utils as mut


#%% Helper Functions

def ds_dropvars(ds,keepvars):
    '''Drop variables in ds whose name is not in the list [keepvars]'''
    # Drop unwanted dimension
    dsvars = list(ds.variables)
    remvar = [i for i in dsvars if i not in keepvars]
    ds = ds.drop_vars(remvar)
    return ds

def makedir(expdir):
    """
    Check if "expdir" exists, and creates a directory if it doesn't

    Parameters
    ----------
    expdir : TYPE
        DESCRIPTION.

    """
    checkdir = os.path.isdir(expdir)
    if not checkdir:
        print(expdir + " Not Found! \n\tCreating Directory...")
        os.makedirs(expdir)
    else:
        print(expdir+" was found!")
    return None

def addstrtoext(name,addstr,adjust=0):
    """
    Add [addstr] to the end of a string with an extension [name.ext]
    Result should be "name+addstr+.ext"
    -4: 3 letter extension. -3: 2 letter extension
    """
    # Searches for 2 letter extension
    if (name[-2:] == "nc") or (name[-3] == "."): # Adjust for 2-letter extension
        print("2-letter extension detected")
        adjust = -1
    return name[:-(4+adjust)] + addstr + name[-(4+adjust):]

#%% User Edits

# Variable Options
tstart       = "1982-01-01"
tend         = "2025-12-31" #"2025-12-31"
outpath      = "/glade/derecho/scratch/glennliu/MESACLIP/processed/"
expname      = "lores"
vname        = "SST"
freq         = "day_1"
integratedintensity=False
cull_first   = True # Set to True to cull events below minimum duration threshold before merging
min_duration = 5
integrate_sign_only = False
skip_negative = True

# Set Path to the Data
procname     = "anom_detrend1_19820101-20251231_climatology1985to2014"
anom_path    = "%s/%s/" % (outpath,procname)

# Amplitude Threshold Options
# see `calc_rolling_threshold_mesaclip.py
load_thres      = True # Set to True to use load pre-calculated threshold
thresname       = "rolling15"
monthly         = True # Use Monthly Thresholds (doesnt matter if load_thres=True)

# Applying a Cumulative Intensity Criteria
# (NOTE currently not supported)
# 0 : Not applied
# 1 : Cumulative intensity relative to percentile threshold (via thresnc)
# 2 : Cumulative intensity relative to 1 standard deviation (via stdnc)
# 3 : Cumulative intensity relative to zero
cumulative_intensity_criterion = 1 # See Above for the different options...

if freq=="month_1":
    thresnc   = None # No Rolling Threshold for Monthly Data
    thresname = "monthlythres"

# Tolerance Options
combine_tol  = 2     # Set Fixed Tolerance (doesn't matter if efolding_tol is True)
if freq == "month_1":
    print("For Monthly Resolution, automatically setting combine tolerance to 1-month")
    combine_tol = 1
efolding_tol = False # 
winsize      = 15
tolname      = "efolding_winsize%i" % winsize
if winsize == 0:
    efolding_nc    = None #"/home/niu4/gliu8/projects/mesaclip/memory/oisst_byday/daily_efolding_timescale_lagmax365_nowindow.nc"
else:
    efolding_nc    = None #"/home/niu4/gliu8/projects/mesaclip/memory/oisst_byday/daily_efolding_timescale_lagmax365_winsize15.nc"
efolding_vname = "efolding_timescale"
if efolding_tol:
    print("Warning, E-Folding Tolerance Currently Not Supported for MESACLIP output/Casper Calculations")
    print("Loading and using e-folding timescale tolerance")
    tolname="efolding_winsize%i" % winsize
    dstol = xr.open_dataset(efolding_nc)[efolding_vname].load()
    tol   = None
else:
    print("Using fixed tolerance: %i (%s)" % (combine_tol,freq))
    tol = combine_tol
    tolname="tol%02i" % combine_tol
    
if integratedintensity:
    print("Additionally applying the integrated intensity threshold...")

# Set Output Path
tstart       = tstart.replace('-','')#npdatetime_to_str(dsanom.time[0]).replace('-','')
tend         = tend.replace('-','')  #npdatetime_to_str(dsanom.time[-1]).replace('-','')
outpath_event = "%s/events/" % outpath #"%s/anom_detrend%i_%s-%s/" % (outpath,deg,tstart,tend,)

# Make Output Directory
outdir_metrics = "%sMetrics_monthlybaseline%i_%s_%s_10to90Pct_cumulativeintensity%i_BaselineOnly_cullfirst%i/" % (outpath_event,monthly,thresname,tolname,cumulative_intensity_criterion,cull_first)
if integrate_sign_only is False:
    outdir_metrics = outdir_metrics[:-1] + "_signonly%i" % (integrate_sign_only) + "/"                                                                                      
makedir(outdir_metrics)

# Other Calculation Options
verbose      = False

# Set # of Ens. Members
enslist_restrict =None # np.arange(2,11) # None
if enslist_restrict is not None:
    print("Setting Manual Ens List")
    enslist = enslist_restrict
else:
    if expname == "lores":
        enslist = np.arange(1,41,1)
    else:
        enslist = np.arange(1,11,1)
nens = len(enslist)

# Set Output Options for xrfunc, based on id_extremes_arr output
outdims_xrfunc = [["eventid"],
                  ["eventid"],
                  ["eventid"],
                  ["eventid"],
                  ['eventid'],
                  ['eventid'],
                  ['eventid'],
                  [],
                  ]

metric_names       = ['id_max',
                  'event_max',
                  'duration',
                  'event_mean',
                  'cumulative_intensity',
                  'id_first',
                  'id_last',
                  'nevents',
                  ]

#%% Ensemble Loop
for e in np.arange(0,nens):
    start_all    = time.time()
    ens          = enslist[e]

    # Load the Variable
    st           = time.time()
    loadname      = "%smesaclip_%s_%s_%s_anom_ens%03i.nc" % (anom_path,expname,freq,vname,ens)
    outname       = "%smesaclip_%s_%s_%s_anom_ens%03i.nc" % (outdir_metrics,expname,freq,vname,ens) # Set Output Name, just swapping the path
    dsload       = xr.open_dataset(loadname)
    dsload       = dsload.load()['__xarray_dataarray_variable__']
    print("Loaded Ens %03i in %.2fs" % (ens,time.time()-st))
    
    # Calculate Rolling Threshold (~40 sec), 134.29s on Niu
    # ~73 seconds for pre-loaded threshold
    st                = time.time()
    if load_thres is False:
        print("Calculating thresholds...")
        thresholds_global = mut.get_rolling_threshold(dsload,quantiles=[0.10,0.90],monthly=True)
        print("Regular Monthly Threshold will be used")
    else:
        # Loading Threshold for Ens Member
        # Example: mesaclip_hires_day_1_rolling_threshold_winsize15_pct010-090_ens001.nc 
        thresnc = "/glade/derecho/scratch/glennliu/MESACLIP/processed/thresholds/%s/mesaclip_%s_%s_rolling_threshold_winsize15_pct010-090_ens%03i.nc" % (procname,expname,freq,ens)
        #if thresnc is not None:
        print("Loading custom threshold: %s" % thresname)
        dsthres = xr.open_dataset(thresnc).load()
        xrname  ='__xarray_dataarray_variable__'
        dsthres = dsthres[xrname].squeeze()
        
        print("Tiling existing thresholds...")
        # Rename doy to dayofyear for groupby operation
        renamedict = dict(doy='dayofyear')
        dsthres    = dsthres.rename(renamedict)
        thresholds_global = xr.ones_like(dsload.squeeze()).groupby('time.dayofyear') * dsthres
    print("\tThreshold Calculated in %.2fs" % (time.time()-st))
    
    # Make Function to include combine tolerance
    if not efolding_tol:
        func_in       = lambda ds,thres,sign                : mut.id_extremes_arr(ds,thres,sign,tol=tol,cull_first=cull_first,min_duration=min_duration)
                                                                          #cumulative_intensity_criterion=cumulative_intensity_baseline)
    else:
        print("Warning, E-folding threshold currently not supported!")
                                                                       
    #func_in     = lambda ds,thres,sign : mut.id_extremes_arr(ds,thres,sign,tol=tol,integrated_threshold=integratedintensity)
    
    # First, calculate for positive ===========================================
    st         = time.time()
    thresin    = thresholds_global.isel(quantile=1)
    positive   = True
    events_pos = xr.apply_ufunc(
        func_in,
        dsload,
        thresin,
        positive,
        input_core_dims=[["time"],["time"],[]],
        output_core_dims=outdims_xrfunc,
        vectorize=True,
    )
    print("\t(+) Events Found in %.2fs" % (time.time()-st))
    
    # Postprocess Output
    dsout    = xr.merge([events_pos[ii].rename(metric_names[ii]) for ii in range(len(events_pos))])
    
    # Reduce NaN
    nmax = np.nanmax(dsout.nevents)
    # Check to see that they are all NaN after the last event
    chk_all_nan = [np.all(np.isnan(ds.isel(eventid=nmax).data)) for ds in events_pos[:-1]]
    if np.all(chk_all_nan):
        print("\tReducing to Last Event ID (i=%i)" % (nmax))
        dsout = dsout.isel(eventid=slice(0,nmax))
    
    # Save Positive
    st          = time.time()
    #outname      = "%smesaclip_%s_%s_%s_anom_ens%03i.nc" % (outdir_metrics,expname,freq,vname,ens)
    outname_pos = addstrtoext(outname,"_positive_events")
    dsout.to_netcdf(outname_pos)
    print("\tSaved (+) Events in %.2f" % (time.time()-st))
    
    del events_pos,dsout
    if skip_negative:
        continue
    else:
        # Now Calculate for Negative ===========================================
        st         = time.time()
        thresin    = thresholds_global.isel(quantile=0)
        positive   = False
        events_neg = xr.apply_ufunc(
            func_in,
            dsload,
            thresin,
            positive,
            input_core_dims=[["time"],["time"],[]],
            output_core_dims=outdims_xrfunc,
            vectorize=True,
        )
        print("\t(-) Events Found in %.2fs" % (time.time()-st))
        
        # Postprocess Output
        dsout    = xr.merge([events_neg[ii].rename(metric_names[ii]) for ii in range(len(events_neg))])
        
        # Reduce NaN
        nmax     = np.nanmax(dsout.nevents)
        # Check to see that they are all NaN after the last event
        chk_all_nan = [np.all(np.isnan(ds.isel(eventid=nmax).data)) for ds in events_neg[:-1]]
        if np.all(chk_all_nan):
            print("\tReducing to Last Event ID (i=%i)" % (nmax))
            dsout = dsout.isel(eventid=slice(0,nmax))
        
        # Save NetCDF
        st          = time.time()
        outname_neg = addstrtoext(outname,"_negative_events")
        dsout.to_netcdf(outname_neg)
        print("\tSaved (-) Events in %.2f" % (time.time()-st))
        del events_neg,dsout,dsload,thresholds_global
        
    print("Completed Ens %0i in %.2fs" % (ens,time.time()-start_all))
    
    # = addstrtoext(outname,"_")
    

    

    
    
    
    