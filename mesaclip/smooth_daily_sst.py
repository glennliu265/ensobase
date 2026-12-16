#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

Smooth Daily SST for Calculations
Works on data that has already been anomalized

Created on Tue Dec 15 14:13:44 2026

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

# ensopath = "/home/niu4/gliu8/scripts/ensobase"
# sys.path.append(ensopath)
# import utils as ut

mhwpath = "/home/niu4/gliu8/scripts/mhw_tools/"
sys.path.append(mhwpath)
import utils as mut

import xskillscore as xs

#%% Load View of OISST Anomalies

# Open view of OISST (8GB for global)
st           = time.time()
ncpath       = "/home/niu4/gliu8/share/OISST/mergetest/anom_detrend2_19820101-20251231/"
ncname       = "oisst_day_1_sst_anom.nc"
xrname       = "__xarray_dataarray_variable__"
dsview       = xr.open_dataset(ncpath+ncname)[xrname].load()
print("OISST Output Loaded in %.2fs" % (time.time()-st))
print(dsview)

#%% Apply Smoothing

daysmooth      = 5
st             = time.time()
dsview_smooth  = dsview.rolling(time=daysmooth,center=True,min_periods=1).mean('time')
print("Data smoothed in %.2fs" % (time.time()-st))

#%% Save Output

st = time.time()
smooth_str = "_%idaysmoothed" % daysmooth
print(smooth_str)
outname    = ncpath + proc.addstrtoext(ncname,smooth_str)
dsview_smooth.to_netcdf(outname)
print("Smoothed data saved in %.2fs" % (time.time()-st))


