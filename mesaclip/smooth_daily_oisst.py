#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

Apply [nday]-day running mean to daily OISST output

Created on Tue Dec  1 18:36:04 2026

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


from tqdm.notebook import tqdm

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

#%% Load OISST Anomalies

# Open view of OISST (8GB for global)
st           = time.time()
ncpath       = "/home/niu4/gliu8/share/OISST/mergetest/anom_detrend2_19820101-20251231/"
ncname       = "oisst_day_1_sst_anom.nc"
xrname       = "__xarray_dataarray_variable__"
dsview       = xr.open_dataset(ncpath+ncname)[xrname].load()
print("Loaded in %.2fs" % (time.time()-st))

print(dsview)

#%% Perform Smoothing

st           = time.time()
nday         = 5
ds_smooth    = proc.pointwise_movmean(dsview,nday)

#%% Save Output

st          = time.time()
#ncpath       = "/home/niu4/gliu8/share/OISST/mergetest/anom_detrend2_19820101-20251231/"
ncname_new  = "%soisst_day_1_sst_anom_%idaysmoothed.nc" % (ncpath,nday)
ds_smooth.to_netcdf(ncname_new)
print("Smoothed in %.2fs" % (time.time()-st))

#%%


# runmean = lambda x : proc.movmean(x,nday)
# ds_smooth = xr.apply_ufunc(
#     runmean,
#     dsview,
#     input_core_dims=[['time']],
#     output_core_dims=[[]],  # Output Dimension
#     vectorize=True,  # True to loop over non-core dims   
#     )
# print("Smoothed in %.2fs" % (time.time()-st))
