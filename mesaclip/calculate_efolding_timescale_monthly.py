#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

Given Monthly Autocorrelation Functions, Compute the monthly efolding timescales
and interpolate to day of year

Based on motnhly_acf_timescales,ipynb and 
compute_monthly_acf_timescales.ipynb


Created on Tue Dec 15 14:40:45 2026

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

#%% Load Monthly ACF

ncmon     = "/home/niu4/gliu8/projects/mesaclip/memory/OISST_monthly_1982_2025_lag00to60_ALL_ensALL.nc"
dsacf_mon = xr.open_dataset(ncmon).acf.squeeze().load()
dsacf_mon

#%% Get Efolding Timescale, defined as when the Monthly ACF drops below 1/e

st       = time.time()
efoldmon = xr.apply_ufunc(
        mut.get_efolding_interp,
        dsacf_mon,
        input_core_dims=[['lags'],],
        output_core_dims=[[],],  # Output Dimension
        vectorize=True,  # True to loop over non-core dims
    )

# Do some renaming for dimension consistency
efoldmonout = efoldmon.rename(dict(mons='month'))
efoldmonout = efoldmonout.rename('efolding_timescale')
print("E-folding timescale computed in %.2fs" % (time.time()-st))

#%% Now do two cases -- linear interpolation across month or same value for each month

doybymon     = proc.get_doy_bymonth()
doy_monstart = proc.get_doy_monstart()
doy_monmid   = doy_monstart + 14
doyall = np.arange(1,366)

doy_missing  = doyall[~np.isin(doyall,doy_monmid,)]

ndaysbymon = np.array([len(dd) for dd in doybymon])
efoldmonout_indays = efoldmonout * ndaysbymon[None,None,:]

# Sanity Check to Make sure I am grabbing Middle of each month
test         = xr.date_range(start='2001-01-01',periods=365,freq="D")
[print(test[dd-1]) for dd in doy_monmid ]


#%% Case (1), Linear Interpolation, assuming values are the middle of each month

periodic = True

if not periodic:
    # Copy Array
    efoldmon_doy_interp        = efoldmonout_indays.copy()
    doyda                      = xr.ones_like(efoldmonout.month) * doy_monmid
    efoldmon_doy_interp['doy'] = doyda # Assign DOY value
    
    # Swap Month with DOY and Perform Interpolation
    efoldmon_doy_interp = efoldmon_doy_interp.swap_dims(dict(month='doy'))
    efoldmon_doy_interp = efoldmon_doy_interp.interp(doy=doyall,method='linear')

else:
    # Add Padding with Dec in Front and Jan at end
    doy_monmid_pad      = np.hstack([[doy_monmid[0]-30],doy_monmid,[doy_monmid[-1]+30]])
    efoldmon_doy_pad    = xr.concat([efoldmonout_indays.isel(month=11),
                                     efoldmonout_indays,
                                     efoldmonout_indays.isel(month=0)],dim='month')
    
    # Add DoY Dimension and Swap with Month
    doyda_pad               = xr.ones_like(efoldmon_doy_pad.month) * doy_monmid_pad
    efoldmon_doy_pad['doy'] = doyda_pad
    
    
    efoldmon_doy_pad        = efoldmon_doy_pad.swap_dims(dict(month='doy'))
    efoldmon_doy_interp_pad = efoldmon_doy_pad.interp(doy=doyall,method='linear') 



#%% Case (2), Assign same values to all days of that month

efoldmon_doy_monthwise = np.zeros((360,180,365)) # [Lon x Lat x Doy]
for im in range(12):
    doysel      = doybymon[im] - 1
    efoldassign = efoldmonout_indays.isel(month=im).data
    efoldmon_doy_monthwise[:,:,doysel] = efoldassign[:,:,None]
# Put into DataArray

efoldmon_doy_monthwise = xr.ones_like(efoldmon_doy_interp_pad) * efoldmon_doy_monthwise
efoldmon_doy_monthwise = xr.where(efoldmon_doy_monthwise == 0, np.nan,efoldmon_doy_monthwise) 

#%% Now Check How Things Look like at a single point

lonf  = 229
latf  = -4
getpt = lambda ds: proc.selpt_ds(ds,lonf,latf)

plotvars   = [efoldmonout_indays,efoldmon_doy_interp_pad,efoldmon_doy_monthwise,]
plotnames  = ["Monthly","Linear Interp","Fixed Monthly"]
plotcolors = ["k","orange","blue"]

plotdoys   = [getpt(ds) for ds in plotvars]

#%%

fig,ax = plt.subplots(1,1)


# Get Monthy plotting things

mons3        = proc.get_monstr()
fig,ax       = plt.subplots(1,1,figsize=(8,4.5),constrained_layout=True)

for pp in range(3):
    if pp == 0:
        xplot = doy_monmid
        marker= "o"
    else:
        xplot = doyall
        marker=None
    
    ax.plot(xplot,plotdoys[pp],label=plotnames[pp],c=plotcolors[pp],marker=marker)

#ax.plot(doyplot,efpt,c='gray',label="Full Period",lw=0.55,ls='dashed')
ax.legend()

# for ii in range(3):
#     plotvar = efpt_mon[ii]
#     ax.plot(doy_monstart+14,plotvar*30,marker="o",label=expnames[ii],c=expcolors[ii])

# ax.set_title("E-folding Timescales for %s" % loctitle)

# ax.legend()

ax.set_xticks(doy_monstart,labels=mons3)
ax.set_xlim([1,365])
#ax.set_title("E-folding Timescales for %s" % loctitle)
ax.set_ylabel("E-folding Timescale (days)")
plt.show()

#%% Great, now Save the Output

outpath   = "/home/niu4/gliu8/projects/mesaclip/memory/oisst_byday/"
nc_fixmon = outpath + "monthly_efolding_timescale_todaily_fixmonth.nc"
efoldmon_doy_monthwise.to_netcdf(nc_fixmon)


nc_interp = outpath + "monthly_efolding_timescale_todaily_interp.nc"
efoldmon_doy_interp_pad.to_netcdf(nc_interp)


#for im in range(12):
#m1 = 
    

