"""
==================================================
NuSTAR Spectral Fitting: Multiple Spectra & Models
==================================================

This example shows using nested sampling with X-ray spectra.

Different model combinations will be tested on the spectra:

- Double-thermal
- Triple-thermal
- Double-thermal and non-thermal

This follows on from the simultaneous fitting example.
"""

import ntpath
import os
import urllib.request
from time import time

import astropy.units as u
import corner
import matplotlib.pyplot as plt
import nestle
import numpy as np
from matplotlib import gridspec
from matplotlib.ticker import StrMethodFormatter

from jdhsrpy import TEST_DATA_LOCATION, spectral_fitting
from jdhsrpy.nustar_spectrum import nustar_pha_spectrum
from jdhsrpy.visualize import spectrum_plot

# %%
# Download the spectral files.

file_directory = os.path.join(os.getcwd(), "nu80414202001-impulsive") 
nu_files = [
    f"{TEST_DATA_LOCATION}/test_nustar_data/nu80414202001-impulsive/nu80414202001A06_chu23_S_cl_grade0_sr.pha",
    f"{TEST_DATA_LOCATION}/test_nustar_data/nu80414202001-impulsive/nu80414202001A06_chu23_S_cl_grade0_sr.arf",
    f"{TEST_DATA_LOCATION}/test_nustar_data/nu80414202001-impulsive/nu80414202001A06_chu23_S_cl_grade0_sr.rmf",
    f"{TEST_DATA_LOCATION}/test_nustar_data/nu80414202001-impulsive/nu80414202001B06_chu23_S_cl_grade0_sr.pha",
    f"{TEST_DATA_LOCATION}/test_nustar_data/nu80414202001-impulsive/nu80414202001B06_chu23_S_cl_grade0_sr.arf",
    f"{TEST_DATA_LOCATION}/test_nustar_data/nu80414202001-impulsive/nu80414202001B06_chu23_S_cl_grade0_sr.rmf",
]
os.makedirs(file_directory, exist_ok=True)
filename_phas = []
for nu_file in nu_files:
    filename = os.path.join(file_directory, ntpath.split(nu_file)[1])
    if not os.path.isfile(filename):
        urllib.request.urlretrieve(nu_file, filename)
    if filename.endswith(".pha"):
        filename_phas.append(filename)
        
# %%
# This example assumes the user has already obtained the PHA, ARF, and
# RMF files from the NuSTAR data analysis software. See the
# `documentation <https://krisun95.github.io/jdhsrpy/setting_up_nustar_data.html>`__
# for more details.
#
# At any point below, a user can swap to only using `Sunkit-spex <https://sunkit-spex.readthedocs.io/en/latest/>`__
# if the helper functions are too cryptic or annoying.

# %%
# Inspecting the spectra
# ----------------------
#
# It is possible to inspect the spectra before continuing with the
# fitting.
#
# This allows a user to get an idea of things like fitting energy ranges
# and which models to use.

energy_bins_a, flux_a, flux_err_a = nustar_pha_spectrum(filename_phas[0])
energy_bins_b, flux_b, flux_err_b = nustar_pha_spectrum(filename_phas[1])

figsize = (15, 7)
fig = plt.figure(figsize=figsize)
gs = gridspec.GridSpec(1, 2)

axes0 = fig.add_subplot(gs[0, 0])
spectrum_plot(energy_bins_a, flux_a, flux_err_a, axes=axes0)
plt.xlim([2, 10])
plt.title("NuSTAR FPMA PHA Spectrum")

axes1 = fig.add_subplot(gs[0, 1])
spectrum_plot(energy_bins_b, flux_b, flux_err_b, axes=axes1)
plt.xlim([2, 10])
plt.title("NuSTAR FPMB PHA Spectrum")

plt.tight_layout()
plt.show()

# %%
# Let's make sure the same random processing occur each time this is run
# so we'll set the random seed for Numpy

seed = 42
np.random.seed(seed)

# %%
# Double thermal fit
# ------------------
#
# This fit will include a pre-flare component and then try to represent 
# the flare with a single thermal model.
#
# We start by loading in the spectral files using ``sunkit-spex`` and
# the helper functions in ``jdhsrpy``.
#
# This example only shows using one NuSTAR observation and only from
# FPMA. To include more, it's just as simple as passing more files in the
# following (e.g. ``spectral_fitting.get_fitter_object(file1, file2, ...)``).

fitter_2t = spectral_fitting.get_fitter_object(*filename_phas)

# %%
# Pre-flare and FPM scalar
# ************************
#
# To represent any non-flare emission, a pre-flare spectrum was fitted. 
# 
# We obtain the following values for the thermal model representation of
# the pre-flare spectra.
#
# Let's also fix the FPM scalar between FPMA and B from previous 
# results.

pre_t = 4.589272 << u.MK
pre_em = 3.86261e45 << (u.cm)**(-3)
cb_const = 0.787383

# %%
# Choosing the fitting range
# **************************
#
# Choose a fitting range in keV.
#
# The fitting range can be changed at any point. E.g., parameters can be
# freed or frozen, the fitting range can be changed, then the fit can be
# run again starting off from where it left off from the previous fit.

energy_fit_range = [3.5,10.1]
fitter_2t.energy_fitting_range = energy_fit_range

# %%
# Choosing the model
# ******************
#
# There are a lot of models to choose from but let's try a single
# thermal model.
#
# These helper functions are useful as it will check if there are
# multiple spectra being fitted and then will include a constant factor
# automatically in the model if that's the case.

spectral_fitting.set_double_thermal_model(fitter_2t)
print(fitter_2t.params)

# %%
# Setting up the parameters
# *************************
#
# For the fitting to start off, we need to provide initial guesses and
# provide bounds for the fitting parameters.

fitter_2t.params["T1_spectrum1"] = {"Status":"freeze", "Value":pre_t.value}
fitter_2t.params["EM1_spectrum1"] = {"Status":"freeze", "Value":pre_em.value*1e-46}

fitter_2t.params["T2_spectrum1"] = {"Value":7, "Bounds":(2, 12)}
fitter_2t.params["EM2_spectrum1"] = {"Value":5e-2, "Bounds":(1e-4, 1e-1)}

fitter_2t.params["C_spectrum1"] = "freeze"
fitter_2t.params["C_spectrum2"] = {"Status":"freeze", "Value":cb_const}

# %%
# Set-up and run the nested sampling
# **********************************
#
# For nested sampling, we need to make sure of a couple of things.
#
# First, we need to make sure we use a _likelihood_ and not just some 
# statistic. Let's go for a Poissonian likelihood.
#
# We also need to determine the stopping criterion which is to estimate 
# the posterior volume to be explored. Obviously we would like to 
# explore it all but we have to settle for most of it since the total 
# volume cannot be known a priori. Let's go for 90% exploration.
#
# Finally, we need to provide the number of live-points used to explore 
# the space. These are nodes within the posterior used to map out its
# shape. These are similar to walkers in an MCMC and will be spread over 
# the whole posterior space to map it. Let's choose 1,000.

fitter_2t.loglikelihood  = "poisson"
dlogz = 5e-1#1e-1 # 90% of volume to be estimated
nlive = 100#1_000 # number of live points (think walkers from an MCMC)

print("Starting to run 'Nestle' for double thermal model representation.")
t0 = time()
fitter_2t.run_nested(code="nestle", nlive=nlive, method='multi', tol=dlogz, callback=nestle.print_progress)
t1 = time()
timenestle = (t1-t0)
print("Time taken to run 'Nestle' for double thermal model is {} seconds.".format(timenestle))

# %%
# Retreive important metrics
# ==========================

logZnestle = fitter_2t.nestle.logz # value of logZ
infogainnestle1 = fitter_2t.nestle.h # value of the information gain in nats
logZerrnestle1 = np.sqrt(infogainnestle1/nlive) # estimate of the statistcal uncertainty on logZ

print("log(Z) = {} ± {}".format(logZnestle, logZerrnestle1))
print(fitter_2t.nestle.summary())

# %%
# Convert results to MCMC-like for the fitter
# ===========================================
#
# Since the fitter object was moved to legacy in Sunkit-spex, the nested 
# sampling result needs to be handled manually in some parts.

# re-scale weights to have a maximum of one
nweights = fitter_2t.nestle.weights/np.max(fitter_2t.nestle.weights)
# get the probability of keeping a sample from the weights
keepidx = np.nonzero(np.random.default_rng(seed).random(len(nweights)) < nweights)[0]
# trick the fitter object so it doesn't think fitting has happened
fitter_2t._latest_fit_run = "None"
# extract the nested sampling samples
samples = fitter_2t.nestle.samples[keepidx,:]
# define the median (50%) and 1-sigma (68.27%)
_cr = 0.6827 # sigma
mid = 0.5
# update meidan value for the spectra from the samples as well as 1-signma equivalent errors
qs = np.quantile(samples, [mid-_cr/2,mid,mid+_cr/2], axis=0)
value_and_error = [[qs[1,i], (qs[1,i]-qs[0,i], qs[2,i]-qs[1,i])] for i in range(np.shape(fitter_2t.nestle.samples)[1])]

# update the parameter table with the nested sampling results
for c, stat in enumerate(["Value", "Error"]):
    fitter_2t.params[f"T2_spectrum1",stat] = value_and_error[0][c]
    fitter_2t.params[f"EM2_spectrum1",stat] = value_and_error[1][c]
    fitter_2t.params[f"T2_spectrum2",stat] = value_and_error[0][c]
    fitter_2t.params[f"EM2_spectrum2",stat] = value_and_error[1][c]

# no fit took place so need to update the spectrum 2 pre-flare component manually
fitter_2t.params["T1_spectrum2"] = {"Value":fitter_2t.params["Value", "T1_spectrum1"]}
fitter_2t.params["EM1_spectrum2"] = {"Value":fitter_2t.params["Value", "EM1_spectrum1"]} 

# define a function to plot the samples
def plotposts(samples, labels, fixa=False, **kwargs):
    """
    Function to plot posteriors using corner.py and scipy's gaussian KDE function.
    """
    _cr = 0.6827
    mid = 0.5
    fig = corner.corner(samples, quantiles=(mid-_cr/2, mid, mid+_cr/2), labels=labels, bins=30, hist_kwargs={'density': True}, **kwargs)
    
    if fixa:
        for a in fig.axes:#.gca():
            a.xaxis.set_major_formatter(StrMethodFormatter('{x:,.1f}')) 
            a.yaxis.set_major_formatter(StrMethodFormatter('{x:,.1f}')) 
    
    return fig

# %%
# Plotting
# ********
#
# The result can now plotted.
# %%
# The corner plot of the walkers.

labels = ["T2 [MK]", "EM2 [1e46 cm^-3]"]
plotposts(fitter_2t.nestle.samples[keepidx,:], labels, fixa=False)
plt.show()

# plot the result
plt.figure(figsize=figsize)
axes, res_axes = fitter_2t.plot()
xlims, ylims = [1.6,12], [1e-1,7e3]
for a in axes:
    a.set_xlim(xlims)
    a.set_ylim(ylims)
plt.tight_layout()
plt.show()

exit()

# %%
# Triple thermal fit
# ------------------
#
# This fit will include a pre-flare component and then try to represent 
# the flare with two thermal models.
#
# We'll be using a lot of the same code as above so let's go through 
# this quicker.

# set up fitter 
fitter_3t = spectral_fitting.get_fitter_object(*filename_phas)
# set model
spectral_fitting.set_triple_thermal_model(fitter_3t)
print(fitter_3t.params)

# %%
# Setting up the parameters
# *************************

fitter_3t.params["T1_spectrum1"] = {"Status":"freeze", "Value":pre_t.value}
fitter_3t.params["EM1_spectrum1"] = {"Status":"freeze", "Value":pre_em.value*1e-46}

fitter_3t.params["T2_spectrum1"] = {"Value":7, "Bounds":(2, 8.1)}
fitter_3t.params["EM2_spectrum1"] = {"Value":5e-2, "Bounds":(1e-4, 1e-1)}

fitter_3t.params["T3_spectrum1"] = {"Status":"freeze", "Value":60, "Bounds":(6, 977)} # highest T is 977 MK
fitter_3t.params["EM3_spectrum1"] = {"Status":"freeze", "Value":1e-5, "Bounds":(1e-8, 1e-2)}

fitter_3t.params["C_spectrum1"] = "freeze"
fitter_3t.params["C_spectrum2"] = {"Status":"freeze", "Value":cb_const}

# %%
# Fitting
# *******
#
# We will fit the models separately then all together.
#
# Start by fitting the first thermal model to the lower energies.

split_e = 4
fitter_3t.energy_fitting_range = [energy_fit_range[0], split_e]
fitter_3t.fit(tol=tol)

# %%
# Now fix that lower energy model and fit the higher energies with the
# other thermal model.

fitter_3t.energy_fitting_range = [split_e, energy_fit_range[1]]
fitter_3t.params["T2_spectrum1"] = "freeze"
fitter_3t.params["EM2_spectrum1"] = "freeze"
fitter_3t.params["T3_spectrum1"] = "free"
fitter_3t.params["EM3_spectrum1"] = "free"
fitter_3t.fit(tol=tol)

# %%
# Free everything and fit the whole energy range.

fitter_3t.energy_fitting_range = energy_fit_range
fitter_3t.params["T2_spectrum1"] = "free"
fitter_3t.params["EM2_spectrum1"] = "free"
fitter_3t.fit(tol=tol)

# %%
# Plotting
# ********

# plot the result
plt.figure(figsize=figsize)
axes, res_axes = fitter_3t.plot()
y_max_lim = 1.2 * np.max(fitter_3t.data.loaded_spec_data["spectrum1"]["count_rate"])
for a in axes:
    a.set_xlim(xlims)
    a.set_ylim(ylims)
plt.tight_layout()
plt.show()

# %%
# MCMC analysis
# *************
#
# We can also easily run MCMC analysis.

mcmc_result = fitter_3t.run_mcmc(steps_per_walker=1_000)
fitter_3t.burn_mcmc = 800

# %%
# We can see the log-probability chain of the walkers.

plt.figure()
fitter_3t.plot_log_prob_chain()
plt.ylim([-280, -155])
plt.tight_layout()
plt.show()

# %%
# The corner plot of the walkers.

corner_plot = fitter_3t.corner_mcmc()
plt.tight_layout()
plt.show()

# %%
# And, of course, the final fitted result.

# plot the result
plt.figure(figsize=figsize)
axes, res_axes = fitter_3t.plot()
y_max_lim = 1.2 * np.max(fitter_3t.data.loaded_spec_data["spectrum1"]["count_rate"])
for a in axes:
    a.set_xlim(xlims)
    a.set_ylim(ylims)
plt.tight_layout()
plt.show()

# %%
# Double thermal and non-thermal fit
# ----------------------------------
#
# This fit will include a pre-flare component and then try to represent 
# the flare with one thermal and one non-thermal model.

# set up fitter 
fitter_2t1nt = spectral_fitting.get_fitter_object(*filename_phas)
# set model
spectral_fitting.set_double_thermal_single_nonthermal_model(fitter_2t1nt)
print(fitter_2t1nt.params)

# %%
# Setting up the parameters
# *************************

fitter_2t1nt.params["T1_spectrum1"] = {"Status":"freeze", "Value":pre_t.value}
fitter_2t1nt.params["EM1_spectrum1"] = {"Status":"freeze", "Value":pre_em.value*1e-46}

fitter_2t1nt.params["T2_spectrum1"] = {"Value":7, "Bounds":(pre_t.value, 9)}
fitter_2t1nt.params["EM2_spectrum1"] = {"Value":5.5e-2, "Bounds":(3e-2, 4e-1)}

fitter_2t1nt.params["total_eflux1_spectrum1"] = {"Status":"freeze", "Value":8e-3, "Bounds":(1e-4, 1e-1)}
fitter_2t1nt.params["index1_spectrum1"] = {"Status":"freeze", "Value":9, "Bounds":(2.1, 13)}
fitter_2t1nt.params["e_c1_spectrum1"] = {"Status":"freeze", "Value":7.7, "Bounds":(2, 15)}

fitter_2t1nt.params["C_spectrum1"] = "freeze"
fitter_2t1nt.params["C_spectrum2"] = {"Status":"freeze", "Value":cb_const}

# %%
# Fitting
# *******
#
# We will fit the models separately then all together.
#
# Start by fitting the first thermal model to the lower energies.

split_e = 7
fitter_2t1nt.energy_fitting_range = [energy_fit_range[0], split_e]
fitter_2t1nt.fit(tol=tol)

# %%
# Now fix that lower energy model and fit the higher energies with the
# non-thermal model.

fitter_2t1nt.energy_fitting_range = [split_e, energy_fit_range[1]]
fitter_2t1nt.params["total_eflux1_spectrum1"] = "free"
fitter_2t1nt.params["index1_spectrum1"] = "free"
fitter_2t1nt.params["e_c1_spectrum1"] = "free"
fitter_2t1nt.params["T2_spectrum1"] = "freeze"
fitter_2t1nt.params["EM2_spectrum1"] = "freeze"
fitter_2t1nt.fit(tol=tol)

# %%
# Free everything and fit the whole energy range.

fitter_2t1nt.energy_fitting_range = energy_fit_range
fitter_2t1nt.params["T2_spectrum1"] = "free"
fitter_2t1nt.params["EM2_spectrum1"] = "free"
fitter_2t1nt.fit(tol=tol)

# %%
# Plotting
# ********

# plot the result
plt.figure(figsize=figsize)
axes, res_axes = fitter_2t1nt.plot()
y_max_lim = 1.2 * np.max(fitter_2t1nt.data.loaded_spec_data["spectrum1"]["count_rate"])
for a in axes:
    a.set_xlim(xlims)
    a.set_ylim(ylims)
plt.tight_layout()
plt.show()

# %%
# MCMC analysis
# *************
#
# We can also easily run MCMC analysis.

mcmc_result = fitter_2t1nt.run_mcmc(steps_per_walker=1_000)
fitter_2t1nt.burn_mcmc = 100

# %%
# We can see the log-probability chain of the walkers.

plt.figure()
fitter_2t1nt.plot_log_prob_chain()
plt.ylim([-200, -155])
plt.tight_layout()
plt.show()

# %%
# The corner plot of the walkers.

corner_plot = fitter_2t1nt.corner_mcmc()
plt.tight_layout()
plt.show()

# %%
# And, of course, the final fitted result.

# plot the result
plt.figure(figsize=figsize)
axes, res_axes = fitter_2t1nt.plot()
y_max_lim = 1.2 * np.max(fitter_2t1nt.data.loaded_spec_data["spectrum1"]["count_rate"])
for a in axes:
    a.set_xlim(xlims)
    a.set_ylim(ylims)
plt.tight_layout()
plt.show()
