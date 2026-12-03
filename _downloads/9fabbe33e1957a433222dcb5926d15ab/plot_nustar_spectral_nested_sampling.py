"""
========================================
NuSTAR Model Comparison: Nested Sampling
========================================

This example shows using nested sampling with X-ray spectra.

Different model combinations will be tested on the spectra:

- Double-thermal
- Triple-thermal
- Double-thermal and non-thermal

This follows on from the simultaneous fitting example.

.. note::
    The number representing the stopping criteria that estimates the 
    hyper volume not explored in detail yet is made a lot higher from 
    1e-1 (estimated 90% explored) to 9e-1 (10% explored) so less time is 
    consumed to run this example. See variable ``dlogz``.

    Moreover, the number of live-points is also reduced from something 
    useful (~1,000) to something that cuts a lot sown in computation 
    time (10). See vairable ``nlive``.

    If you want to run this example, I would change these values that 
    are defined later in the example.

For more information on the nested sampling process, see 
`Cooper et al. 2024 <https://academic.oup.com/mnras/article/529/1/702/7602410>`__ 
and Chapter 7 of `this thesis <https://theses.gla.ac.uk/83305/>`.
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
from matplotlib.ticker import StrMethodFormatter

from jdhsrpy import TEST_DATA_LOCATION, spectral_fitting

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
dlogz = 9e-1 # 5e-1#1e-1 # 90% of volume to be estimated
nlive = 10 # 100#1_000 # number of live points (think walkers from an MCMC)

print("Starting to run 'Nestle' for double thermal model representation.")
t0 = time()
fitter_2t.run_nested(code="nestle", nlive=nlive, method='multi', tol=dlogz, callback=nestle.print_progress)
t1 = time()
timenestle = (t1-t0)
print("\nTime taken to run 'Nestle' for double thermal model is {} seconds.".format(timenestle))

# %%
# Retreive important metrics
# ==========================

logZnestle_2t = fitter_2t.nestle.logz # value of logZ
infogainnestle_2t = fitter_2t.nestle.h # value of the information gain in nats
logZerrnestle_2t = np.sqrt(infogainnestle_2t/nlive) # estimate of the statistcal uncertainty on logZ

print("log(Z) = {} ± {}".format(logZnestle_2t, logZerrnestle_2t))
print(fitter_2t.nestle.summary())

# %%
# Convert results to MCMC-like for the fitter
# ===========================================
#
# Since the fitter object was moved to legacy in Sunkit-spex, the nested 
# sampling result needs to be handled manually in some parts.

def samples_and_values(fitter_obj):
    """
    Obtain samples from the nested output and median values with errors.
    """
    # re-scale weights to have a maximum of one
    nweights = fitter_obj.nestle.weights/np.max(fitter_obj.nestle.weights)
    # get the probability of keeping a sample from the weights
    keepidx = np.nonzero(np.random.default_rng(seed).random(len(nweights)) < nweights)[0]
    # trick the fitter_obj object so it doesn't think fitting has happened
    fitter_obj._latest_fit_run = "None"
    # extract the nested sampling samples
    samples = fitter_obj.nestle.samples[keepidx,:]
    # define the median (50%) and 1-sigma (68.27%)
    _cr = 0.6827 # sigma
    mid = 0.5
    # update meidan value for the spectra from the samples as well as 1-signma equivalent errors
    qs = np.quantile(samples, [mid-_cr/2,mid,mid+_cr/2], axis=0)
    v_and_e = [[qs[1,i], (qs[1,i]-qs[0,i], qs[2,i]-qs[1,i])] for i in range(np.shape(fitter_obj.nestle.samples)[1])]
    return samples, v_and_e

samples, value_and_error = samples_and_values(fitter_2t)

# update the parameter table with the nested sampling results
for c, stat in enumerate(["Value", "Error"]):
    fitter_2t.params[f"T2_spectrum1",stat] = value_and_error[0][c]
    fitter_2t.params[f"EM2_spectrum1",stat] = value_and_error[1][c]
    fitter_2t.params[f"T2_spectrum2",stat] = value_and_error[0][c]
    fitter_2t.params[f"EM2_spectrum2",stat] = value_and_error[1][c]

# no fit took place so need to update the spectrum 2 pre-flare component manually
fitter_2t.params["T1_spectrum2"] = {"Value":fitter_2t.params["Value", "T1_spectrum1"]}
fitter_2t.params["EM1_spectrum2"] = {"Value":fitter_2t.params["Value", "EM1_spectrum1"]} 

# %%
# Corner plot
# ***********
#
# The result can now plotted.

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

labels = ["T2 [MK]", "EM2 [1e46 cm^-3]"]
plotposts(samples, labels, fixa=False)
plt.show()

# %%
# Spectral plot
# *************

# plot the result
figsize = (15, 7)
plt.figure(figsize=figsize)
axes, res_axes = fitter_2t.plot()
xlims, ylims = [1.6,12], [1e-1,7e3]
for a in axes:
    a.set_xlim(xlims)
    a.set_ylim(ylims)
plt.tight_layout()
plt.show()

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
fitter_3t.energy_fitting_range = energy_fit_range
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

fitter_3t.params["T3_spectrum1"] = {"Status":"free", "Value":60, "Bounds":(6, 977)} # highest T is 977 MK
fitter_3t.params["EM3_spectrum1"] = {"Status":"free", "Value":1e-5, "Bounds":(1e-8, 1e-2)}

fitter_3t.params["C_spectrum1"] = "freeze"
fitter_3t.params["C_spectrum2"] = {"Status":"freeze", "Value":cb_const}

# %%
# Set-up and run the nested sampling
# **********************************

fitter_3t.loglikelihood  = "poisson"

print("Starting to run 'Nestle' for triple thermal model representation.")
t0 = time()
fitter_3t.run_nested(code="nestle", nlive=nlive, method='multi', tol=dlogz, callback=nestle.print_progress)
t1 = time()
timenestle = (t1-t0)
print("\nTime taken to run 'Nestle' for triple thermal model is {} seconds.".format(timenestle))

# %%
# Retreive important metrics
# ==========================

logZnestle_3t = fitter_3t.nestle.logz # value of logZ
infogainnestle_3t = fitter_3t.nestle.h # value of the information gain in nats
logZerrnestle_3t = np.sqrt(infogainnestle_3t/nlive) # estimate of the statistcal uncertainty on logZ

print("log(Z) = {} ± {}".format(logZnestle_3t, logZerrnestle_3t))
print(fitter_3t.nestle.summary())

# %%
# Convert results to MCMC-like for the fitter
# ===========================================
#
# Since the fitter object was moved to legacy in Sunkit-spex, the nested 
# sampling result needs to be handled manually in some parts.

samples, value_and_error = samples_and_values(fitter_3t)

# update the parameter table with the nested sampling results
for c, stat in enumerate(["Value", "Error"]):
    fitter_3t.params[f"T2_spectrum1",stat] = value_and_error[0][c]
    fitter_3t.params[f"EM2_spectrum1",stat] = value_and_error[1][c]
    fitter_3t.params[f"T3_spectrum1",stat] = value_and_error[2][c]
    fitter_3t.params[f"EM3_spectrum1",stat] = value_and_error[3][c]
    fitter_3t.params[f"T2_spectrum2",stat] = value_and_error[0][c]
    fitter_3t.params[f"EM2_spectrum2",stat] = value_and_error[1][c]
    fitter_3t.params[f"T3_spectrum2",stat] = value_and_error[2][c]
    fitter_3t.params[f"EM3_spectrum2",stat] = value_and_error[3][c]

# no fit took place so need to update the spectrum 2 pre-flare component manually
fitter_3t.params["T1_spectrum2"] = {"Value":fitter_3t.params["Value", "T1_spectrum1"]}
fitter_3t.params["EM1_spectrum2"] = {"Value":fitter_3t.params["Value", "EM1_spectrum1"]} 

# %%
# Corner plot
# ***********
#
# The result can now plotted.

labels = ["T2 [MK]", "EM2 [1e46 cm^-3]", "T3 [MK]", "EM3 [1e46 cm^-3]"]
plotposts(samples, labels, fixa=False)
plt.show()

# %%
# Spectral plot
# *************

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
fitter_2t1nt.energy_fitting_range = energy_fit_range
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

fitter_2t1nt.params["total_eflux1_spectrum1"] = {"Status":"free", "Value":8e-3, "Bounds":(1e-4, 1e-1)}
fitter_2t1nt.params["index1_spectrum1"] = {"Status":"free", "Value":9, "Bounds":(2.1, 13)}
fitter_2t1nt.params["e_c1_spectrum1"] = {"Status":"free", "Value":7.7, "Bounds":(2, 15)}

fitter_2t1nt.params["C_spectrum1"] = "freeze"
fitter_2t1nt.params["C_spectrum2"] = {"Status":"freeze", "Value":cb_const}

# %%
# Set-up and run the nested sampling
# **********************************

fitter_2t1nt.loglikelihood  = "poisson"

print("Starting to run 'Nestle' for double thermal, single non-thermal model representation.")
t0 = time()
fitter_2t1nt.run_nested(code="nestle", nlive=nlive, method='multi', tol=dlogz, callback=nestle.print_progress)
t1 = time()
timenestle = (t1-t0)
print("\nTime taken to run 'Nestle' for double thermal, single non-thermal model is {} seconds.".format(timenestle))

# %%
# Retreive important metrics
# ==========================

logZnestle_2t1nt = fitter_2t1nt.nestle.logz # value of logZ
infogainnestle_2t1nt = fitter_2t1nt.nestle.h # value of the information gain in nats
logZerrnestle_2t1nt = np.sqrt(infogainnestle_2t1nt/nlive) # estimate of the statistcal uncertainty on logZ

print("log(Z) = {} ± {}".format(logZnestle_2t1nt, logZerrnestle_2t1nt))
print(fitter_2t1nt.nestle.summary())

# %%
# Convert results to MCMC-like for the fitter
# ===========================================
#
# Since the fitter object was moved to legacy in Sunkit-spex, the nested 
# sampling result needs to be handled manually in some parts.

samples, value_and_error = samples_and_values(fitter_2t1nt)

# update the parameter table with the nested sampling results
for c, stat in enumerate(["Value", "Error"]):
    fitter_2t1nt.params[f"T2_spectrum1",stat] = value_and_error[0][c]
    fitter_2t1nt.params[f"EM2_spectrum1",stat] = value_and_error[1][c]
    fitter_2t1nt.params[f"total_eflux1_spectrum1",stat] = value_and_error[2][c]
    fitter_2t1nt.params[f"index1_spectrum1",stat] = value_and_error[3][c]
    fitter_2t1nt.params[f"e_c1_spectrum1",stat] = value_and_error[4][c]
    fitter_2t1nt.params[f"T2_spectrum2",stat] = value_and_error[0][c]
    fitter_2t1nt.params[f"EM2_spectrum2",stat] = value_and_error[1][c]
    fitter_2t1nt.params[f"total_eflux1_spectrum2",stat] = value_and_error[2][c]
    fitter_2t1nt.params[f"index1_spectrum2",stat] = value_and_error[3][c]
    fitter_2t1nt.params[f"e_c1_spectrum2",stat] = value_and_error[4][c]

# no fit took place so need to update the spectrum 2 pre-flare component manually
fitter_2t1nt.params["T1_spectrum2"] = {"Value":fitter_2t1nt.params["Value", "T1_spectrum1"]}
fitter_2t1nt.params["EM1_spectrum2"] = {"Value":fitter_2t1nt.params["Value", "EM1_spectrum1"]} 

# %%
# Corner plot
# ***********
#
# The result can now plotted.

labels = ["T2 [MK]", "EM2 [1e46 cm^-3]", "F_e [e/s]", "Delta", "E_c [keV]"]
plotposts(samples, labels, fixa=False)
plt.show()

# %%
# Spectral plot
# *************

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
# Results
# -------
#
# I have generally called the three scenarios above in terms of how each 
# represents the higher energy emission. Therefore, the double thermal 
# is the "null" hypothesis/scenario, triply thermal is representing the 
# higher energy emission with a thermal model, and the final with a 
# non-thermal model.

# %%
# Evidences
# *********

plt.figure(figsize=figsize, layout="constrained")
row_labels = (
    "Null",
    "Thermal",
    "Non-thermal",
    )
column_labels = (
    "Model",
    "Propbability, ln(Z)",
    "Information, H",
    )
model_names = (
    "Thermal + Thermal",
    "Thermal + Thermal + Thermal",
    "Thermal + Thermal + Non-thermal",
    )
lnzs = (f"{v:.2f} +/- {e:.2f}" for (v,e) in zip([logZnestle_2t, logZnestle_3t, logZnestle_2t1nt], [logZerrnestle_2t, logZerrnestle_3t, logZerrnestle_2t1nt]))
info = (f"{h:.2f}" for h in [infogainnestle_2t, infogainnestle_3t, infogainnestle_2t1nt])
cell_text = [(m, l, i) for (m, l, i) in zip(model_names, lnzs, info)]
plt.axis("off")
plt.table(
    cellText=cell_text,
    cellColours=None,
    cellLoc="center",
    rowLabels=row_labels,
    rowColours=None,
    colLabels=column_labels,
    colColours=None,
    colLoc="center",
    bbox=[0, 0, 1, 1],
    fontsize=30,
)
plt.show()

# %%
# Bayes factors
# *************
#
# This is the interesting part. We can compare the nested sampling 
# results of the evidence to `Kass \& Raftery 1995 <https://www.jstor.org/stable/2291091?seq=2>`__.
#
# We want to look at the Bayes Factor as this tells us how much more 
# likely one model's representation is over another.
#
# Now, since the number of live-points and stopping criterion don't make 
# much sense here these values won't be very useful but this does show 
# the process of obtaining a result.

kass_and_raftery_1995_lnbf = {
    "No preference": (0, 1),
    "Positive": (1, 3),
    "Strong": (3, 5),
    "Very strong": (5, np.inf),
    }

def find_confidence(lnbf, table=kass_and_raftery_1995_lnbf):
    if lnbf<0:
        return f"Inverse {find_confidence(-lnbf, table=table)}"
    for k, v in table.items():
        if (v[0]<lnbf) and (lnbf<=v[1]):
            return k

plt.figure(figsize=figsize, layout="constrained")
row_labels = (
    "Thermal-to-Null",
    "Non-thermal-to-null",
    "Non-thermal-to-Thermal",
    )
column_labels = (
    "ln(Bayes Factor)",
    "Bayes Factor",
    "Confidence",
    )
bfs_calc = (
    logZnestle_3t-logZnestle_2t,
    logZnestle_2t1nt-logZnestle_2t,
    logZnestle_2t1nt-logZnestle_3t,
    )
bfs_errcalc = (
    np.sqrt((logZerrnestle_3t)**2+(logZerrnestle_2t)**2),
    np.sqrt((logZerrnestle_2t1nt)**2+(logZerrnestle_2t)**2),
    np.sqrt((logZerrnestle_2t1nt)**2+(logZerrnestle_3t)**2),
    )
lnbfs = (f"{v:.2f} +/- {e:.2f}" for (v,e) in zip(bfs_calc, bfs_errcalc))
bfs = (f"{np.e**b:.2f}" for b in bfs_calc)
confidence = [find_confidence(lnbf) for lnbf in bfs_calc]
cell_text = [(b, l, i) for (b, l, i) in zip(lnbfs, bfs, confidence)]
plt.axis("off")
plt.table(
    cellText=cell_text,
    cellColours=None,
    cellLoc="center",
    rowLabels=row_labels,
    rowColours=None,
    colLabels=column_labels,
    colColours=None,
    colLoc="center",
    bbox=[0, 0, 1, 1],
    fontsize=30,
)
plt.show()

# %%
# Another way to visualise this is to plot it.

plt.figure(figsize=figsize)
plt.plot(np.arange(len(bfs_calc)), bfs_calc, ls="", marker="o", ms=8, c="red")
plt.xlim([-0.5, 2.5])
ymax = np.max([6, 1.1*np.max(bfs_calc)])
plt.ylim([0, ymax])
ax = plt.gca()
ax.axhspan(*kass_and_raftery_1995_lnbf["Positive"], facecolor='green', alpha=0.3)
ax.axhspan(*kass_and_raftery_1995_lnbf["Strong"], facecolor='green', alpha=0.6)
ax.axhspan(kass_and_raftery_1995_lnbf["Very strong"][0], ymax, facecolor='green', alpha=0.9)
plt.annotate("No preference", (-0.4, np.mean(kass_and_raftery_1995_lnbf["No preference"])))
plt.annotate("Positive", (-0.4, np.mean(kass_and_raftery_1995_lnbf["Positive"])))
plt.annotate("Strong", (-0.4, np.mean(kass_and_raftery_1995_lnbf["Strong"])))
plt.annotate("Very strong", (-0.4, kass_and_raftery_1995_lnbf["Very strong"][0]+1))
ax.set_xticks(range(len(row_labels)), labels=row_labels)
plt.ylabel("ln(Bayes Factor)")
plt.xlabel("Comparison")
plt.show()
