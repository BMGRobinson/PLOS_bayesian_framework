# Project Description
This repository contains a general Bayesian computational framework for the concurrent estimation of time-varying and time-invariant parameters in nonlinear stochastic dynamical systsems.

The code used to generate the results presented in the manuscript [An efficient Bayesian computation of time-varying infection rate for compartmental models] can be found in the `/framework/Examples` directory.

## Table of Contents
- [Installation](#installation)
- [Usage](#usage)
- [License](#license)


# Installation
The code is tested on Mint 18.2, Ubuntu 22.04, and various machines in the Digital Reseach Alliance of Canada consortium (currently for the machine 'Graham'). README files and scripts relevant to the compilation of the framework on these systems can be found at:  
`/framework/readme_mint182`  
`/framework/readme_ubuntu2204`  
`/framework/readme_graham`  

# Usage

Existing results can be plotted, and cases can be modified or re-run from the following subdirectories:  
`/framework/Examples/Case_SEIRD_synthetic1` Synthetic data case 1: abrupt changes in β(t)
`/framework/Examples/Case_SEIRD_synthetic2` Synthetic data case 2: gradual changes in β(t) 
`/framework/Examples/Case_SEIRD` Real Data Analysis : Public health data from Toronto, Ontario 

Within these directories, the parameter estimation and state estimation results can be plotted by running either of the following ipython notebooks:  
`/framework/Examples/Case_X/PlotResults.ipynb`  

State space models can be altered by modifying the file. Existing state spaces can be edited, or new ones may be defined following the template.  
`/framework/Examples/functions.cpp`  

Parameter estimation is performed using:  
`/framework/Examples/caseSEIRD.cfg`
`/framework/Examples/caseSEIRD_synth1.cfg`
`/framework/Examples/caseSEIRD_synth2.cfg`

The MCMC samples (prior pdf and posterior pdf) and the MAP estimate are stored in the directory  
`/framework/Examples/Case_SEIRD/chains`
`/framework/Examples/Case_SEIRD_synthetic1/chains`
`/framework/Examples/Case_SEIRD_synthetic2/chains`

Following the parameter estimation, state estimation is performed using  
`/framework/Examples/caseSEIRDse.cfg`
`/framework/Examples/caseSEIRDse_synth1.cfg`
`/framework/Examples/caseSEIRDse_synth2.cfg`

This will by default perform a single instance of state estimation, performed at the MAP estimate of the paramters, you can alternatively run state estimation without performing parameter estimation, by defning an input vector of time-invariant parameters in the .cfg file.

