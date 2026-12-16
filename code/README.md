Code
================

This folder provides code for CORE-QTL and comparing method Spearman and Memento for simulation and real data analysis in the paper. 

## Brief introduction of `source` folder

`Spearman_Li.R` includes the function `coeQTL_li_test()` for the Spearman-based method

`CORE_QTL.R` includes the function `CORE_QTL_wls_R()` and all the supporting functions for CORE-QTL

`CORE_QTL_helper.cpp` includes all the supporting functions for Rcpp version of CORE-QTL `CORE_QTL_wls_cpp()`

## Brief introduction of `simulation` folder

`01_simulation` are R code and shell code for simulations

`02_coeQTL` are implementation of CORE-QTL, Spearman and Memento for the simulations

`03_simulation_module` and `04_simulation_module_sparse` are R code and shell code for module-level simulations

`05_coeQTL_module` are implementation of CORE-QTL, Spearman and Memento for the module-level simulations

`simulation_analysis.Rmd` include analysis for simulation output

## Brief introduction of `real_data` folder

`01_rep_ROS` and `01_rep_MIT` are code for replication analysis for different scRNA-seq data

`02_perm` are code for permutation analysis

`03_case_study` are code for case study for co-eQTL mapping with in 5 microglia-specific AD-related gene modules

`04_case_study_reactome` are code for case study for Reactome pathways

`real_data_analysis.Rmd` provide code for gene modules identification and real data output visualization.

## Brief introduction of `environment` folder

`coeQTL_combined.yml` provide the conda environment infomation for the project.