Output files
================

This folder provides output from CORE-QTL and comparing method Spearman and Memento for simulation and real data analysis in the paper. 

## Brief introduction of `simulation` folder

`/sim_null_5000` provide the outputs from 5000 simulations under null ($\beta_1 = 0$)

`/sim_beta_5000` provide the outputs from 5000 simulations under alternative ($\beta_1 = 0.18 \sqrt{\Sigma_{i,11} \Sigma_{i,22}}$)

`/sim_beta3_5000` provide the outputs from 5000 simulations under alternative ($\beta_1 = 0.3 \sqrt{\Sigma_{i,11} \Sigma_{i,22}}$)

`/sim_beta5_5000` provide the outputs from 5000 simulations under alternative ($\beta_1 = 0.5 \sqrt{\Sigma_{i,11} \Sigma_{i,22}}$)

`/time` provide the computational time from each of 1000 simulations under null and alternative.

## Brief introduction of `real_data` folder

`real_data_case` provide the outputs from the case study within 5 gene modules

`real_data_perm` provide the outputs from the permutation within module 1 and 5

`real_data_rep_ROS` and `real_data_rep_MIT` provide the outputs from the replication study based on different set of scRNA-seq data

## Visualization

Both simulation and real data analysis output are further analyzed and visualized. 
`code/simulation/simulation_analysis.Rmd` provide analysis for simulation outputs, `code/real_data/real_data_analysis.Rmd` provide analysis for real data outputs.