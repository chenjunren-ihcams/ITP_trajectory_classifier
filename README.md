README

# ITP_trajectory_classifier

This project is the implementation of daGOAT model-defined trinary classification presented in "**Early CBC dynamics predict platelet-recovery trajectories in hospitalized primary immune thrombocytopenia**".

## 1. SYSTEM REQUIREMENTS

Operating system that has been tested on： Microsoft Windows 10

Software version that has been tested on: R version 4.6.0 (2026-04-24)

Required R libraries: readxl == 1.5.0, e1071 == 1.7-17, xgboost == 3.2.1.1


## 2. INSTALLATION GUIDE

Not applicable.


## 3. INSTRUCTIONS

Desensitized data consist of `encoded.csv` (subjects' baseline data) and `patients.zip` (daily values of 26 hematological parameters of subjects).

Extract `./mock-up-data/patients.zip` to the `./mock-up-data/patients/`.

Set `root` on line 342 of `ITP_trajectory_classifier.R` to the absolute path of the `mock-up-data` folder under your project directory.

Run ` ITP_trajectory_classifier.R`.

daGOAT model-defined trinary classification will be stored in the data.frame `dt_training_set` and `dt_validation_set` and can be accessed using `dt_training_set$class` and `dt_validation_set$class`.

