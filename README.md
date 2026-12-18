# PRSice-2 Parameters Combinations Test

PRSice-2 offers numerous parameters that should be tuned according to your dataset and phenotype. This repository provides a Python script to test combinations of PRSice-2 parameters on a **training dataset**, helping you identify the parameter set that yields the highest adjusted variance explained ($R^2_{\text{adj}}$) to use in your **test/replication analysis**.

## Repository Structure

- `PRSice2_parameters_combinations.py` – Main script that generates parameter combinations and runs PRSice-2.
- `PRSice2_parameters_combinations.ini` – Configuration file where you define paths, input files, and the parameter grid to be tested.

## Prerequisites

- Python 3.x
- [PRSice-2](https://choishingwan.github.io/PRSice/) installed and accessible

## Environment Installation

conda env create -f environment.yml
conda activate prs_env

   
