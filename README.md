# PRSice-2 Parameters Combinations Test

PRSice-2 offers numerous parameters that should be tuned according to your dataset and phenotype. This repository provides a Python script to test combinations of PRSice-2 parameters on a **training dataset**, helping you identify the parameter set that yields the highest adjusted variance explained ($R^2_{\text{adj}}$) to use in your **test/replication analysis**.

## Repository Structure

- `PRSice2_parameters_combinations.py` – Main script that generates parameter combinations and runs PRSice-2.
- `PRSice2_parameters_combinations.ini` – Configuration file where you define paths, input files, and the parameter grid to be tested.
- `environment.yml` – Conda environment specification with all required dependencies.

## Prerequisites

- Python 3.x (or Conda)
- [PRSice-2](https://choishingwan.github.io/PRSice/) installed and accessible

## Environment Installation with conda

Create and activate the Conda environment:

```bash
conda env create -f environment.yml
conda activate prs_env
```

## Configuration (`.ini` file)

Edit `PRSice2_parameters_combinations.ini` to match your environment, datasets, and desired parameter grid.

> **Note on multiple datasets:** You can test more than one dataset at the same time as long as they share the same LD panel. To do so, provide comma-separated values in `names`, `targets`, and `gwas_bases` in the **exact same order**.

> `[GRID]` combinations:** Every parameter listed in `[GRID]` (except `bar_levels`) is tested independently across all possible combinations. Each value will generate a separate PRSice-2 run combined with all other parameter values in the grid. `bar_levels` is passed as a single list to PRSice-2, since PRSice-2 evaluates all bar levels simultaneously within each run.

```ini
[PATHS]
prsice2 = /home/programs/PRSice2/PRSice_linux
ld_file = /home/LD_ToSet1_All_CHR_only_SNVs_dbSNP
pheno_file = /home/covar_PRS.tsv
output_folder = /home/Set1

[DATASETS]
names = Set1_test
#bfile target data
targets =/home/Set1_All_Chr_merged_filtered_harmonized
#gwas correspondting to the targed data
gwas_bases = /home/Sumstat_ToSet1_merged_sumstats.txt

[COLUMNS]
a1 = effect_allele
a2 = other_allele
bp = pos
chr = chr
pheno = status
pvalue = p-value
beta = beta
rsid = rsid
#you can leave it blank cov_factor and covariates if you don't want to use this infos
cov_factor = SEX
covariates = AGE,SEX,@PC[1-10]
binary_trait = T

[PARAMS]
threads = 10
seed = 11

[GRID] 
#to indicatin if is OR or Beta (logOR)
logOR = True
scores = sum, avg, std, con-std
#to run --missing default,you shou pass "default" 
missings = default,set_zero, center
clump_kbs = 250kb,100kb
clump_r2s = 0.500000,0.200000
base_mafs = EAF:0.005
mafs = 0.005
ld_mafs = 0.005
lowers = 0
uppers = 0.5
intervals = 5e-06
num_autos = 22
perms = 10000
prevalences = 0.005
# PRSice-2 evaluates all bar_levels simultaneously, so these are not tested individually
bar_levels = 0.001,0.05,0.1,0.2,0.3,0.4,0.5,1
```

## Usage

After configuring the `.ini` file and activating the environment, run:

```bash
python PRSice2_parameters_combinations.py
```
