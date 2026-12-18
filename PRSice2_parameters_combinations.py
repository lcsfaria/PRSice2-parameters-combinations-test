import os
from itertools import product
from configparser import ConfigParser
import argparse


def executa(x):
    print(x)
    return os.system(x)


def validPRS(command, validFile):
    if os.path.exists(validFile):
        print(f"[INFO] Existing .valid file found: {validFile}")
        print("[INFO] Running with --extract...")
        executa(f"{command} --extract {validFile}")
    else:
        print("[INFO] .valid file not found. Running PRSice first time...")
        resultado = executa(command)

        if os.path.exists(validFile):
            print(f"[INFO] .valid file generated: {validFile}")
            print("[INFO] Running PRSice again using --extract...")
            executa(f"{command} --extract {validFile}")
        else:
            print("[INFO] No .valid file generated.")
            print(f"[INFO] First execution return code: {resultado}")


def run_prsice(prisce2folder, affectAllele, otherAllele, baseGWAS, position, chrName,
    phenoFile, covColumns, covFactor, ldFile, outputFolder, name,
    phenoColumn, pValue, seedNumber, rsID, betaColumn, targetFile, threadNum,binary_trait,
    score="sum", clump_kb="250kb", clump_r2="0.500000", base_maf="EAF:0.005", maf="0.005", ld_maf="0.005",
    lower="0", upper="0.5", interval="5e-06", num_auto="22", perm="10000", missing=None, prevalence="0.005",logOR='True',
    bar_levels="0.001,0.05,0.1,0.2,0.3,0.4,0.5,1"):
    
    if logOR == 'True':
      
      flags = [
          f"{prisce2folder}",
          f"--a1 {affectAllele}",
          f"--a2 {otherAllele}",
          f"--base {baseGWAS}",
          "--beta",
          f"--binary-target {binary_trait}",
          f"--bp {position}",
          f"--chr {chrName}",
          "--clump-p 1.000000",
          "--ignore-fid",
          f"--ld {ldFile}",
          f"--out {outputFolder}/{name}",
          f"--pheno {phenoFile}",
          f"--pheno-col {phenoColumn}",
          "--print-snp",
          f"--pvalue {pValue}",
          f"--seed {seedNumber}",
          f"--snp {rsID}",
          f"--stat {betaColumn}",
          f"--target {targetFile}",
          f"--thread {threadNum}"]
          
    else: #this is for OR or BETA

      flags = [
          f"{prisce2folder}",
          f"--a1 {affectAllele}",
          f"--a2 {otherAllele}",
          f"--base {baseGWAS}",
          "--or",
          f"--binary-target {binary_trait}",
          f"--bp {position}",
          f"--chr {chrName}",
          "--clump-p 1.000000",
          "--ignore-fid",
          f"--ld {ldFile}",
          f"--out {outputFolder}/{name}",
          f"--pheno {phenoFile}",
          f"--pheno-col {phenoColumn}",
          "--print-snp",
          f"--pvalue {pValue}",
          f"--seed {seedNumber}",
          f"--snp {rsID}",
          f"--stat {betaColumn}",
          f"--target {targetFile}",
          f"--thread {threadNum}"]
          

    if covColumns:
        flags.append(f"--cov {phenoFile}")
        flags.append(f"--cov-col {covColumns}")
        if covFactor:
            flags.append(f"--cov-factor {covFactor}")
    if bar_levels:
        flags.append(f"--bar-levels {bar_levels}")
    if score:
        flags.append(f"--score {score}")
    if clump_kb:
        flags.append(f"--clump-kb {clump_kb}")
    if clump_r2:
        flags.append(f"--clump-r2 {clump_r2}")
    if base_maf:
        flags.append(f"--base-maf {base_maf}")
    if maf:
        flags.append(f"--maf {maf}")
    if ld_maf:
        flags.append(f"--ld-maf {ld_maf}")
    if lower:
        flags.append(f"--lower {lower}")
    if upper:
        flags.append(f"--upper {upper}")
    if interval:
        flags.append(f"--interval {interval}")
    if num_auto:
        flags.append(f"--num-auto {num_auto}")
    if perm:
        flags.append(f"--perm {perm}")
    if missing:
        flags.append(f"--missing {missing}")
    if prevalence and binary_trait == 'T':
        flags.append(f"--prevalence {prevalence}")

    command = " ".join(flags)
    valid_file = f"{outputFolder}/{name}.valid"
    validPRS(command, valid_file)



def parse_list(raw_str):
    return [item.strip() for item in raw_str.split(",") if item.strip()]



script_dir = os.getcwd()
config_path = os.path.join(script_dir, "PRSice2_parameters_combinations.ini")
config = ConfigParser()
config.read(config_path)


PRSice2=config.get("PATHS","prsice2")
ld_file=config.get("PATHS","ld_file")
output_folder=config.get("PATHS","output_folder")
pheno_file=config.get("PATHS","pheno_file")



cov_factor=config.get("COLUMNS","cov_factor",fallback="")
if cov_factor.lower() == "default":
    cov_factor=""
a1_column=config.get("COLUMNS","a1")
a2_column=config.get("COLUMNS","a2")
chr_column=config.get("COLUMNS","chr")
basepair_column=config.get("COLUMNS","bp")
pheno_column=config.get("COLUMNS","pheno")
pvalue_column=config.get("COLUMNS","pvalue")
rsID_column=config.get("COLUMNS","rsid")
beta_column=config.get("COLUMNS","beta")
covariates_columns=config.get("COLUMNS","covariates",fallback="")
if covariates_columns.lower() == "default":
    covariates_columns=""


seed_number=config.get("PARAMS","seed")
threads=config.get("PARAMS","threads")



run_name=config.get("DATASETS","names")

dataName=config.get("DATASETS","names")
dataName=parse_list(dataName)

target=config.get("DATASETS","targets")
target=parse_list(target)

GWASbase=config.get("DATASETS","gwas_bases")
GWASbase=parse_list(GWASbase)

binary_trait=config.get("COLUMNS",'binary_trait')


SCORES=config.get("GRID","scores",fallback="sum")
SCORES=parse_list(SCORES)

CLUMP_KBS=config.get("GRID","clump_kbs",fallback="250kb")
CLUMP_KBS=parse_list(CLUMP_KBS)

CLUMP_R2S=config.get("GRID","clump_r2s",fallback="0.500000")
CLUMP_R2S=parse_list(CLUMP_R2S)

BASE_MAFS=config.get("GRID","base_mafs",fallback="EAF:0.005")
BASE_MAFS=parse_list(BASE_MAFS)

MAFS=config.get("GRID","mafs",fallback="0.005")
MAFS=parse_list(MAFS)

LD_MAFS=config.get("GRID","ld_mafs",fallback="0.005")
LD_MAFS=parse_list(LD_MAFS)

LOWERS=config.get("GRID","lowers",fallback="5e-08")
LOWERS=parse_list(LOWERS)

UPPERS=config.get("GRID","uppers",fallback="0.5")
UPPERS=parse_list(UPPERS)

INTERVALS=config.get("GRID","intervals",fallback="5e-05")
INTERVALS=parse_list(INTERVALS)

NUM_AUTOS=config.get("GRID","num_autos",fallback="22")
NUM_AUTOS=parse_list(NUM_AUTOS)

PERMS=config.get("GRID","perms",fallback="10000")
PERMS=parse_list(PERMS)

MISSINGS=config.get("GRID","missings",fallback="default")
MISSINGS=parse_list(MISSINGS)

PREVALENCES=config.get("GRID","prevalences",fallback="0.005")
PREVALENCES=parse_list(PREVALENCES)


BAR_LEVELS=config.get("GRID","bar_levels",fallback="0.001,0.05,0.1,0.2,0.3,0.4,0.5,1")
BAR_LEVELS=[item.replace(" ","") for item in BAR_LEVELS.split(";") if item.strip()]

LOGOR=config.get("GRID", "logOR")



GRID_NAMES = ["bar_levels", "score", "clump_kb", "clump_r2", "base_maf", "maf",
              "ld_maf", "lower", "upper", "interval", "num_auto",
              "perm", "missing", "prevalence"]

GRID_VALUES = [BAR_LEVELS, SCORES, CLUMP_KBS, CLUMP_R2S, BASE_MAFS, MAFS,
               LD_MAFS, LOWERS, UPPERS, INTERVALS, NUM_AUTOS,
               PERMS, MISSINGS, PREVALENCES]

VERSIONS = {}
for idx, values in enumerate(product(*GRID_VALUES), start=1):
    # "default" = nao passa a flag
    VERSIONS[f"V{idx}"] = {n: None if v.lower() == "default" else v for n, v in zip(GRID_NAMES, values)}


for version_name, params in VERSIONS.items():
  #print("_______________________________________________________")
  print(f"\n###############{version_name}: {params}########")
  for bfile, sumstat, data_name in zip(target, GWASbase, dataName):
      run_name = f"{data_name}_{version_name}"
      run_prsice(
          PRSice2, a1_column, a2_column, sumstat, basepair_column, chr_column,
          pheno_file, covariates_columns, cov_factor, ld_file, output_folder, run_name,
          pheno_column, pvalue_column, seed_number, rsID_column, beta_column,
          bfile, threads,binary_trait,logOR=LOGOR,**params)

  print(f"\n           {version_name} Finished \n")
  print("_______________________________________________________")
  print("")