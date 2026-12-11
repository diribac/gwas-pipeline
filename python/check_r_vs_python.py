"""
Check that the R and Python pipelines give the same answers.
Run after both pipelines:  python python/check_r_vs_python.py
"""
import sys

import numpy as np
import pandas as pd

r = pd.read_csv("results/R_gwas_mlm_all_snps.csv")
py = pd.read_csv("results/py_gwas_mlm_all_snps.csv")

same_snps = (r["snp_id"].to_numpy() == py["snp_id"].to_numpy()).all()
max_logp_diff = np.abs(np.log10(r["p"]) - np.log10(py["p"])).max()
max_beta_diff = np.abs(r["beta"] - py["beta"]).max()

rm = pd.read_csv("results/R_model_comparison.csv").drop(columns="model")
pm = pd.read_csv("results/py_model_comparison.csv").drop(columns="model")
same_summary = np.allclose(rm.to_numpy(), pm.to_numpy(), atol=1e-3)

print(f"Same SNPs after QC:              {same_snps}")
print(f"Max difference in -log10(p):     {max_logp_diff:.2e}")
print(f"Max difference in SNP effect:    {max_beta_diff:.2e}")
print(f"Same model comparison table:     {same_summary}")

ok = same_snps and max_logp_diff < 1e-3 and max_beta_diff < 1e-4 and same_summary
print("R and Python agree." if ok else "R and Python DISAGREE.")
sys.exit(0 if ok else 1)
