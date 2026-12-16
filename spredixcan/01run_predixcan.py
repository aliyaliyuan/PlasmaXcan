#!/usr/bin/env python3
"""Run S-PrediXcan for one UKB-PPP protein (OlinkID) against one single-cell model.

Paths default to the values exported by config.sh and can be overridden by flags.
"""

import argparse
import glob
import os
import subprocess
import sys
import tempfile

import pandas as pd


def set_args():
    p = argparse.ArgumentParser(description="run s-predixcan with single cell protein prediction")
    p.add_argument("--oid", required=True, help="OlinkID, e.g. OID30771")
    p.add_argument("--cell", required=True, help="cell type (subdirectory of --model_dir), e.g. hepatocyte_interzonal")
    p.add_argument("--out_dir", required=True, help="output directory")
    p.add_argument("--gwas_dir", default=os.environ.get("GWAS_DIR", "/home/claudia/ukbio/euro_amer"))
    p.add_argument("--model_dir", default=os.environ.get("MODEL_DIR", os.path.expanduser("~/ATLAS/l-ctpred")))
    p.add_argument("--metaxcan_dir", default=os.environ.get("METAXCAN_DIR", "/usr/local/bin/MetaXcan"))
    p.add_argument("--tmp_dir", default=os.environ.get("TMP_DIR", tempfile.gettempdir()))
    return p


def main():
    args = set_args().parse_args()

    output = os.path.join(args.out_dir, f"ukb_{args.oid}_{args.cell}_predixcan_output.csv")

    # GWAS file, e.g. A1BG_P04217_OID30771_v1_Inflammation_II_combined.gz
    matches = sorted(glob.glob(os.path.join(args.gwas_dir, f"*_{args.oid}_*.gz")))
    if not matches:
        print(f"ERROR: No GWAS file found for {args.oid} in {args.gwas_dir}")
        sys.exit(1)
    if len(matches) > 1:
        print(f"WARNING: {len(matches)} GWAS files match {args.oid}; using {matches[0]}")
    gwas_file = matches[0]

    model_db_path = os.path.join(args.model_dir, args.cell, "filtered_db", "predict_db_Model_training_filtered.db")
    covariance_path = os.path.join(args.model_dir, args.cell, "filtered_db", "predict_db_Model_training_filtered.txt.gz")
    for label, path in (("Model database", model_db_path), ("Covariance file", covariance_path)):
        if not os.path.exists(path):
            print(f"ERROR: {label} not found: {path}")
            sys.exit(1)

    spredixcan = os.path.join(args.metaxcan_dir, "software", "SPrediXcan.py")
    if not os.path.exists(spredixcan):
        print(f"ERROR: SPrediXcan.py not found: {spredixcan}")
        sys.exit(1)

    print("\nRunning S-PrediXcan:")
    print(f"  OlinkID:    {args.oid}")
    print(f"  Cell Type:  {args.cell}")
    print(f"  GWAS file:  {gwas_file}")

    # The GWAS directory is read-only, so write the reformatted file to tmp_dir.
    # SNP IDs must match the model: chr1_17641_G_A_b38 (CHROM already has the "chr" prefix).
    os.makedirs(args.tmp_dir, exist_ok=True)
    fd, tmp_file = tempfile.mkstemp(prefix=f"{args.oid}_{args.cell}_", suffix=".txt", dir=args.tmp_dir)
    os.close(fd)

    try:
        df = pd.read_csv(gwas_file, sep="\t", compression="gzip")
        df["SNP"] = (df["CHROM"].astype(str) + "_" + df["GENPOS"].astype(str) + "_"
                     + df["ALLELE0"] + "_" + df["ALLELE1"] + "_b38")
        df.to_csv(tmp_file, sep="\t", index=False)
        del df

        cmd = [
            sys.executable, spredixcan,
            "--gwas_file", tmp_file,
            "--snp_column", "SNP",
            "--effect_allele_column", "ALLELE1",
            "--non_effect_allele_column", "ALLELE0",
            "--beta_column", "BETA",
            "--se_column", "SE",
            "--model_db_path", model_db_path,
            "--covariance", covariance_path,
            "--keep_non_rsid",
            "--model_db_snp_key", "rsid",
            "--throw",
            "--output_file", output,
        ]
        print("Executing S-PrediXcan...", flush=True)
        exit_code = subprocess.call(cmd)
    finally:
        if os.path.exists(tmp_file):
            os.remove(tmp_file)

    if exit_code != 0:
        print(f"ERROR: SPrediXcan.py failed with exit code {exit_code}")
        sys.exit(exit_code)

    print("\nS-PrediXcan analysis completed successfully")
    print(f"Output file: {output}")


if __name__ == "__main__":
    main()
