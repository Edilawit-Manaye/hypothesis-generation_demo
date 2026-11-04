import marimo

__generated_with = "0.23.8"
app = marimo.App()


@app.cell
def _():
    import os
    import gzip
    import json
    import re
    import subprocess
    import pandas as pd
    import numpy as np
    import urllib.request
    import tarfile
    import shutil
    from scipy.stats import hypergeom

    try:
        PROJECT_ROOT = os.path.dirname(os.path.abspath(__file__))
    except NameError:
        PROJECT_ROOT = os.getcwd()

    RAW_DIR = os.path.join(PROJECT_ROOT, "data", "raw")

    directories = [
        RAW_DIR,
        os.path.join(PROJECT_ROOT, "data", "phenotype"),
        os.path.join(PROJECT_ROOT, "data", "covariates"),
        os.path.join(PROJECT_ROOT, "data", "gene_annotation"),
        os.path.join(PROJECT_ROOT, "data", "gene_sets"),
        os.path.join(PROJECT_ROOT, "output", "gene_analysis"),
        os.path.join(PROJECT_ROOT, "output", "gene_set_analysis"),
        os.path.join(PROJECT_ROOT, "scripts")
    ]

    for directory in directories:
        os.makedirs(directory, exist_ok=True)

    print("Cell 1 executed successfully.")
    return (
        PROJECT_ROOT,
        RAW_DIR,
        gzip,
        hypergeom,
        json,
        os,
        pd,
        re,
        shutil,
        subprocess,
        tarfile,
        urllib,
    )


@app.cell
def _(RAW_DIR, os, shutil, urllib):
    urls = {
        "Drosophila_melanogaster.BDGP5.76.gtf.gz": "https://ftp.ensembl.org/pub/release-76/gtf/drosophila_melanogaster/Drosophila_melanogaster.BDGP5.76.gtf.gz",
        "DROME-mod.gaf.gz": "https://current.geneontology.org/annotations/gaf/DROME-mod.gaf.gz",
        "interpro_signatures_fb_2026_03.tsv.gz": "https://flybase.org/releases/FB2026_03/precomputed_files/genes/interpro_signatures_fb_2026_03.tsv.gz"
    }

    for filename, url in urls.items():
        filepath = os.path.join(RAW_DIR, filename)
        if os.path.exists(filepath):
            print(f"{filename} already exists. Skipping download.")
        else:
            print(f"Downloading {filename}...")
            try:
                req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)'})
                with urllib.request.urlopen(req) as response, open(filepath, 'wb') as out_file:
                    shutil.copyfileobj(response, out_file)
                print(f"Successfully downloaded {filename}")
            except Exception as e:
                print(f"Failed to download {filename}. Error: {e}")

    print("Annotation file preparation complete.")
    return


@app.cell
def _(RAW_DIR, os, subprocess, tarfile):
    geno_url = "https://zenodo.org/records/5582846/files/dgrp2.tar.gz"
    geno_tar = os.path.join(RAW_DIR, "dgrp2.tar.gz")
    geno_path = os.path.join(RAW_DIR, "dgrp2.bed")

    if not os.path.exists(geno_path):
        print("Genotype data not found. Downloading from Zenodo using curl...")
        try:
            subprocess.run(["curl", "-L", "-o", geno_tar, geno_url], check=True)

            print("Download complete. Extracting directly to data/raw/...")
            with tarfile.open(geno_tar, "r:gz") as tar:
                for member in tar.getmembers():
                    if member.name.startswith("input/"):
                        member.name = member.name.replace("input/", "")
                    if member.name:
                        tar.extract(member, path=RAW_DIR)

            os.remove(geno_tar)
            print("Genotype data extracted successfully.")
        except Exception as e:
            print(f"Failed to download/extract genotype data. Error: {e}")
            print("Please download dgrp2.tar.gz manually from https://zenodo.org/records/5582846 and extract it into the data/raw/ folder.")
    else:
        print("Genotype data (dgrp2.bed, .bim, .fam) already exists. Skipping download.")
    return


@app.cell
def _(RAW_DIR, gzip, os, urllib):
    lifespan_url = "https://dgrpool.epfl.ch/phenotypes/1537/download?s_i=0"
    lifespan_out = os.path.join(RAW_DIR, "S18_mn_Lifespan_summary_mean.tsv")

    if os.path.exists(lifespan_out):
        print(f"Lifespan phenotype already exists. Skipping download.")
    else:
        print("Downloading Lifespan phenotype from DGRPool...")
        try:
            req_life = urllib.request.Request(lifespan_url, headers={'User-Agent': 'Mozilla/5.0'})
            with urllib.request.urlopen(req_life, timeout=60) as response_life:
                content_life = response_life.read()

            if content_life.startswith(b"\x1f\x8b"):
                content_life = gzip.decompress(content_life)

            text_life = content_life.decode("utf-8-sig")
            if not text_life.strip() or text_life.lstrip().startswith("<"):
                raise ValueError("Download did not return a valid TSV file.")

            with open(lifespan_out, "w", encoding="utf-8") as f_life:
                f_life.write(text_life)

            print(f"Successfully downloaded and saved to {lifespan_out}")
            print(f"File size: {os.path.getsize(lifespan_out):,} bytes")
        except Exception as e:
            print(f"Error downloading Lifespan phenotype: {e}")
            print("Please check your internet connection or download it manually.")
    return


@app.cell
def _(RAW_DIR, gzip, json, os, pd, urllib):


    wolbachia_url = "https://dgrpool.epfl.ch/phenotypes/1536.json"
    wolbachia_out = os.path.join(RAW_DIR, "S18_WolbachiaStatus_summary_mean.tsv")

    if os.path.exists(wolbachia_out):
        print("Wolbachia phenotype already exists. Skipping download.")
    else:
        print("Downloading Wolbachia phenotype via DGRPool JSON API...")
        try:
            req_wol = urllib.request.Request(wolbachia_url, headers={'User-Agent': 'Mozilla/5.0'})
            with urllib.request.urlopen(req_wol, timeout=60) as response_wol:
                content_wol = response_wol.read()

            if content_wol.startswith(b"\x1f\x8b"):
                content_wol = gzip.decompress(content_wol)

            json_data = json.loads(content_wol.decode("utf-8"))

            original_data = json_data.get("original_data", {})
            rows = []
            for line_id, sexes in original_data.items():
                for sex, vals in sexes.items():
                    if vals:
                        rows.append({"DGRP": line_id, "sex": sex, "value": vals[0]})

            wol_df_api = pd.DataFrame(rows)
            wol_df_api.to_csv(wolbachia_out, sep="\t", index=False)

            print(f"Successfully saved to {wolbachia_out} ({len(wol_df_api)} lines).")
        except Exception as e:
            print(f"Error downloading Wolbachia phenotype: {e}")
            print("Please download it manually from https://dgrpool.epfl.ch/phenotypes/1536")
    return


@app.cell
def _(PROJECT_ROOT, RAW_DIR, os, pd):
    fam_path = os.path.join(RAW_DIR, "dgrp2.fam")
    raw_pheno_path = os.path.join(RAW_DIR, "S18_mn_Lifespan_summary_mean.tsv")
    raw_wol_path = os.path.join(RAW_DIR, "S18_WolbachiaStatus_summary_mean.tsv")

    out_pheno_path = os.path.join(PROJECT_ROOT, "data", "phenotype", "lifespan_processed.tsv")
    out_wol_path = os.path.join(PROJECT_ROOT, "data", "covariates", "wolbachia_processed.tsv")

    if not os.path.exists(raw_wol_path) or not os.path.exists(raw_pheno_path):
        print("ERROR: Missing raw phenotype or Wolbachia files in data/raw/.")
    else:
        fam_df = pd.read_csv(fam_path, sep=r"\s+", header=None)
        valid_lines = set(fam_df[1].astype(str))

        pheno_df = pd.read_csv(raw_pheno_path, sep="\t")
        pheno_df["line_id"] = pheno_df["DGRP"].apply(lambda x: f"line_{int(x.replace('DGRP_', ''))}")
        pheno_out = pd.DataFrame({
            "FID": pheno_df["line_id"],
            "IID": pheno_df["line_id"],
            "Phenotype": pheno_df["value"]
        })
        pheno_out = pheno_out[pheno_out["IID"].isin(valid_lines)]
        pheno_out.to_csv(out_pheno_path, sep="\t", index=False, header=False)

        wol_df = pd.read_csv(raw_wol_path, sep="\t")
        wol_df["line_id"] = wol_df["DGRP"].apply(lambda x: f"line_{int(x.replace('DGRP_', ''))}")
        wol_out = pd.DataFrame({
            "FID": wol_df["line_id"],
            "IID": wol_df["line_id"],
            "Wolbachia": wol_df["value"]
        })
        wol_out = wol_out[wol_out["IID"].isin(valid_lines)]
        wol_out.to_csv(out_wol_path, sep="\t", index=False, header=False)

        print(f"Formatted phenotype: {len(pheno_out)} lines.")
        print(f"Formatted Wolbachia: {len(wol_out)} lines.")
    return