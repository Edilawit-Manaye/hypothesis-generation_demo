import marimo

__generated_with = "0.23.8"
app = marimo.App()


@app.cell
def _():
    import os
    import subprocess
    import pandas as pd
    import numpy as np
    import urllib.request
    import tarfile
    import shutil
    from scipy.stats import hypergeom

    directories = [
        "data/raw",
        "data/phenotype",
        "data/covariates",
        "data/gene_annotation",
        "data/gene_sets",
        "output/gene_analysis",
        "output/gene_set_analysis",
        "eigenstrat"
    ]

    for directory in directories:
        os.makedirs(directory, exist_ok=True)

    print("Directory structure created successfully.")
    return os, shutil, subprocess, tarfile, urllib


@app.cell
def _(os, shutil, urllib):
    RAW_DIR = "data/raw"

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
    return (RAW_DIR,)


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
def _(RAW_DIR, os):
    pheno_files = {
        "S18_mn_Lifespan_summary_mean.tsv": "https://dgrpool.epfl.ch/phenotypes/1537",
        "S18_WolbachiaStatus_summary_mean.tsv": "https://dgrpool.epfl.ch/phenotypes/1536"
    }

    for p_file, p_url in pheno_files.items():
        p_path = os.path.join(RAW_DIR, p_file)
    
        if os.path.exists(p_path):
            print(f"{p_file} found in data/raw/.")
        else:
            print(f"Action Required: Please download {p_file}")
            print(f"  1. Go to: {p_url}")
            print(f"  2. Save the downloaded mean data as '{p_file}' in the 'data/raw/' folder.\n")
    return


if __name__ == "__main__":
    app.run()
