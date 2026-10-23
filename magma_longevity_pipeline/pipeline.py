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
    return os, pd, shutil, subprocess, tarfile, urllib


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


@app.cell
def _(RAW_DIR, os, pd):
    fam_path = os.path.join(RAW_DIR, "dgrp2.fam")
    raw_pheno_path = os.path.join(RAW_DIR, "S18_mn_Lifespan_summary_mean.tsv")
    raw_wol_path = os.path.join(RAW_DIR, "S18_WolbachiaStatus_summary_mean.tsv")

    out_pheno_path = os.path.join("data", "phenotype", "lifespan_processed.tsv")
    out_wol_path = os.path.join("data", "covariates", "wolbachia_processed.tsv")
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


@app.cell
def _(RAW_DIR, os, pd):
    import re
    import gzip

    bim_df = pd.read_csv(os.path.join(RAW_DIR, "dgrp2.bim"), sep="\t", header=None, usecols=[0, 1])
    bim_df.columns = ["code", "snp_id"]
    bim_df["arm"] = bim_df["snp_id"].str.extract(r"^([^_]+)_")
    arm_map = {str(row["arm"]): str(row["code"]) for _, row in bim_df.drop_duplicates(subset=['arm']).iterrows()}

    gtf_path = os.path.join(RAW_DIR, "Drosophila_melanogaster.BDGP5.76.gtf.gz")
    loc_out_path = os.path.join("data", "gene_annotation", "BDGP5.gene.loc")

    gene_count = 0
    with gzip.open(gtf_path, "rt") as f_gtf, open(loc_out_path, "w") as f_loc:
        for g_line in f_gtf:
            if g_line.startswith("#"):
                continue

            g_fields = g_line.rstrip("\n").split("\t")

            if len(g_fields) < 9 or g_fields[2] != "gene":
                continue

            g_chrom = g_fields[0]

            if g_chrom not in arm_map:
                continue

            g_start = g_fields[3]
            g_end = g_fields[4]

            g_match = re.search(r'gene_id "([^"]+)"', g_fields[8])
            if g_match:
                g_id = g_match.group(1)
                g_chrom_code = arm_map[g_chrom]
                f_loc.write(f"{g_id}\t{g_chrom_code}\t{g_start}\t{g_end}\n")
                gene_count += 1

    print(f"Created {loc_out_path} with {gene_count} genes.")
    return (gzip,)


@app.cell
def _(RAW_DIR, gzip, os):
    from collections import defaultdict

    gs_out_dir = os.path.join("data", "gene_sets")

    go_dict = defaultdict(set)
    with gzip.open(os.path.join(RAW_DIR, "DROME-mod.gaf.gz"), "rt") as f_gaf:
        for gaf_line in f_gaf:
            if gaf_line.startswith("!"):
                continue
            gaf_fields = gaf_line.rstrip("\n").split("\t")
            if len(gaf_fields) < 9:
                continue

            fbgn_gaf = gaf_fields[1]
            go_term = gaf_fields[4]
            evidence_gaf = gaf_fields[6]
            aspect_gaf = gaf_fields[8]

            if not fbgn_gaf.startswith("FBgn"):
                continue
            if aspect_gaf != "P":
                continue
            if evidence_gaf in {"IEA", "ND"}:
                continue

            go_dict[go_term].add(fbgn_gaf)

    with open(os.path.join(gs_out_dir, "GO_drosophila.gs"), "w") as out_go:
        for go_term, go_genes in sorted(go_dict.items()):
            out_go.write(go_term + "\t" + "\t".join(sorted(go_genes)) + "\n")


    ipr_dict = defaultdict(set)
    with gzip.open(os.path.join(RAW_DIR, "interpro_signatures_fb_2026_03.tsv.gz"), "rt") as f_ipr:
        for ipr_line in f_ipr:
            if ipr_line.startswith("#"):
                continue
            ipr_fields = ipr_line.rstrip("\n").split("\t")
            if len(ipr_fields) < 3:
                continue

            fbgn_ipr = ipr_fields[0]
            if not fbgn_ipr.startswith("FBgn"):
                continue

            ipr_raw = ipr_fields[2]
            ipr_domain = ipr_raw.split("|")[0].strip()

            if not ipr_domain.startswith("IPR"):
                continue

            ipr_dict[ipr_domain].add(fbgn_ipr)

    with open(os.path.join(gs_out_dir, "InterPro_drosophila.gs"), "w") as out_ipr:
        for ipr_domain, ipr_genes in sorted(ipr_dict.items()):
            out_ipr.write(ipr_domain + "\t" + "\t".join(sorted(ipr_genes)) + "\n")

    print(f"Created {len(go_dict)} GO gene sets.")
    print(f"Created {len(ipr_dict)} InterPro gene sets.")
    return


@app.cell
def _(os):
    gene_sets_dir = os.path.join("data", "gene_sets")
    tor_in_path = os.path.join("config", "tor_genes.txt")
    tor_out_path = os.path.join(gene_sets_dir, "TOR_pathway.gs")

    if os.path.exists(tor_in_path):
        with open(tor_in_path, "r") as f_in, open(tor_out_path, "w") as f_out:
            tor_genes = [line.strip() for line in f_in if line.strip()]
            if tor_genes:
                f_out.write("TOR_pathway\t" + "\t".join(tor_genes) + "\n")
                print(f"Created TOR pathway gene set with {len(tor_genes)} genes.")
            else:
                print("Error: tor_genes.txt is empty.")
    else:
        print(f"Error: {tor_in_path} not found. Please create it.")
    return


@app.cell
def _(os):
    eig_dir = "eigenstrat"
    os.makedirs(eig_dir, exist_ok=True)

    convertf_path = os.path.join(eig_dir, "convertf")
    smartpca_path = os.path.join(eig_dir, "smartpca")

    if os.path.exists(convertf_path) and os.path.exists(smartpca_path):
        print("EIGENSTRAT executables (convertf, smartpca) found. Ready to run PCA.")
    else:
        print("EIGENSTRAT executables not found in the 'eigenstrat/' folder.")
        print("Please download the EIGENSOFT source code from:")
        print("https://storage.googleapis.com/broad-alkesgroup-public/EIGENSOFT/EIG-6.1.4.tar.gz")
        print("Compile it using Ubuntu (WSL) by following the official instructions.")
        print("Then, copy 'convertf' and 'smartpca' into the 'eigenstrat/' folder of this project.")
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
