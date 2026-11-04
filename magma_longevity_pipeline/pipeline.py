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


@app.cell
def _(PROJECT_ROOT, RAW_DIR, gzip, os, pd, re):


    bim_df = pd.read_csv(os.path.join(RAW_DIR, "dgrp2.bim"), sep="\t", header=None, usecols=[0, 1])
    bim_df.columns = ["code", "snp_id"]
    bim_df["arm"] = bim_df["snp_id"].str.extract(r"^([^_]+)_")
    arm_map = {str(row["arm"]): str(row["code"]) for _, row in bim_df.drop_duplicates(subset=['arm']).iterrows()}

    gtf_path = os.path.join(RAW_DIR, "Drosophila_melanogaster.BDGP5.76.gtf.gz")
    loc_out_path = os.path.join(PROJECT_ROOT,"data", "gene_annotation", "BDGP5.gene.loc")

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
    return


@app.cell
def _(PROJECT_ROOT, RAW_DIR, gzip, os):
    from collections import defaultdict

    gs_out_dir = os.path.join(PROJECT_ROOT,"data", "gene_sets")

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
def _(PROJECT_ROOT, os):
    gene_sets_dir = os.path.join(PROJECT_ROOT,"data", "gene_sets")
    tor_in_path = os.path.join(PROJECT_ROOT,"config", "tor_genes.txt")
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
def _(PROJECT_ROOT, RAW_DIR, os, pd):
    def to_wsl_path(win_path):
        abs_path = os.path.abspath(win_path)
        return abs_path.replace("\\", "/").replace("C:", "/mnt/c")

    eig_pheno_df = pd.read_csv(os.path.join(PROJECT_ROOT, "data", "phenotype", "lifespan_processed.tsv"), sep="\t", header=None)
    valid_ids = sorted(set(eig_pheno_df[1].astype(str)))

    ind_out = os.path.join(RAW_DIR, "dgrp2_197_manual.ind")
    with open(ind_out, "w") as f_ind:
        for l_id in valid_ids:
            f_ind.write(f"{l_id}\tF\tDGRP\n")

    bim_in = os.path.join(RAW_DIR, "dgrp2.bim")
    bim_out = os.path.join(RAW_DIR, "dgrp2_clean.bim")
    if not os.path.exists(bim_out):
        eig_bim_df = pd.read_csv(bim_in, sep="\t", header=None)
        eig_bim_df[4] = eig_bim_df[4].astype(str).str[0]
        eig_bim_df[5] = eig_bim_df[5].astype(str).str[0]
        eig_bim_df.to_csv(bim_out, sep="\t", index=False, header=False)

    scripts_dir = os.path.join(PROJECT_ROOT, "scripts")
    os.makedirs(scripts_dir, exist_ok=True)
    evec_file = os.path.join(PROJECT_ROOT, "data", "covariates", "dgrp2.evec")

    par_conv = os.path.join(scripts_dir, "par.convertf.txt")
    with open(par_conv, "w") as f_conv:
        f_conv.write(f"genotypename: {to_wsl_path(os.path.join(RAW_DIR, 'dgrp2.bed'))}\n")
        f_conv.write(f"snpname: {to_wsl_path(bim_out)}\n")
        f_conv.write(f"indivname: {to_wsl_path(ind_out)}\n")
        f_conv.write("outputformat: EIGENSTRAT\n")
        f_conv.write(f"genotypeoutname: {to_wsl_path(os.path.join(RAW_DIR, 'dgrp2.geno'))}\n")
        f_conv.write(f"snpoutname: {to_wsl_path(os.path.join(RAW_DIR, 'dgrp2.snp'))}\n")
        f_conv.write(f"indivoutname: {to_wsl_path(os.path.join(RAW_DIR, 'dgrp2.ind'))}\n")

    par_pca = os.path.join(scripts_dir, "par.smartpca.txt")
    with open(par_pca, "w") as f_pca:
        f_pca.write(f"genotypename: {to_wsl_path(os.path.join(RAW_DIR, 'dgrp2.geno'))}\n")
        f_pca.write(f"snpname: {to_wsl_path(os.path.join(RAW_DIR, 'dgrp2.snp'))}\n")
        f_pca.write(f"indivname: {to_wsl_path(os.path.join(RAW_DIR, 'dgrp2.ind'))}\n")
        f_pca.write(f"evecoutname: {to_wsl_path(evec_file)}\n")
        f_pca.write(f"evaloutname: {to_wsl_path(os.path.join(PROJECT_ROOT, 'data', 'covariates', 'dgrp2.eval'))}\n")
        f_pca.write("numoutevec: 4\nnumoutlieriter: 0\noutliermode: 0\n")

    print("EIGENSTRAT input files and parameter files generated successfully.")
    return (evec_file,)


@app.cell
def _(PROJECT_ROOT, evec_file, os, pd):
    covar_out = os.path.join(PROJECT_ROOT,"data", "covariates", "covariates_all.tsv")

    if not os.path.exists(evec_file):
        print("Action Required: Population PCs (.evec) not found.")
        print("Please open your Ubuntu terminal, navigate to this folder, and run: bash setup_pca.sh")
    else:
        print("Population PCs found. Merging with Wolbachia data...")

        evec_merge_df = pd.read_csv(evec_file, sep=r"\s+", skiprows=1, header=None, usecols=[0, 1, 2, 3, 4])
        evec_merge_df.columns = ["IID", "PC1", "PC2", "PC3", "PC4"]

        wol_merge_path = os.path.join(PROJECT_ROOT,"data", "covariates", "wolbachia_processed.tsv")
        wol_merge_df = pd.read_csv(wol_merge_path, sep="\t", header=None, names=["FID", "IID", "Wolbachia"])

        final_covar = pd.merge(wol_merge_df, evec_merge_df, on="IID")
        final_covar.to_csv(covar_out, sep="\t", index=False, header=False)

        print(f"Successfully created {covar_out} with {len(final_covar)} lines.")
    return


@app.cell
def _(PROJECT_ROOT, RAW_DIR, os, subprocess):
    possible_paths = [
        os.path.join(PROJECT_ROOT, "magma", "magma.exe"),
        os.path.join(PROJECT_ROOT, "magma", "magma"),
        os.path.join(PROJECT_ROOT, "magma.exe"),
        os.path.join(PROJECT_ROOT, "magma")
    ]

    magma_exe = None
    for p in possible_paths:
        if os.path.exists(p):
            magma_exe = os.path.abspath(p)
            break

    if magma_exe is None:
        print("Error: MAGMA executable not found. Please ensure the 'magma' folder is inside 'magma_longevity_pipeline'.")
    else:
        print(f"Found MAGMA executable at: {magma_exe}")

        snp_loc_path = os.path.join(RAW_DIR, "dgrp2.bim")
        gene_loc_std = os.path.join(PROJECT_ROOT, "data", "gene_annotation", "BDGP5.gene.loc")
        gene_loc_5kb = os.path.join(PROJECT_ROOT, "data", "gene_annotation", "BDGP5_5kb.gene.loc")

        out_annot_dir = os.path.join(PROJECT_ROOT, "output", "gene_analysis")
        os.makedirs(out_annot_dir, exist_ok=True)

        if not os.path.exists(gene_loc_5kb):
            print("Generating ±5kb gene location file...")
            with open(gene_loc_std, "r") as f_in_annot, open(gene_loc_5kb, "w") as f_out_annot:
                for line in f_in_annot:
                    parts = line.strip().split("\t")
                    if len(parts) == 4:
                        gene_id, chrom, start, end = parts
                        start_5kb = max(1, int(start) - 5000)
                        end_5kb = int(end) + 5000
                        f_out_annot.write(f"{gene_id}\t{chrom}\t{start_5kb}\t{end_5kb}\n")
        else:
            print("±5kb gene location file already exists. Skipping generation.")

        annot_out_std = os.path.join(out_annot_dir, "step1_std")
        annot_out_5kb = os.path.join(out_annot_dir, "step1_5kb")

        print("Running MAGMA Annotation (Standard)...")
        cmd_std = [
            magma_exe, "--annotate", 
            "--snp-loc", snp_loc_path, 
            "--gene-loc", gene_loc_std, 
            "--out", annot_out_std
        ]
        result_std = subprocess.run(cmd_std, capture_output=True, text=True)

        if result_std.returncode == 0:
            print("Standard annotation complete.")
        else:
            print("Error in standard annotation:\n", result_std.stderr)

        print("Running MAGMA Annotation (±5kb)...")
        cmd_5kb = [
            magma_exe, "--annotate", 
            "--snp-loc", snp_loc_path, 
            "--gene-loc", gene_loc_5kb, 
            "--out", annot_out_5kb
        ]
        result_5kb = subprocess.run(cmd_5kb, capture_output=True, text=True)

        if result_5kb.returncode == 0:
            print("±5kb annotation complete.")
        else:
            print("Error in ±5kb annotation:\n", result_5kb.stderr)
    return (magma_exe,)


@app.cell
def _(PROJECT_ROOT, magma_exe, os, subprocess):
    # Define inputs
    pheno_path_gene = os.path.join(PROJECT_ROOT, "data", "phenotype", "lifespan_processed.tsv")
    covar_path_gene = os.path.join(PROJECT_ROOT, "data", "covariates", "covariates_all.tsv")
    bfile_prefix = os.path.join(PROJECT_ROOT, "data", "raw", "dgrp2")

    gene_annot_std = os.path.join(PROJECT_ROOT, "output", "gene_analysis", "step1_std.genes.annot.txt")
    gene_annot_5kb = os.path.join(PROJECT_ROOT, "output", "gene_analysis", "step1_5kb.genes.annot.txt")

    out_gene_std = os.path.join(PROJECT_ROOT, "output", "gene_analysis", "step2_std")
    out_gene_5kb = os.path.join(PROJECT_ROOT, "output", "gene_analysis", "step2_5kb")

    # 1. Run Standard Gene Analysis
    if not os.path.exists(out_gene_std + ".genes.raw"):
        print("Starting MAGMA Gene Analysis (Standard)...")
        cmd_gene_std = [
            magma_exe, "--bfile", bfile_prefix,
            "--gene-annot", gene_annot_std,
            "--pheno", f"file={pheno_path_gene}",
            "--covar", f"file={covar_path_gene}",
            "--out", out_gene_std
        ]
        result_gene_std = subprocess.run(cmd_gene_std, capture_output=True, text=True)

        if result_gene_std.returncode == 0:
            print("Standard Gene Analysis complete.")
        else:
            print("Error in Standard Gene Analysis:\n", result_gene_std.stderr)
    else:
        print("Standard Gene Analysis output found. Skipping.")

    # 2. Run ±5kb Gene Analysis
    if not os.path.exists(out_gene_5kb + ".genes.raw"):
        print("\nStarting MAGMA Gene Analysis (±5kb)...")
        cmd_gene_5kb = [
            magma_exe, "--bfile", bfile_prefix,
            "--gene-annot", gene_annot_5kb,
            "--pheno", f"file={pheno_path_gene}",
            "--covar", f"file={covar_path_gene}",
            "--out", out_gene_5kb
        ]
        result_gene_5kb = subprocess.run(cmd_gene_5kb, capture_output=True, text=True)

        if result_gene_5kb.returncode == 0:
            print("±5kb Gene Analysis complete.")
        else:
            print("Error in ±5kb Gene Analysis:\n", result_gene_5kb.stderr)
    else:
        print("\n±5kb Gene Analysis output found. Skipping.")
    return


@app.cell
def _(PROJECT_ROOT, magma_exe, os, subprocess):
    gsa_out_dir = os.path.join(PROJECT_ROOT, "output", "gene_set_analysis")
    os.makedirs(gsa_out_dir, exist_ok=True)

    raw_std = os.path.join(PROJECT_ROOT, "output", "gene_analysis", "step2_std.genes.raw")
    raw_5kb = os.path.join(PROJECT_ROOT, "output", "gene_analysis", "step2_5kb.genes.raw")

    gs_go = os.path.join(PROJECT_ROOT, "data", "gene_sets", "GO_drosophila.gs")
    gs_ipr = os.path.join(PROJECT_ROOT, "data", "gene_sets", "InterPro_drosophila.gs")
    gs_tor = os.path.join(PROJECT_ROOT, "data", "gene_sets", "TOR_pathway.gs")

    runs = [
        ("GO_std", raw_std, gs_go),
        ("InterPro_std", raw_std, gs_ipr),
        ("TOR_std", raw_std, gs_tor),
        ("GO_5kb", raw_5kb, gs_go),
        ("InterPro_5kb", raw_5kb, gs_ipr),
        ("TOR_5kb", raw_5kb, gs_tor)
    ]

    for run_name, r_file, gs_file in runs:
        out_prefix = os.path.join(gsa_out_dir, run_name)
        expected_out = out_prefix + ".gsa.out.txt"

        if os.path.exists(expected_out):
            print(f"{run_name} output found. Skipping.")
            continue

        print(f"Running Gene-Set Analysis: {run_name}...")
        cmd_gsa = [
            magma_exe,
            "--gene-results", r_file,
            "--set-annot", gs_file,
            "--out", out_prefix
        ]

        result_gsa = subprocess.run(cmd_gsa, capture_output=True, text=True)

        if result_gsa.returncode == 0:
            print(f"{run_name} complete.")
        else:
            print(f"Error in {run_name}:\n", result_gsa.stderr)

    print("\nAll Gene-Set Analyses are complete!")
    return


@app.cell
def _(PROJECT_ROOT, os, pd):
    std_genes_file = os.path.join(PROJECT_ROOT,"output", "gene_analysis", "step2_std.genes.out.txt")
    std_genes_df = pd.read_csv(std_genes_file, sep=r"\s+")

    print(f"Total genes analyzed (Standard Window): {len(std_genes_df)}")

    top_15_std = std_genes_df.sort_values("P", ascending=True).head(15)
    print("\nTop 15 Genes (Standard Window):")
    print(top_15_std[["GENE", "CHR", "NSNPS", "ZSTAT", "P"]].to_string(index=False))
    return


@app.cell
def _(PROJECT_ROOT, os, pd):
    kb_genes_file = os.path.join(PROJECT_ROOT,"output", "gene_analysis", "step2_5kb.genes.out.txt")
    kb_genes_df = pd.read_csv(kb_genes_file, sep=r"\s+")

    print(f"Total genes analyzed (±5kb Window): {len(kb_genes_df)}")

    top_15_kb = kb_genes_df.sort_values("P", ascending=True).head(15)
    print("\nTop 15 Genes (±5kb Window):")
    print(top_15_kb[["GENE", "CHR", "NSNPS", "ZSTAT", "P"]].to_string(index=False))
    return


@app.cell
def _(PROJECT_ROOT, os, pd):
    go_std_path = os.path.join(PROJECT_ROOT,"output", "gene_set_analysis", "GO_std.gsa.out.txt")
    go_std_df = pd.read_csv(go_std_path, sep=r"\s+", comment="#")

    print(f"Total GO gene sets analyzed (Standard Window): {len(go_std_df)}")

    go_std_top = go_std_df.sort_values("P", ascending=True).head(15)
    print("\nTop 15 GO Gene Sets (Standard Window):")
    print(go_std_top[["VARIABLE", "NGENES", "BETA", "P"]].to_string(index=False))
    return


@app.cell
def _(PROJECT_ROOT, os, pd):
    go_kb_path = os.path.join(PROJECT_ROOT,"output", "gene_set_analysis", "GO_5kb.gsa.out.txt")
    go_kb_df = pd.read_csv(go_kb_path, sep=r"\s+", comment="#")

    print(f"Total GO gene sets analyzed (±5kb Window): {len(go_kb_df)}")

    go_kb_top = go_kb_df.sort_values("P", ascending=True).head(15)
    print("\nTop 15 GO Gene Sets (±5kb Window):")
    print(go_kb_top[["VARIABLE", "NGENES", "BETA", "P"]].to_string(index=False))
    return


@app.cell
def _(PROJECT_ROOT, os, pd):
    interpro_std_path = os.path.join(PROJECT_ROOT,"output", "gene_set_analysis", "InterPro_std.gsa.out.txt")
    interpro_std_df = pd.read_csv(interpro_std_path, sep=r"\s+", comment="#")

    print(f"Total InterPro gene sets analyzed (Standard Window): {len(interpro_std_df)}")

    interpro_std_top = interpro_std_df.sort_values("P", ascending=True).head(15)
    print("\nTop 15 InterPro Gene Sets (Standard Window):")
    print(interpro_std_top[["VARIABLE", "NGENES", "BETA", "P"]].to_string(index=False))
    return


@app.cell
def _(PROJECT_ROOT, os, pd):
    interpro_kb_path = os.path.join(PROJECT_ROOT,"output", "gene_set_analysis", "InterPro_5kb.gsa.out.txt")
    interpro_kb_df = pd.read_csv(interpro_kb_path, sep=r"\s+", comment="#")

    print(f"Total InterPro gene sets analyzed (±5kb Window): {len(interpro_kb_df)}")

    interpro_kb_top = interpro_kb_df.sort_values("P", ascending=True).head(15)
    print("\nTop 15 InterPro Gene Sets (±5kb Window):")
    print(interpro_kb_top[["VARIABLE", "NGENES", "BETA", "P"]].to_string(index=False))
    return


@app.cell
def _(PROJECT_ROOT, os, pd):
    tor_std_path = os.path.join(PROJECT_ROOT,"output", "gene_set_analysis", "TOR_std.gsa.out.txt")
    tor_std_df = pd.read_csv(tor_std_path, sep=r"\s+", comment="#")

    print(f"Total TOR gene sets analyzed (Standard Window): {len(tor_std_df)}")

    print("\nTOR Pathway Gene Set Result (Standard Window):")
    print(tor_std_df[["VARIABLE", "NGENES", "BETA", "P"]].to_string(index=False))
    return


@app.cell
def _(PROJECT_ROOT, os, pd):
    tor_kb_path = os.path.join(PROJECT_ROOT,"output", "gene_set_analysis", "TOR_5kb.gsa.out.txt")
    tor_kb_df = pd.read_csv(tor_kb_path, sep=r"\s+", comment="#")

    print(f"Total TOR gene sets analyzed (±5kb Window): {len(tor_kb_df)}")

    print("\nTOR Pathway Gene Set Result (±5kb Window):")
    print(tor_kb_df[["VARIABLE", "NGENES", "BETA", "P"]].to_string(index=False))
    return


@app.cell
def _(PROJECT_ROOT, hypergeom, os, pd):
    hyper_df = pd.read_csv(os.path.join(PROJECT_ROOT, "output", "gene_analysis", "step2_5kb.genes.out.txt"), sep=r"\s+")
    top_100_set = set(hyper_df.sort_values("P", ascending=True).head(100)["GENE"])

    tor_file_path = os.path.join(PROJECT_ROOT, "config", "tor_genes.txt")
    with open(tor_file_path, "r") as f_tor_read:
        tor_genes_set = set([line.strip() for line in f_tor_read if line.strip()])

    hyp_M = len(hyper_df)
    hyp_n = len(tor_genes_set)
    hyp_N = 100
    hyp_overlap_genes = top_100_set.intersection(tor_genes_set)
    hyp_k = len(hyp_overlap_genes)

    tor_p_value = hypergeom.sf(hyp_k - 1, hyp_M, hyp_n, hyp_N)
    return hyp_M, hyp_N, hyp_k, hyp_n, hyp_overlap_genes, tor_p_value


@app.cell
def _(hyp_M, hyp_N, hyp_k, hyp_n, hyp_overlap_genes, tor_p_value):
    print("TOR Pathway Hypergeometric Test (Paper Replication)")
    print("-" * 50)
    print(f"Total genes tested (M): {hyp_M}")
    print(f"Total TOR genes (n):    {hyp_n}")
    print(f"Top genes analyzed (N): {hyp_N}")
    print(f"Actual Overlap (k):     {hyp_k}")

    if hyp_k > 0:
        print(f"Overlapping genes:      {', '.join(hyp_overlap_genes)}")
    else:
        print("Overlapping genes:      None")

    print("-" * 50)
    print(f"Hypergeometric P-value: {tor_p_value:.3e}")
    return


@app.cell
def _(PROJECT_ROOT, os, pd):
    from statsmodels.stats.multitest import multipletests

    fdr_std_path = os.path.join(PROJECT_ROOT, "output", "gene_analysis", "step2_std.genes.out.txt")
    fdr_5kb_path = os.path.join(PROJECT_ROOT, "output", "gene_analysis", "step2_5kb.genes.out.txt")

    fdr_std_df = pd.read_csv(fdr_std_path, sep=r"\s+")
    fdr_5kb_df = pd.read_csv(fdr_5kb_path, sep=r"\s+")

    fdr_std_df["FDR"] = multipletests(fdr_std_df["P"], method="fdr_bh")[1]
    fdr_5kb_df["FDR"] = multipletests(fdr_5kb_df["P"], method="fdr_bh")[1]

    bonf_std_thresh = 0.05 / len(fdr_std_df)
    bonf_5kb_thresh = 0.05 / len(fdr_5kb_df)

    bonf_std_count = len(fdr_std_df[fdr_std_df["P"] < bonf_std_thresh])
    bonf_5kb_count = len(fdr_5kb_df[fdr_5kb_df["P"] < bonf_5kb_thresh])

    fdr_std_count = len(fdr_std_df[fdr_std_df["FDR"] < 0.05])
    fdr_5kb_count = len(fdr_5kb_df[fdr_5kb_df["FDR"] < 0.05])

    print("Gene-Level Statistical Correction Summary")
    print(f"Standard Window Bonferroni Threshold: {bonf_std_thresh:.3e}")
    print(f"Standard Window Genes passing Bonferroni: {bonf_std_count}")
    print(f"Standard Window Genes passing FDR < 0.05: {fdr_std_count}")
    print(f"±5kb Window Bonferroni Threshold: {bonf_5kb_thresh:.3e}")
    print(f"±5kb Window Genes passing Bonferroni: {bonf_5kb_count}")
    print(f"±5kb Window Genes passing FDR < 0.05: {fdr_5kb_count}")
    return fdr_5kb_df, fdr_std_df, multipletests


@app.cell
def _(fdr_5kb_df, fdr_std_df):
    top_fdr_std = fdr_std_df.sort_values("FDR", ascending=True).head(15)
    print("Top 15 Candidate Genes (Standard Window) - Sorted by FDR:")
    print(top_fdr_std[["GENE", "CHR", "NSNPS", "ZSTAT", "P", "FDR"]].to_string(index=False))

    top_fdr_5kb = fdr_5kb_df.sort_values("FDR", ascending=True).head(15)
    print("Top 15 Candidate Genes (±5kb Window) - Sorted by FDR:")
    print(top_fdr_5kb[["GENE", "CHR", "NSNPS", "ZSTAT", "P", "FDR"]].to_string(index=False))
    return


@app.cell
def _(PROJECT_ROOT, multipletests, os, pd):
    gs_files = {
        "GO (Standard)": os.path.join(PROJECT_ROOT, "output", "gene_set_analysis", "GO_std.gsa.out.txt"),
        "GO (±5kb)": os.path.join(PROJECT_ROOT, "output", "gene_set_analysis", "GO_5kb.gsa.out.txt"),
        "InterPro (Standard)": os.path.join(PROJECT_ROOT, "output", "gene_set_analysis", "InterPro_std.gsa.out.txt"),
        "InterPro (±5kb)": os.path.join(PROJECT_ROOT, "output", "gene_set_analysis", "InterPro_5kb.gsa.out.txt")
    }

    for name, path in gs_files.items():
        df = pd.read_csv(path, sep=r"\s+", comment="#")
    
        df["FDR"] = multipletests(df["P"], method="fdr_bh")[1]
    
        passed_count = len(df[df["FDR"] < 0.05])
        print(f"--- {name} Gene-Set Analysis ---")
        print(f"Total pathways passing FDR < 0.05: {passed_count}")
    
        top_15 = df.sort_values("FDR", ascending=True).head(15)
    
        print(top_15[["VARIABLE", "NGENES", "BETA", "P", "FDR"]].to_string(index=False))
    return


if __name__ == "__main__":
    app.run()
