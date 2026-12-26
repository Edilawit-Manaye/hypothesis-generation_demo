import marimo

__generated_with = "0.26.1"
app = marimo.App()


@app.cell
def _():
    import os
    import numpy as np
    import pandas as pd

    try:
        PROJECT_ROOT = os.path.dirname(os.path.abspath(__file__))
    except NameError:
        PROJECT_ROOT = os.getcwd()

    MAGMA_ROOT = os.path.abspath(os.path.join(PROJECT_ROOT, "..", "magma_longevity_pipeline"))

   
    return MAGMA_ROOT, np, os, pd


@app.cell
def _(MAGMA_ROOT, os):
    bfile_dir = os.path.join(MAGMA_ROOT, "data", "raw")
    pheno_path = os.path.join(MAGMA_ROOT, "data", "phenotype", "lifespan_processed.tsv")
    covar_path = os.path.join(MAGMA_ROOT, "data", "covariates", "covariates_all.tsv")

    bim_path = os.path.join(bfile_dir, "dgrp2.bim")
    fam_path = os.path.join(bfile_dir, "dgrp2.fam")
    bed_path = os.path.join(bfile_dir, "dgrp2.bed")

    for p in [bim_path, fam_path, bed_path, pheno_path, covar_path]:
        if not os.path.exists(p):
            raise FileNotFoundError(f"Missing required file: {p}")
    return bed_path, bim_path, covar_path, fam_path, pheno_path


@app.cell
def _(np, pd):
    def read_plink_bim(bim_path):
        return pd.read_csv(bim_path, sep=r"\s+", header=None,
                          names=["chrom", "snp_id", "cpos", "gen_dist", "a1", "a2"])

    def read_plink_fam(fam_path):
        return pd.read_csv(fam_path, sep=r"\s+", header=None,
                          names=["fid", "iid", "father", "mother", "sex", "pheno"])

    def read_plink_bed(bed_path, num_ind, num_snps):

        with open(bed_path, "rb") as f:
            head = f.read(3)
            if head[:2] == b"\x1b\x01":
                data = np.frombuffer(f.read(), dtype=np.uint8)
            elif head[:3] == b"\x6c\x1b\x01":  # tolerate a stray leading byte
                data = np.frombuffer(f.read(), dtype=np.uint8)
            else:
                raise ValueError("Unsupported .bed file: expected PLINK binary format.")
        bytes_per_snp = int(np.ceil(num_ind / 4))
        expected = bytes_per_snp * num_snps
        if data.size < expected:
            raise ValueError(f".bed too small: have {data.size} bytes, need ~{expected}.")
        packed = data[:expected].reshape(num_snps, bytes_per_snp)
        i_idx = np.arange(num_ind)
        byte_idx = i_idx // 4
        shift = (i_idx % 4) * 2
        extracted = packed[:, byte_idx]
        genotype = ((extracted >> shift) & 0b11).T
        return np.ascontiguousarray(genotype)

    return read_plink_bed, read_plink_bim, read_plink_fam


@app.cell
def _(
    bed_path,
    bim_path,
    covar_path,
    fam_path,
    pd,
    pheno_path,
    read_plink_bed,
    read_plink_bim,
    read_plink_fam,
):
    bim = read_plink_bim(bim_path)
    fam = read_plink_fam(fam_path)
    genotype = read_plink_bed(bed_path, num_ind=len(fam), num_snps=len(bim))

    pheno = pd.read_csv(pheno_path, sep=r"\s+", header=None, names=["FID", "IID", "Phenotype"])
    covar = pd.read_csv(covar_path, sep=r"\s+", header=None,
                        names=["FID", "IID", "Wolbachia", "PC1", "PC2", "PC3", "PC4"])
    return bim, covar, fam, genotype, pheno


@app.cell
def _(covar, fam, genotype, np, pheno):
    sample_ids = fam["iid"].astype(str).values

    pheno_map = pheno.set_index("IID")["Phenotype"]
    covar_map = covar.set_index("IID")[["Wolbachia", "PC1", "PC2", "PC3", "PC4"]]

    pheno_aligned = pheno_map.reindex(sample_ids)
    covar_aligned = covar_map.reindex(sample_ids)

    pheno_np = pheno_aligned.to_numpy(dtype=np.float64)
    covar_np = covar_aligned.to_numpy(dtype=np.float64)

    keep = ~(np.isnan(pheno_np) | np.isnan(covar_np).any(axis=1))
    dropped = int((~keep).sum())
    sample_ids = sample_ids[keep]
    genotype_kept = genotype[keep, :]
    pheno_np = pheno_np[keep]
    covar_np = covar_np[keep]

    print(f"Aligned samples: {len(sample_ids) + dropped} (dropped for missing data: {dropped})")
    print(f"Genotype kept: {genotype_kept.shape}")
    print(f"Phenotype numpy: {pheno_np.shape}")
    print(f"Covariate numpy: {covar_np.shape}")
    return covar_np, genotype_kept, pheno_np


@app.cell
def _(np):
    def univariate_chi2(G, y, C, snp_idx):

        Gc = G[:, snp_idx].astype(np.float64)
        C_pinv = np.linalg.pinv(C)
        y_res = y - C @ (C_pinv @ y)
        G_res = Gc - C @ (C_pinv @ Gc)
        yty = float(y_res @ y_res)
        denom = np.einsum("ij,ij->j", G_res, G_res)
        ss = (G_res * y_res[:, None]).sum(axis=0) ** 2 / denom
        df_resid = len(y) - C.shape[1] - 1
        sigma2 = (yty - ss) / df_resid
        chi2 = ss / np.where(sigma2 > 0, sigma2, np.nan)
        chi2[denom == 0] = 0.0
        return np.nan_to_num(chi2, nan=0.0, posinf=0.0)

    return (univariate_chi2,)


@app.cell
def _(covar_np, genotype_kept, np, pheno_np, univariate_chi2):

    n, m = genotype_kept.shape
    y = pheno_np
    C_base = np.column_stack([np.ones(n), covar_np]) 

    chunk = 20000
    chi2_all = np.empty(m, dtype=np.float64)
    for start in range(0, m, chunk):
        end = min(start + chunk, m)
        chi2_all[start:end] = univariate_chi2(genotype_kept, y, C_base, np.arange(start, end))

    order = np.argsort(chi2_all)

   
    sub = np.linspace(0, m - 1, min(300000, m)).astype(int)

    p_base = C_base.shape[1]
    max_valid = n - p_base - 1
    grid = [N for N in [50, 100, 150, 200, 300, 500, 700, 1000, 1500] if N < max_valid]
    best_N, best_lam = None, None
    for N in grid:
        conf_idx = order[:N]
        C_conf = np.column_stack([C_base, genotype_kept[:, conf_idx].astype(np.float64)])
        chi2_sub = univariate_chi2(genotype_kept, y, C_conf, sub)
        lam = np.median(chi2_sub) / 0.4549  
        print(f"N={N:5d}  lambda_GC={lam:.3f}")
        if best_lam is None or abs(lam - 1.0) < abs(best_lam - 1.0):
            best_lam, best_N = lam, N

    print(f"Selected N={best_N} confounder SNPs (lambda_GC={best_lam:.3f})")
    return best_N, order


@app.cell
def _(MAGMA_ROOT, best_N, bim, np, order, os, pd):


    gene_loc_path = os.path.join(MAGMA_ROOT, "data", "gene_annotation", "BDGP5.gene.loc")
    gene_loc = pd.read_csv(gene_loc_path, sep=r"\s+", header=None,
                           names=["gene_id", "chrom", "start", "end"])

    snp_chrom = bim.iloc[:, 0].to_numpy()
    snp_pos = bim.iloc[:, 3].to_numpy()


    gene_to_snps = {}
    for chrom_code, gdf in gene_loc.groupby("chrom"):
        snp_mask = snp_chrom == chrom_code
        snp_idx_on_chrom = np.where(snp_mask)[0]
        if len(snp_idx_on_chrom) == 0:
            continue
        sorted_order = np.argsort(snp_pos[snp_mask])
        pos_sorted = snp_pos[snp_mask][sorted_order]
        orig_sorted = snp_idx_on_chrom[sorted_order]
        for _, row in gdf.iterrows():
            lo = np.searchsorted(pos_sorted, row["start"], side="left")
            hi = np.searchsorted(pos_sorted, row["end"], side="right")
            hits = orig_sorted[lo:hi]
            if len(hits) > 0:
                gene_to_snps[row["gene_id"]] = hits


    gs_dir = os.path.join(MAGMA_ROOT, "data", "gene_sets")
    gs_files = {
        "GO": os.path.join(gs_dir, "GO_drosophila.gs"),
        "InterPro": os.path.join(gs_dir, "InterPro_drosophila.gs"),
        "TOR_pathway": os.path.join(gs_dir, "TOR_pathway.gs"),
    }
    set_to_genes = {}
    for _, path in gs_files.items():
        with open(path) as f:
            for line in f:
                parts = line.strip().split("\t")
                if len(parts) < 2:
                    continue
                set_to_genes[parts[0]] = parts[1:]


    set_to_snps = {}
    for set_id, genes in set_to_genes.items():
        idx_list = [gene_to_snps[g] for g in genes if g in gene_to_snps]
        if idx_list:
            set_to_snps[set_id] = np.unique(np.concatenate(idx_list))

    confounder_snps = order[:best_N]

    
    for sid in list(set_to_snps)[:3]:
        print(f"  {sid}: {len(set_to_snps[sid])} SNPs")


if __name__ == "__main__":
    app.run()
