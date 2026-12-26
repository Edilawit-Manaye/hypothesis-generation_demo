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
    return covar, fam, genotype, pheno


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
    return genotype_kept, sample_ids, pheno_np, covar_np


@app.cell
def _(np):
    def univariate_chi2(G, y, C, snp_idx):
        # G: (n, m) uint8 genotypes; y: (n,); C: (n, p) fixed covariates incl intercept.
        # Returns chi2 (t^2) for each SNP in snp_idx, chunked internally.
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

    return univariate_chi2


@app.cell
def _(genotype_kept, pheno_np, covar_np, np, univariate_chi2):
    # Step 3: confounder SNP selection.
    # Univariate scan per SNP (phenotype ~ SNP + Wolbachia + PCs), sort by P-value,
    # then progressively add top-N SNPs as covariates and pick N where lambda_GC ~ 1.
    n, m = genotype_kept.shape
    y = pheno_np
    C_base = np.column_stack([np.ones(n), covar_np])  # intercept + Wolbachia + PC1-4

    chunk = 20000
    chi2_all = np.empty(m, dtype=np.float64)
    for start in range(0, m, chunk):
        end = min(start + chunk, m)
        chi2_all[start:end] = univariate_chi2(genotype_kept, y, C_base, np.arange(start, end))

    order = np.argsort(chi2_all)

    # subsample for fast lambda_GC estimation during the progressive search
    sub = np.linspace(0, m - 1, min(300000, m)).astype(int)
    # fixed-effect covariates are limited by sample size: N + p < n
    p_base = C_base.shape[1]
    max_valid = n - p_base - 1
    grid = [N for N in [50, 100, 150, 200, 300, 500, 700, 1000, 1500] if N < max_valid]
    best_N, best_lam = None, None
    for N in grid:
        conf_idx = order[:N]
        C_conf = np.column_stack([C_base, genotype_kept[:, conf_idx].astype(np.float64)])
        chi2_sub = univariate_chi2(genotype_kept, y, C_conf, sub)
        lam = np.median(chi2_sub) / 0.4549  # median of chi2_1 ~ 0.4549
        print(f"N={N:5d}  lambda_GC={lam:.3f}")
        if best_lam is None or abs(lam - 1.0) < abs(best_lam - 1.0):
            best_lam, best_N = lam, N

    print(f"Selected N={best_N} confounder SNPs (lambda_GC={best_lam:.3f})")
    return order, best_N, best_lam


if __name__ == "__main__":
    app.run()
