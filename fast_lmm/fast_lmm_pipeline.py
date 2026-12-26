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


    return


if __name__ == "__main__":
    app.run()
