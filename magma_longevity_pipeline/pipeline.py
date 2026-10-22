import marimo

__generated_with = "0.1.0"
app = marimo.App()

@app.cell
def __():
    import os
    import subprocess
    import pandas as pd
    import numpy as np
    import urllib.request
    import tarfile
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
    
    return (hypergeom, np, os, pd, subprocess, tarfile, urllib,)

if __name__ == "__main__":
    app.run()