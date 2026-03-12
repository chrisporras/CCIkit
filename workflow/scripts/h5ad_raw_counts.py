import scanpy as sc
import numpy as np
import scipy.sparse as sp
import h5py
import os
from anndata._core.anndata import AnnData

# === User parameters ===
INPUT      = "/sc/arion/projects/psychAD/cci/250711_rerun_cci/data/h5ad/240124_PsychAD_freeze3_FULL_clean.h5ad"
OUTPUT     = INPUT.replace(".h5ad", "_with_proper_raw.h5ad")
CHUNK_SIZE = 10000  # cells per chunk

# === 1) Load metadata only ===
adata = sc.read_h5ad(INPUT, backed="r")  # loads obs, var, raw.var_names in memory, not X
n_obs, n_vars = adata.shape
print(f"Loaded AnnData: {n_obs} cells × {n_vars} genes")

# === 2) Determine raw source alignment ===
# If raw.var_names missing or empty, assume raw.X columns match adata.var_names
if adata.raw is None:
    raise ValueError("adata.raw is missing entirely—no raw counts to copy")
raw_genes = adata.raw.var_names.tolist() if len(adata.raw.var_names) > 0 else []

if raw_genes:
    # Some raw var names present, find intersection
    common = [g for g in adata.var_names if g in raw_genes]
    if len(common) != n_vars:
        # warning and fallback: zero-fill missing
        missing = [g for g in adata.var_names if g not in raw_genes]
        print(f"Warning: {len(missing)} var_names not in raw—will zero-fill: {missing[:5]}")
        raw_idx = [raw_genes.index(g) for g in common]
        var_idx = [list(adata.var_names).index(g) for g in common]
        use_fallback = True
    else:
        # perfect alignment
        raw_idx = [raw_genes.index(g) for g in adata.var_names]
        var_idx = list(range(n_vars))
        use_fallback = False
else:
    # raw.var_names missing entirely
    raw_idx = list(range(n_vars))
    var_idx = list(range(n_vars))
    use_fallback = False
    print("Notice: raw.var_names empty—assuming raw.X matches var_names by order.")

# === 3) Pre-allocate new HDF5 with X and raw/X ===
with h5py.File(OUTPUT, "w") as f:
    # group for raw
    raw_grp = f.create_group("raw")
    raw_grp.create_dataset("X", shape=(n_obs, n_vars), dtype="float32", chunks=True)
    # primary X
    f.create_dataset("X",     shape=(n_obs, n_vars), dtype="float32", chunks=True)

# === 4) Chunk-copy raw into both slots ===
print(f"Copying raw counts to {OUTPUT}")
with h5py.File(OUTPUT, "r+") as f:
    raw_ds = f['raw/X']
    X_ds   = f['X']
    for start in range(0, n_obs, CHUNK_SIZE):
        end = min(start + CHUNK_SIZE, n_obs)
        rows = slice(start, end)
        print(f"Processing rows {start}:{end}")
        # load raw slice
        block = adata.raw.X[rows, raw_idx] if raw_idx else adata.raw.X[rows]
        if not sp.issparse(block):
            block = sp.csr_matrix(block)
        dense = block.toarray().astype('float32')  # shape (chunk, len(raw_idx) or chunk,n_vars)
        if use_fallback and raw_idx:
            arr = np.zeros((end-start, n_vars), dtype='float32')
            arr[:, var_idx] = dense
        else:
            arr = dense
        # write
        raw_ds[rows] = arr
        X_ds[rows]   = arr

# === 5) Wrap metadata and write AnnData ===
adata_out = AnnData(
    shape=(n_obs, n_vars),
    obs=adata.obs.copy(),
    var=adata.var.copy(),
    filename=OUTPUT,
    filemode='r+'
)
adata_out.raw = AnnData(X=None, obs=adata.obs.copy(), var=adata.var.copy())
adat = adata_out.write(OUTPUT)
print(f"Done. New file with proper raw slot at {OUTPUT}")
