import scanpy as sc
import os
import glob
import numpy as np
import h5py
from anndata import AnnData

# === Paths ===
input_path = '/sc/arion/projects/psychAD/cci/250711_rerun_cci/data/h5ad/240124_PsychAD_freeze3_FULL_clean.h5ad'
parts_dir = '/sc/arion/projects/psychAD/cci/250711_rerun_cci/data/h5ad/parts'
merged_path = '/sc/arion/projects/psychAD/cci/250711_rerun_cci/data/h5ad/240124_PsychAD_freeze3_FULL_clean_log1p_norm_merged.h5ad'

# === Load original metadata ===
print('Loading original AnnData metadata...')
orig = sc.read_h5ad(input_path, backed='r')
n_obs, n_vars = orig.shape
print(f'Original shape: {n_obs} cells × {n_vars} genes')

# === Gather part files ===
base = os.path.splitext(os.path.basename(input_path))[0]
pattern = os.path.join(parts_dir, f"{base}_part*_of_*.h5ad")
part_files = sorted(glob.glob(pattern))
assert part_files, f'No part files found with pattern {pattern}'
print(f'Found {len(part_files)} part files.')

# === Check total cells ===
total_cells = 0
for fpath in part_files:
    part = sc.read_h5ad(fpath, backed='r')
    total_cells += part.n_obs
assert total_cells == n_obs, f'Total cells {total_cells} != original {n_obs}'

# === Create merged HDF5 dataset ===
print('Creating merged HDF5 dataset...')
with h5py.File(merged_path, 'w') as f:
    f.create_dataset('X', shape=(n_obs, n_vars), dtype='float32', chunks=True)

# === Initialize disk-backed AnnData for merged ===
print('Initializing AnnData for merged output...')
merged = AnnData(
    shape=(n_obs, n_vars),
    obs=orig.obs.copy(),
    var=orig.var.copy(),
    filename=merged_path,
    filemode='r+'
)

# === Assign each part ===
print('Merging parts...')
start = 0
for fpath in part_files:
    part = sc.read_h5ad(fpath, backed='r')
    n_part = part.n_obs
    print(f'  Assigning cells {start}:{start+n_part} from {os.path.basename(fpath)}')
    X_chunk = part.X[:]
    # Convert sparse to dense if needed
    if hasattr(X_chunk, 'toarray'):
        X_chunk = X_chunk.toarray()
    merged.X[start:start+n_part] = X_chunk.astype(np.float32)
    start += n_part

# === Finalize merged AnnData ===
print('Writing merged AnnData metadata...')
merged.write(merged_path)
print('✅ Merge complete:', merged_path)
