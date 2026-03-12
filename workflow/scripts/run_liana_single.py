#!/usr/bin/env python3

import os
import argparse
import logging
import traceback
import warnings
import time
import resource

import numpy as np
import scipy.sparse as sp
import pandas as pd

# Suppress deprecation and future warnings
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", message="pkg_resources is deprecated")


def run_liana_for_donor(
    h5ad_path, donor_id, sample_label, cell_label, output_path, force_log1p=False
):
    try:
        start_time = time.time()
        output_parquet = (
            output_path
            if output_path.endswith(".parquet")
            else output_path + ".parquet"
        )
        os.makedirs(os.path.dirname(output_parquet), exist_ok=True)

        liana_failed = True  # Assume failure, set False on success
        n_pairs = n_ligands = n_receptors = mean_val = max_val = None

        import anndata as ad
        import scanpy as sc
        from liana.mt import rank_aggregate  # type: ignore

        adata = sc.read_h5ad(h5ad_path, backed="r")
        if donor_id not in adata.obs[sample_label].cat.categories:
            print(f"Donor {donor_id} not found in {sample_label}.")
            return

        donor_mask = adata.obs[sample_label] == donor_id
        donor_indices = np.where(donor_mask.to_numpy())[0]
        obs = adata.obs.iloc[donor_indices].copy()
        var = adata.var.copy()

        if force_log1p:
            if adata.raw is None:
                raise ValueError(
                    "--force_log1p is set but .raw is not available in the AnnData object."
                )
            print(f"[{donor_id}] using adata.raw counts → log1p → .X")
            raw_X = adata.raw.X[donor_indices, :].copy()
            if sp.issparse(raw_X):
                raw_X.data = np.log1p(raw_X.data)
            else:
                raw_X = np.log1p(raw_X)
            adata_sub = ad.AnnData(X=raw_X, obs=obs, var=var)
        else:
            print(f"[{donor_id}] using adata.X as-is")
            expr_X = adata.X[donor_indices, :]
            adata_sub = ad.AnnData(X=expr_X, obs=obs, var=var)

        if adata_sub.n_obs < 5:
            print(f"Skipping donor {donor_id} (fewer than 5 cells)")
            return

        if not force_log1p:
            sample = (
                adata_sub.X[:100, :100].toarray()
                if hasattr(adata_sub.X, "toarray")
                else adata_sub.X[:100, :100]
            )
            mean_val, max_val = sample.mean(), sample.max()
            if mean_val > 10 or max_val > 100:
                print(
                    f"Warning: expression may not be log1p-transformed (mean={mean_val:.1f})"
                )
        else:
            mean_val = max_val = None

        # --- LIANA step ---
        try:
            print("Running LIANA rank_aggregate...")
            rank_aggregate(
                adata_sub,
                groupby=cell_label,
                resource_name="consensus",
                expr_prop=0.1,
                use_raw=False,
                min_cells=5,
                n_perms=1000,
                verbose=True,
                inplace=True,
            )
            liana_failed = False
        except Exception as e:
            print(f"LIANA failed for donor {donor_id}: {e}")
            adata_sub.uns["liana_res"] = pd.DataFrame(
                columns=[
                    "ligand_complex",
                    "receptor_complex",
                    "source",
                    "target",
                ]
            )

        # --- Save CCI results: always write a file! ---
        if "liana_res" not in adata_sub.uns or adata_sub.uns["liana_res"].empty:
            print(f"No CCI results for donor {donor_id}; saving empty file.")
            result_df = pd.DataFrame(
                columns=[
                    "ligand_complex",
                    "receptor_complex",
                    "source",
                    "target",
                ]
            )
        else:
            result_df = adata_sub.uns["liana_res"]
            print(f"Saved results for donor {donor_id} to {output_parquet}")

        result_df.to_parquet(output_parquet, index=False)

        # --- Metrics logging ---
        end_time = time.time()
        elapsed = end_time - start_time
        peak_mem = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024  # MB

        n_cells = adata_sub.n_obs
        n_features = adata_sub.n_vars
        n_pairs = result_df.shape[0]
        n_ligands = result_df["ligand_complex"].nunique() if not result_df.empty else 0
        n_receptors = (
            result_df["receptor_complex"].nunique() if not result_df.empty else 0
        )

        log_path = output_parquet.replace(".parquet", ".log")
        with open(log_path, "w") as f:
            f.write(f"Donor: {donor_id}\n")
            f.write(f"Cells x Genes: {n_cells} x {n_features}\n")
            if mean_val is not None:
                f.write(f"Sample mean={mean_val:.4f}, max={max_val:.4f}\n")
            if force_log1p:
                f.write("log1p applied to raw counts.\n")
            f.write(f"CCIs: {n_pairs}, ligands={n_ligands}, receptors={n_receptors}\n")
            f.write(f"Time: {elapsed:.1f}s; PeakMem: {peak_mem:.1f}MB\n")
            f.write("Cell-type breakdown:\n")
            f.write(str(adata_sub.obs[cell_label].value_counts()) + "\n")
            if liana_failed:
                f.write("LIANA failed for this donor.\n")

        # --- Always write a metrics CSV ---
        metrics_path = output_parquet.replace(".parquet", ".metrics.csv")
        metrics_df = pd.DataFrame(
            [
                {
                    "donor": donor_id,
                    "n_cells": n_cells,
                    "n_features": n_features,
                    "n_cci": n_pairs,
                    "n_ligands": n_ligands,
                    "n_receptors": n_receptors,
                    "runtime_sec": elapsed,
                    "peak_memory_mb": peak_mem,
                    "liana_failed": liana_failed,
                    "log1p_applied": force_log1p,
                }
            ]
        )
        metrics_df.to_csv(metrics_path, index=False)

    except Exception as e:
        logging.error(traceback.format_exc())
        print(f"Error processing donor {donor_id}: {e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run LIANA for a single donor")
    parser.add_argument("--donor", required=True, help="Donor ID")
    parser.add_argument(
        "--sample_label", required=True, help="obs column with donor IDs"
    )
    parser.add_argument(
        "--cell_label", required=True, help="obs column with cell types"
    )
    parser.add_argument("--data_path", required=True, help="Path to input .h5ad")
    parser.add_argument(
        "--output_path", required=True, help="Output .parquet file path"
    )
    parser.add_argument(
        "--force_log1p", action="store_true", help="Use raw → log1p → .X"
    )

    args = parser.parse_args()
    run_liana_for_donor(
        h5ad_path=args.data_path,
        donor_id=args.donor,
        sample_label=args.sample_label,
        cell_label=args.cell_label,
        output_path=args.output_path,
        force_log1p=args.force_log1p,
    )
