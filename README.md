# CCIkit

CCIkit is a Snakemake-based pipeline for cell-cell interaction (CCI) analysis from single-cell or single-nucleus transcriptomic data. It is designed to support:

- **CCI calling** with LIANA
- **Per-donor and merged interaction summaries**
- **Differential CCI analysis** with dream / variancePartition
- **Helper workflows** for batching, donor-level splitting, optimization, and downstream analysis

The pipeline is organized to support both:
- **example datasets** for testing and development
- **project-specific runs** with separate data, logs, resources, and results

---

## Overview

CCIkit takes an annotated single-cell dataset (currently organized around `.h5ad` inputs), runs LIANA-based cell-cell interaction inference, collects donor-level interaction scores, and supports downstream regression-based differential analysis across phenotypes or covariates.

The current design emphasizes:

- **reproducibility** through Snakemake
- **modularity** through separate R and Python scripts
- **scalability** for donor-level processing and large cohort datasets
- **organization** through run-specific directories

At a high level, the pipeline supports the following workflow:

1. **Input preparation**
   - Annotated `.h5ad` file(s)
   - donor metadata
   - run configuration

2. **Optional donor splitting**
   - large datasets can be split into donor-level `.h5ad` files to reduce memory burden

3. **LIANA CCI calling**
   - run per donor
   - generate donor-level interaction tables
   - merge outputs across donors

4. **CCI score matrix generation**
   - build donor-by-CCI matrices for selected scoring metrics (for example `lr_means`)

5. **Differential analysis**
   - run `dream` models using donor-level metadata and contrasts
   - produce model objects and result tables

6. **Downstream analysis**
   - summaries, QC, plotting, meta-analysis, prioritization, and interpretation

---

## Repository structure

```text
CCIkit/
├── archive/                 # old or deprecated scripts, configs, and experiments
├── config/                  # shared/default configuration files
├── docs/                    # documentation, design notes, usage guides
├── environment/
│   └── envs/                # conda environment YAMLs
├── examples/                # small example datasets and outputs for testing
│   └── kang_2018/
│       ├── data/
│       │   ├── h5ad/
│       │   │   └── donors/
│       │   └── metadata/
│       └── results/
├── logs/                    # top-level logs
├── runs/                    # project-specific runs
│   └── ROSMAP/
│       ├── data/
│       │   ├── h5ad/
│       │   │   └── donors/
│       │   └── metadata/
│       ├── logs/
│       ├── resources/
│       └── results/
├── tests/                   # tests and validation checks
└── workflow/
    ├── rules/               # Snakemake rules
    └── scripts/             # R and Python helper scripts