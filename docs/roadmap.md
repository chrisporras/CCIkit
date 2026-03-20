# CCIkit Development Roadmap

## Near-term priorities
- finalize run-specific config handling
- document required inputs and outputs
- stabilize donor splitting and per-donor LIANA workflow
- add config validation and preflight checks
- standardize result directory structure

## Usability improvements
- reduce number of required config fields
- infer common paths relative to config location
- add run initialization helper
- add smarter defaults for score choice and batching
- improve error messages

## Data-aware pipeline behavior
- validate required columns in h5ad and metadata
- count donors, cells, and cell types before run
- recommend donor splitting for large datasets
- warn about sparse donor/cell-type combinations
- detect likely memory bottlenecks

## Downstream and reporting
- automate donor-by-CCI matrix generation
- standardize dream outputs
- add QC summaries and plotting
- generate run-level reports
- integrate downstream visualization modules

## Longer-term goals
- support multiple CCI methods
- support multiple magnitude/specificity score workflows
- improve modularity for downstream analyses
- strengthen test coverage
- improve cluster profiles and benchmarking