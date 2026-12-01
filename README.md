# melsi-nautilus

Simulation scripts for MeLSI, set up so they can run on the NRP Nautilus cluster with Kubernetes. This is my course project for DSA 8420 (Cloud Computing) at Mizzou.

MeLSI is my R package for testing group differences in microbiome data with a learned distance metric. The package itself lives at https://github.com/NathanBresette/MeLSI. When I validated it for the paper I ran the simulations as SLURM job arrays on Hellbender, Mizzou's HPC cluster. The goal of this repo is to run those same simulations as Kubernetes Jobs on Nautilus and check that the numbers come out the same.

## What is here

| Path | What it is |
|---|---|
| `simulations/table1_type1_error.R` | Type I error simulation (600 runs: 2 dataset types x 3 sample sizes x 100 sims) |
| `simulations/table2_power_analysis.R` | Power simulation (450 runs: 3 effect sizes x 3 sample sizes x 50 sims) |
| `simulations/combine_table1_results.R`, `combine_table2_results.R` | Combine the per-run CSV files into one results table |
| `slurm/` | The original Hellbender job scripts, kept for comparison |
| `run_sim.sh` | Runs one simulation by index. Works with a SLURM array ID or a Kubernetes Indexed Job index |
| `install_packages.R` | Installs the R packages the scripts need |
| `k8s/` | Kubernetes Indexed Jobs for Tables 1 and 2, a 6-simulation test Job, and a combine Job |
| `SETUP.md`, `CLOUDSETUP.md` | How to run locally and on Nautilus |
| `analysis/` | `pod_timing.py` (pod records to timing CSV) and `compare_results.R` (Nautilus vs Hellbender, figures) |
| `reference/hellbender/` | The Hellbender results used in the paper |
| `results/`, `evidence/` | My Nautilus run: outputs, comparison tables, figures, screenshots |
| `Dockerfile`, `.dockerignore` | Build a container image with R 4.5, MeLSI, and the scripts baked in |

## Running one simulation

```bash
Rscript install_packages.R     # first time only
./run_sim.sh table1 1          # simulation 1 of 600
```

Each run writes one small file, for example `results/table1/table1_sim_1.csv`. To write somewhere else, such as a mounted PVC, set `OUT_DIR`:

```bash
OUT_DIR=/data/melsi-results/table1 ./run_sim.sh table1 1
```

After all the runs finish, go to the results folder and combine them:

```bash
cd results/table1
Rscript ../../simulations/combine_table1_results.R
```

## How the index works

On Hellbender each array task got its number from `SLURM_ARRAY_TASK_ID`, which starts at 1. A Kubernetes Indexed Job gives each pod `JOB_COMPLETION_INDEX`, which starts at 0. `run_sim.sh` adds 1 to the Kubernetes index so both systems use the same numbering. The R scripts seed with `set.seed(42 + index)`, so simulation 37 should produce the same data on either cluster.

Each simulation used 1 CPU and 4 GB of memory on Hellbender (see `slurm/`), and no GPU.

## Status

- [x] Scripts copied over and `run_sim.sh` tested on my laptop
- [x] Docker image with R and MeLSI, built by GitLab CI/CD (Kaniko) on NRP GitLab
- [x] Indexed Job YAML for Table 1 and Table 2, run on Nautilus 30 Nov 2026 (1,050 simulations, 59 nodes, ~25 minutes)
- [x] Results compared with Hellbender: identical (`results/tables/`, `results/figures/`)

## Results

| | |
|---|---|
| Simulations | 600 (Table 1) + 450 (Table 2), all succeeded |
| Nodes used | 59 |
| Wall-clock time | 24.6 min for both tables together (one stuck pod excluded, see CLOUDSETUP.md) |
| Rscript time | 19.2 CPU-hours |
| Match with Hellbender | every F statistic within 1e-11, every significance decision identical, both tables identical |

Run outputs are in `results/nautilus/`, comparisons in `results/tables/`, figures in `results/figures/`, and screenshots in `evidence/screenshots/`.

## Citation

Bresette N, Ericsson AC, Woods C, Lin A-L. MeLSI: Metric Learning for Statistical Inference in microbiome community composition analysis. mSystems. 2026. https://doi.org/10.1128/msystems.00407-26

## Container image

The `Dockerfile` starts from `bioconductor/bioconductor_docker:RELEASE_3_21-r-4.5.2` (R 4.5.2 plus Bioconductor, which the `microbiome` package needs), runs `install_packages.R`, and copies the scripts into `/app`. MeLSI is pinned to a fixed commit with the `MELSI_REF` build argument so every build installs the same version. Nautilus pods can't run `docker build`, so the image is built by GitLab CI/CD with Kaniko on NRP GitLab.

Running the image with no arguments runs Table 1 simulation 1. A Kubernetes Indexed Job overrides the command with `./run_sim.sh table1` (or `table2`) and lets `JOB_COMPLETION_INDEX` choose the simulation.
