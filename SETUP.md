# SETUP: running the simulations on your own machine

This covers running MeLSI simulations locally, without Kubernetes. For Nautilus, see [CLOUDSETUP.md](CLOUDSETUP.md).

## Requirements

- R 4.5 or newer (MeLSI requires it)
- A C++ compiler (MeLSI uses Rcpp): Xcode command line tools on macOS, `build-essential` on Linux
- Git

## 1. Get the code

```bash
git clone https://github.com/NathanBresette/melsi-nautilus.git
cd melsi-nautilus
```

## 2. Install the R packages

```bash
Rscript install_packages.R
```

This installs vegan, GUniFrac, ape, remotes, microbiome (Bioconductor), and MeLSI from GitHub. Set `MELSI_REF` to install the same MeLSI commit the container uses:

```bash
MELSI_REF=19902ee27e Rscript install_packages.R
```

The script stops with an error if any package fails to install, and ends with `All packages installed. MeLSI 1.1.7`.

## 3. Run one simulation

```bash
./run_sim.sh table1 1     # Type I error, simulation 1 of 600
./run_sim.sh table2 1     # power, simulation 1 of 450
```

Each run writes `results/<table>/<table>_sim_<index>.csv` plus `timing_<index>.csv` with the start time, end time, and elapsed seconds. Set `OUT_DIR` to write somewhere else. Table 1 simulation 1 takes about 25 seconds on a laptop.

The index decides the condition and the seed (`set.seed(42 + index)`), so the same index gives the same result on any machine.

| Table | Indexes | Conditions |
|---|---|---|
| table1 | 1–600 | 2 dataset types (synthetic, shuffled Atlas1006) x 3 sample sizes (50, 100, 200) x 100 sims |
| table2 | 1–450 | 3 effect sizes x 3 sample sizes x 50 sims |

Indexes 1–6 of table1 cover each of the six conditions once, which makes a quick test.

## 4. Combine results

```bash
cd results/table1
Rscript ../../simulations/combine_table1_results.R
```

## 5. Run in the container (optional, needs Docker)

```bash
docker build -t melsi-nautilus .
docker run --rm -v "$PWD/results:/data" -e OUT_DIR=/data/table1 melsi-nautilus ./run_sim.sh table1 1
```

Or pull the image built by GitLab CI/CD instead of building it: see CLOUDSETUP.md.
