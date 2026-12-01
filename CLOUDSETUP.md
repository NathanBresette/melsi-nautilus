# CLOUDSETUP: running the simulations on NRP Nautilus

This walks through building the image with GitLab CI/CD and running the simulations as Kubernetes Indexed Jobs on Nautilus. For local runs, see [SETUP.md](SETUP.md).

## Overview

```
push to NRP GitLab -> CI/CD (Kaniko) builds the image -> GitLab Container Registry
        -> Indexed Job: one pod per simulation -> one CSV per index on the PVC
        -> combine Job -> results tables on the PVC
```

| Piece | Value |
|---|---|
| Namespace | `gp-engine-mizzou-dsa-cloud` |
| Image | `gitlab-registry.nrp-nautilus.io/nathan5504/melsi-nautilus:latest` (public, 1.61 GiB) |
| PVC | `nbhtd-pv` (rook-cephfs, ReadWriteMany), mounted at `/data` |
| Results | `/data/melsi-results/table1`, `/data/melsi-results/table2` |
| Pod resources | 1 CPU, 4 GiB memory, no GPU (same as the Hellbender SLURM jobs) |

## Requirements

- An approved NRP GitLab account (gitlab.nrp-nautilus.io) with an SSH key
- `kubectl` access to the namespace: the GP-ENGINE JupyterHub (gp-engine.nrp-nautilus.io) already has a kubeconfig at `~/.kube/config`
- A PVC in the namespace. To use your own, change `claimName` in the files under `k8s/`

## 1. Build the image with GitLab CI/CD

Nautilus pods can't run `docker build`, so the image is built by the pipeline in `.gitlab-ci.yml`, which runs Kaniko.

1. Create a **Public** project named `melsi-nautilus` on gitlab.nrp-nautilus.io. It has to be public because the Job manifests pull the image without registry credentials.
2. Push the repo:
   ```bash
   git remote add nautilus ssh://git@gitlab-ssh.nrp-nautilus.io:30622/<your-username>/melsi-nautilus.git
   git push nautilus main
   ```
   NRP GitLab takes SSH on `gitlab-ssh.nrp-nautilus.io` port 30622, not port 22 on `gitlab.nrp-nautilus.io`. The project page's **Code → Clone with SSH** shows the exact URL.
3. The push starts the pipeline automatically. Watch it under **Build -> Pipelines**. The first build takes a while because the Bioconductor base image is large.
4. When it passes, **Deploy -> Container Registry** shows the image tagged `latest` and with the short commit SHA. Use the SHA tag in the manifests if you want a run tied to one exact build.

## 2. Point the manifests at your image

The manifests use my public image, so you can skip this step and run them as is. To run your own build instead:

```bash
sed -i 's#nathan5504/melsi-nautilus#<your-username>/melsi-nautilus#' k8s/*.yaml
```

## 3. Test with six simulations first

`k8s/job-table1-test.yaml` runs Table 1 indexes 0–5 (simulations 1–6), one per condition: synthetic data and Atlas1006 at n = 50, 100, and 200.

```bash
kubectl -n gp-engine-mizzou-dsa-cloud create -f k8s/job-table1-test.yaml
kubectl -n gp-engine-mizzou-dsa-cloud get pods -l job-name=melsi-table1-test-nbhtd -w
kubectl -n gp-engine-mizzou-dsa-cloud logs <pod-name>
```

Each log ends with `Result saved to: table1_sim_<index>.csv` and an `elapsed_sec=` line. Check that the six CSVs are on the PVC and match a local run of the same index, then delete the test Job:

```bash
kubectl -n gp-engine-mizzou-dsa-cloud delete job melsi-table1-test-nbhtd
```

## 4. Run the full tables

```bash
kubectl -n gp-engine-mizzou-dsa-cloud create -f k8s/job-table1.yaml   # 600 simulations, 50 pods at a time
kubectl -n gp-engine-mizzou-dsa-cloud create -f k8s/job-table2.yaml   # 450 simulations, 50 pods at a time
kubectl -n gp-engine-mizzou-dsa-cloud get jobs
```

- `JOB_COMPLETION_INDEX` (0-based) is passed to `run_sim.sh`, which adds 1 so the numbering matches the SLURM array index and the seed.
- Each pod writes its own `<table>_sim_<index>.csv` and `timing_<index>.csv`, so no two pods write the same file on the shared PVC.
- `backoffLimitPerIndex: 2` retries a failed simulation twice without failing the rest of the Job.

## 5. Combine the results

```bash
kubectl -n gp-engine-mizzou-dsa-cloud create -f k8s/job-combine.yaml
kubectl -n gp-engine-mizzou-dsa-cloud logs job/melsi-combine-nbhtd
```

## 6. Measure runtime and overhead

Save the pod records **before** the Jobs are cleaned up (`ttlSecondsAfterFinished` removes finished Jobs and their pods after 24 hours):

```bash
for t in table1 table2; do
  kubectl -n gp-engine-mizzou-dsa-cloud get pods -l job-name=melsi-$t-nbhtd -o json > pods_$t.json
  python3 analysis/pod_timing.py pods_$t.json > pod_timing_$t.csv
done
kubectl -n gp-engine-mizzou-dsa-cloud get jobs melsi-table1-nbhtd melsi-table2-nbhtd \
  -o custom-columns=NAME:.metadata.name,START:.status.startTime,DONE:.status.completionTime,SUCCEEDED:.status.succeeded,FAILED:.status.failed
```

- `wait_sec` in `pod_timing_<table>.csv` = pod created → container started (scheduling plus image pull).
- `run_sec` = container started → finished. `elapsed_sec` in each `timing_<index>.csv` on the PVC times only the `Rscript` call, so the gap between the two is R start-up.
- Job wall-clock time = `DONE − START` from the `get jobs` command.

### Copy the results off the PVC

```bash
kubectl -n gp-engine-mizzou-dsa-cloud create -f k8s/pod-results.yaml
kubectl -n gp-engine-mizzou-dsa-cloud wait --for=condition=Ready pod/melsi-results-nbhtd
kubectl -n gp-engine-mizzou-dsa-cloud cp melsi-results-nbhtd:/data/melsi-results ./melsi-results
kubectl -n gp-engine-mizzou-dsa-cloud delete pod melsi-results-nbhtd
```

## 7. Compare with the paper

With the files from section 6 in `results/nautilus/` (my run is already there), run:

```bash
Rscript analysis/compare_results.R
```

It needs R with ggplot2 and patchwork (both are in the image). It writes `results/tables/` (Nautilus vs Hellbender rates, simulation-by-simulation F statistic match, runtime summaries) and `results/figures/`. The Hellbender results from the paper are in `reference/hellbender/`.

## What happened in my run (30 Nov 2026)

- 1,050 simulations, 59 nodes, about 25 minutes of wall-clock time for both tables together, 19.2 CPU-hours of `Rscript` time.
- Every PERMANOVA and MeLSI F statistic matched the Hellbender run to within 1e-11, so both tables are identical to the paper's.
- Most pods started within a few seconds, but the first pull of the 1.61 GiB image on a new node took up to about 23 minutes.
- **Stuck index:** Table 2 index 39 sat in `ImagePullBackOff` for 19 hours on a node that could not reach the registry (`dial tcp ...:443: i/o timeout`). An image pull error doesn't count as a pod failure, so `backoffLimitPerIndex` never retried it somewhere else. Deleting the pod fixed it: the replacement landed on a node with the image cached and finished in 28 seconds. Watch for this with:
  ```bash
  kubectl -n gp-engine-mizzou-dsa-cloud get pods -l job-name=melsi-table2-nbhtd | grep -v Completed
  ```
  If I ran this again I would add `activeDeadlineSeconds` to the pod template (for example 1800), so a pod stuck pulling for 30 minutes fails and gets retried on another node automatically. I would also try a smaller base image.
- `maxFailedIndexes` has to be less than or equal to `completions`, or the API rejects the Job.

## 8. Clean up

Finished Jobs delete themselves after 24 hours (`ttlSecondsAfterFinished`). To remove them sooner:

```bash
kubectl -n gp-engine-mizzou-dsa-cloud delete job melsi-table1-nbhtd melsi-table2-nbhtd melsi-combine-nbhtd
kubectl -n gp-engine-mizzou-dsa-cloud delete pod melsi-results-nbhtd --ignore-not-found
```

Don't delete the PVC. It holds the results.
