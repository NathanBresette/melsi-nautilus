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
| Image | `gitlab-registry.nrp-nautilus.io/GITLAB_USERNAME/melsi-nautilus:latest` |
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
   git remote add nautilus git@gitlab.nrp-nautilus.io:GITLAB_USERNAME/melsi-nautilus.git
   git push nautilus main
   ```
3. The push starts the pipeline automatically. Watch it under **Build -> Pipelines**. The first build takes a while because the Bioconductor base image is large.
4. When it passes, **Deploy -> Container Registry** shows the image tagged `latest` and with the short commit SHA. Use the SHA tag in the manifests if you want a run tied to one exact build.

## 2. Point the manifests at your image

```bash
sed -i 's/GITLAB_USERNAME/<your-username>/' k8s/*.yaml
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

- Simulation time: `elapsed_sec` in each `timing_<index>.csv`.
- Scheduling and image pull overhead: compare each pod's creation time with its container start time:
  ```bash
  kubectl -n gp-engine-mizzou-dsa-cloud get pods -l job-name=melsi-table1-nbhtd -o json > pods_table1.json
  ```
  (`metadata.creationTimestamp` vs `status.containerStatuses[0].state.terminated.startedAt` / `finishedAt`)
- Total wall-clock time: `kubectl get job` shows the Job's start and completion times.

## 7. Clean up

Finished Jobs delete themselves after 24 hours (`ttlSecondsAfterFinished`). To remove them sooner:

```bash
kubectl -n gp-engine-mizzou-dsa-cloud delete job melsi-table1-nbhtd melsi-table2-nbhtd melsi-combine-nbhtd
```

Don't delete the PVC. It holds the results.
