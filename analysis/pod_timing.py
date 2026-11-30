#!/usr/bin/env python3
"""Turn `kubectl get pods -o json` for a Job into one CSV row per pod.

    kubectl -n gp-engine-mizzou-dsa-cloud get pods -l job-name=melsi-table1-nbhtd -o json > pods_table1.json
    python3 analysis/pod_timing.py pods_table1.json > pod_timing_table1.csv

Columns:
  index        JOB_COMPLETION_INDEX + 1 (same numbering as run_sim.sh and SLURM)
  node         node the pod ran on
  created      pod object created (the Job controller made it)
  scheduled    PodScheduled condition (a node was picked)
  started      container started (image pulled, R about to run)
  finished     container exited
  wait_sec     created -> started: scheduling + image pull overhead
  run_sec      started -> finished: run_sim.sh, including R start-up
  phase, exit_code, restarts
Standard library only, so it runs on the hub without installing anything.
"""
import csv
import json
import sys
from datetime import datetime


def ts(s):
    return datetime.strptime(s, "%Y-%m-%dT%H:%M:%SZ") if s else None


def secs(a, b):
    return int((b - a).total_seconds()) if a and b else ""


pods = json.load(open(sys.argv[1]))["items"]
w = csv.writer(sys.stdout)
w.writerow(["index", "pod", "node", "created", "scheduled", "started", "finished",
            "wait_sec", "run_sec", "phase", "exit_code", "restarts"])
rows = []
for p in pods:
    meta, spec, st = p["metadata"], p["spec"], p.get("status", {})
    ann = meta.get("annotations", {})
    idx = ann.get("batch.kubernetes.io/job-completion-index")
    created = ts(meta.get("creationTimestamp"))
    sched = next((ts(c.get("lastTransitionTime")) for c in st.get("conditions", [])
                  if c["type"] == "PodScheduled" and c["status"] == "True"), None)
    cs = (st.get("containerStatuses") or [{}])[0]
    term = cs.get("state", {}).get("terminated", {})
    started, finished = ts(term.get("startedAt")), ts(term.get("finishedAt"))
    rows.append([int(idx) + 1 if idx is not None else "", meta["name"], spec.get("nodeName", ""),
                 meta.get("creationTimestamp", ""), sched.strftime("%Y-%m-%dT%H:%M:%SZ") if sched else "",
                 term.get("startedAt", ""), term.get("finishedAt", ""),
                 secs(created, started), secs(started, finished),
                 st.get("phase", ""), term.get("exitCode", ""), cs.get("restartCount", "")])
rows.sort(key=lambda r: (r[0] == "", r[0]))
w.writerows(rows)
