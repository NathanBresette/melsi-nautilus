#!/usr/bin/env Rscript
# Compare the Nautilus run with the Hellbender run from the paper and summarize runtime.
#
#   Rscript analysis/compare_results.R
#
# Inputs (copied off the PVC and the hub, see CLOUDSETUP.md section 6):
#   results/nautilus/table1_type1_error_results.csv   combined by the combine Job
#   results/nautilus/table2_power_analysis_results.csv
#   results/nautilus/timing_table1.csv, timing_table2.csv   all timing_<index>.csv files stacked
#   results/nautilus/pod_timing_table1.csv, pod_timing_table2.csv   from analysis/pod_timing.py
#   reference/hellbender/*.csv   results from the Hellbender SLURM run used in the paper
# Outputs:
#   results/tables/*.csv and results/figures/*.png

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

N <- "results/nautilus"
H <- "reference/hellbender"
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

methods <- c("MeLSI", "Euclidean", "BrayCurtis", "Jaccard", "WeightedUniFrac", "UnweightedUniFrac")
labels <- c(MeLSI = "MeLSI", Euclidean = "Euclidean", BrayCurtis = "Bray-Curtis", Jaccard = "Jaccard",
            WeightedUniFrac = "W. UniFrac", UnweightedUniFrac = "U. UniFrac")

# percent of simulations with p < 0.05, per condition and method
rates <- function(d, group) {
  out <- do.call(rbind, lapply(split(d, d[group], drop = TRUE), function(s) {
    data.frame(s[1, group, drop = FALSE], n_sims = nrow(s),
               method = methods,
               rate = sapply(methods, function(m) 100 * mean(s[[paste0(m, "_significant")]])),
               row.names = NULL)
  }))
  out$method <- factor(out$method, levels = methods)
  out
}

# ---------------------------------------------------------------- Table 1: Type I error
t1n <- read.csv(file.path(N, "table1_type1_error_results.csv"))
t1h <- read.csv(file.path(H, "table1_type1_error_summary.csv"))   # 100 sims per condition (paper)
r1n <- rates(t1n, c("Dataset_Type", "Sample_Size"))
r1h <- do.call(rbind, lapply(methods, function(m) data.frame(
  Dataset_Type = t1h$Dataset_Type, Sample_Size = t1h$Sample_Size, n_sims = t1h$n_simulations,
  method = m, rate = t1h[[paste0(m, "_TypeI_Rate")]])))
t1 <- merge(r1n, r1h, by = c("Dataset_Type", "Sample_Size", "method"), suffixes = c("_nautilus", "_hellbender"))
t1$diff_pp <- t1$rate_nautilus - t1$rate_hellbender
# 95% binomial range for 100 simulations at a true rate of 5%
t1$within_binomial_95 <- t1$rate_nautilus <= 100 * qbinom(0.975, t1$n_sims_nautilus, 0.05) / t1$n_sims_nautilus
t1 <- t1[order(t1$Dataset_Type, t1$Sample_Size, t1$method), ]
write.csv(t1, "results/tables/table1_nautilus_vs_hellbender.csv", row.names = FALSE)

# ---------------------------------------------------------------- Table 2: power
t2n <- read.csv(file.path(N, "table2_power_analysis_results.csv"))
t2h <- read.csv(file.path(H, "table2_power_analysis_results.csv"))   # 50 sims per condition (paper)
r2 <- merge(rates(t2n, c("Effect_Size", "Sample_Size")), rates(t2h, c("Effect_Size", "Sample_Size")),
            by = c("Effect_Size", "Sample_Size", "method"), suffixes = c("_nautilus", "_hellbender"))
r2$diff_pp <- r2$rate_nautilus - r2$rate_hellbender
r2$Effect_Size <- factor(r2$Effect_Size, levels = c("Small", "Medium", "Large"))
r2 <- r2[order(r2$Effect_Size, r2$Sample_Size, r2$method), ]
write.csv(r2, "results/tables/table2_nautilus_vs_hellbender.csv", row.names = FALSE)

# ---------------------------------------------------------------- simulation-level match
# Same seed -> same simulated data. PERMANOVA F does not depend on the permutations,
# so the F statistics show whether each index generated the same data on both systems.
match_sims <- function(nau, hel, keys) {
  m <- merge(nau, hel, by = keys, suffixes = c(".n", ".h"))
  fcols <- paste0(methods, "_F")
  data.frame(
    table = deparse(substitute(nau)), matched_sims = nrow(m),
    stat = fcols,
    identical_to_6dp = sapply(fcols, function(f) mean(abs(m[[paste0(f, ".n")]] - m[[paste0(f, ".h")]]) < 1e-6)),
    max_abs_diff = sapply(fcols, function(f) max(abs(m[[paste0(f, ".n")]] - m[[paste0(f, ".h")]]))),
    same_decision = sapply(methods, function(x) mean(m[[paste0(x, "_significant.n")]] == m[[paste0(x, "_significant.h")]])),
    row.names = NULL)
}
t1h_sims <- read.csv(file.path(H, "table1_type1_error_results.csv"))
sim_match <- rbind(
  match_sims(t1n, t1h_sims, c("Dataset_Type", "Sample_Size", "Simulation")),
  match_sims(t2n, t2h, c("Effect_Size", "Sample_Size", "Simulation")))
sim_match$table <- rep(c("Table 1", "Table 2"), each = length(methods))
write.csv(sim_match, "results/tables/simulation_level_match.csv", row.names = FALSE)

# ---------------------------------------------------------------- runtime
read_pods <- function(t) {
  p <- read.csv(file.path(N, paste0("pod_timing_", t, ".csv")))
  p$table <- t
  p
}
pods <- rbind(read_pods("table1"), read_pods("table2"))
pods <- pods[pods$phase == "Succeeded", ]
for (col in c("created", "started", "finished")) pods[[col]] <- as.POSIXct(pods[[col]], format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
tim <- rbind(read.csv(file.path(N, "timing_table1.csv")), read.csv(file.path(N, "timing_table2.csv")))
pods <- merge(pods, tim[, c("table", "index", "elapsed_sec")], by = c("table", "index"), all.x = TRUE)

t0 <- min(pods$created)
# Table 2 index 39 sat in ImagePullBackOff on one node for 19 hours (the node could not reach the
# registry) until I deleted the pod the next day. Its re-run is kept out of the makespan and timeline
# and reported on its own.
pods$late_rerun <- pods$created > t0 + 3600
write.csv(pods[pods$late_rerun, c("table", "index", "node", "created", "started", "finished", "wait_sec", "run_sec")],
          "results/tables/late_reruns.csv", row.names = FALSE)
all_pods <- pods
pods <- pods[!pods$late_rerun, ]
run_summary <- do.call(rbind, lapply(c(split(pods, pods$table), list(both = pods)), function(p) data.frame(
  nodes = length(unique(p$node)),
  makespan_min = round(as.numeric(difftime(max(p$finished), min(p$created), units = "mins")), 1),
  pod_records = nrow(p),
  cpu_hours_pods = round(sum(p$run_sec) / 3600, 2),
  median_wait_sec = median(p$wait_sec), p90_wait_sec = unname(quantile(p$wait_sec, 0.9)), max_wait_sec = max(p$wait_sec),
  median_run_sec = median(p$run_sec), p90_run_sec = unname(quantile(p$run_sec, 0.9)),
  median_rscript_sec = median(p$elapsed_sec, na.rm = TRUE),
  speedup_vs_serial = round(sum(p$run_sec) / as.numeric(difftime(max(p$finished), min(p$created), units = "secs")), 1))))
# Rscript time for every simulation (the timing files on the PVC cover all 1,050, the pod records ~97%)
tim_sum <- aggregate(elapsed_sec ~ table, tim, function(x) c(n = length(x), cpu_hours = round(sum(x) / 3600, 2), median = median(x), max = max(x)))
tim_sum <- do.call(data.frame, tim_sum)
write.csv(tim_sum, "results/tables/rscript_time_all_sims.csv", row.names = FALSE)
run_summary <- cbind(set = rownames(run_summary), run_summary)
write.csv(run_summary, "results/tables/runtime_summary.csv", row.names = FALSE)

# Rscript time by condition: index -> condition follows expand.grid in the simulation scripts
cond1 <- expand.grid(Condition = c("Null Synthetic", "Null Real Shuffled"), Sample_Size = c(50, 100, 200), sim = 1:100)
cond1$index <- seq_len(nrow(cond1))
cond2 <- expand.grid(Condition = c("Small", "Medium", "Large"), Sample_Size = c(50, 100, 200), sim = 1:50)
cond2$index <- seq_len(nrow(cond2))
bc <- rbind(
  transform(merge(pods[pods$table == "table1", ], cond1, by = "index"), table = "Table 1"),
  transform(merge(pods[pods$table == "table2", ], cond2, by = "index"), table = "Table 2"))
by_condition <- aggregate(elapsed_sec ~ table + Condition + Sample_Size, bc, function(x) round(median(x)))
names(by_condition)[4] <- "median_rscript_sec"
write.csv(by_condition, "results/tables/runtime_by_condition.csv", row.names = FALSE)

nodes <- aggregate(cbind(pods = index) ~ node, pods, length)
nodes$median_run_sec <- aggregate(run_sec ~ node, pods, median)$run_sec
nodes$median_wait_sec <- aggregate(wait_sec ~ node, pods, median)$wait_sec
nodes <- nodes[order(-nodes$pods), ]
write.csv(nodes, "results/tables/runtime_by_node.csv", row.names = FALSE)

# ---------------------------------------------------------------- figures
theme_set(theme_bw(base_size = 10))
cols <- c(Hellbender = "#7a7a7a", Nautilus = "#1f6fb2")

f1d <- rbind(transform(t1[, c("Dataset_Type", "Sample_Size", "method")], rate = t1$rate_hellbender, system = "Hellbender"),
             transform(t1[, c("Dataset_Type", "Sample_Size", "method")], rate = t1$rate_nautilus, system = "Nautilus"))
f1d$Dataset_Type <- sub("Null ", "", f1d$Dataset_Type)
f1d$n_lab <- factor(paste0("n = ", f1d$Sample_Size), levels = paste0("n = ", c(50, 100, 200)))
f1 <- ggplot(f1d, aes(labels[as.character(method)], rate, colour = system, shape = system)) +
  geom_hline(yintercept = 5, linetype = 2) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +
  facet_grid(Dataset_Type ~ n_lab) +
  scale_colour_manual(values = cols) +
  labs(x = NULL, y = "Type I error (%)", colour = NULL, shape = NULL,
       title = "Table 1: Type I error on null data (dashed line = nominal 5%)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
ggsave("results/figures/fig_table1_type1_error.png", f1, width = 7.5, height = 4.6, dpi = 200)

f2d <- rbind(transform(r2[, c("Effect_Size", "Sample_Size", "method")], rate = r2$rate_hellbender, system = "Hellbender"),
             transform(r2[, c("Effect_Size", "Sample_Size", "method")], rate = r2$rate_nautilus, system = "Nautilus"))
f2 <- ggplot(mapping = aes(Sample_Size, rate, colour = labels[as.character(method)])) +
  geom_line(data = f2d[f2d$system == "Hellbender", ], linewidth = 0.6) +
  geom_point(data = f2d[f2d$system == "Nautilus", ], shape = 1, size = 2.2, stroke = 0.8) +
  facet_wrap(~Effect_Size) +
  scale_x_continuous(breaks = c(50, 100, 200)) +
  labs(x = "Sample size", y = "Power (%)", colour = "Method",
       title = "Table 2: power (lines = Hellbender, open circles = Nautilus)") +
  theme(legend.position = "right")
ggsave("results/figures/fig_table2_power.png", f2, width = 7.5, height = 3.4, dpi = 200)

pods$start_min <- as.numeric(difftime(pods$started, t0, units = "mins"))
pods$end_min <- as.numeric(difftime(pods$finished, t0, units = "mins"))
pods$create_min <- as.numeric(difftime(pods$created, t0, units = "mins"))
pods <- pods[order(pods$created), ]
pods$row <- seq_len(nrow(pods))
g1 <- ggplot(pods) +
  geom_segment(aes(x = create_min, xend = start_min, y = row, yend = row), colour = "#e3a33b", linewidth = 0.25) +
  geom_segment(aes(x = start_min, xend = end_min, y = row, yend = row, colour = table), linewidth = 0.25) +
  scale_colour_manual(values = c(table1 = "#1f6fb2", table2 = "#2e9e5b"), labels = c("Table 1 run", "Table 2 run")) +
  labs(x = "Minutes since the first pod was created", y = "Pod (in creation order)", colour = NULL,
       title = "A. Pod timeline (orange = waiting for scheduling and image pull)") +
  theme(legend.position = "top")
pl <- rbind(data.frame(phase = "Wait (created to started)", sec = pods$wait_sec),
            data.frame(phase = "Run (started to finished)", sec = pods$run_sec))
g2 <- ggplot(pl, aes(sec, fill = phase)) +
  geom_histogram(bins = 40, alpha = 0.7, position = "identity") +
  scale_x_log10(breaks = c(1, 10, 60, 300, 1200), labels = c("1 s", "10 s", "1 min", "5 min", "20 min")) +
  scale_fill_manual(values = c("Wait (created to started)" = "#e3a33b", "Run (started to finished)" = "#1f6fb2")) +
  labs(x = "Seconds (log scale)", y = "Pods", fill = NULL, title = "B. Per-pod wait vs run time") +
  theme(legend.position = "top")
ggsave("results/figures/fig_runtime.png", g1 + g2 + plot_layout(widths = c(1.4, 1)), width = 9, height = 3.8, dpi = 200)

print(run_summary)
print(sim_match)
cat("\nTable 1 rows outside the 95% binomial range:", sum(!t1$within_binomial_95), "of", nrow(t1), "\n")
cat("Max |difference| vs Hellbender, Table 1:", max(abs(t1$diff_pp)), "pp; Table 2:", max(abs(r2$diff_pp)), "pp\n")
