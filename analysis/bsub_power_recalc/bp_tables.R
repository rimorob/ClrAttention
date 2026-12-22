# Headline tables from the outputs of bp_run.R (growth/deletion vs pseudobulk perturbation; blocked subsets
# where the dataset has them, random otherwise; profile noise with finite-pool correction).
root <- "/home/boris/Projects/ClrAttention/results/bsub_power_recalc"
sp <- read.csv(file.path(root, "spread_mdd_power.csv"))
oc <- read.csv(file.path(root, "outcome_probabilities.csv"))
jt <- read.csv(file.path(root, "outcome_joint.csv"))
pref <- function(df) { hb <- unique(df$dataset[df$kind == "blocked"]); df[df$kind == "blocked" | !(df$dataset %in% hb), ] }
sp <- pref(sp); oc <- pref(oc[oc$profile_noise == "fpc" & oc$scenario == "spent_effect", ]); jt <- pref(jt[jt$profile_noise == "fpc" & jt$scenario == "spent_effect", ])
key <- c("dataset_type", "n_profiles", "N_regulators")
m <- function(df, v) aggregate(df[[v]] ~ dataset_type + n_profiles + N_regulators, data = df, FUN = median)
out <- NULL
for (cn in c("A1 vs CLR", "A5 vs CLR")) {
  x <- sp[sp$contrast == cn, ]
  t1 <- aggregate(cbind(effect_log, sd_profile, sd_truth, sd_total, mdd_truth_only_holm2, mdd_total_holm2, power_written_holm2, power_total_holm2) ~ dataset_type + n_profiles + N_regulators, data = x, FUN = median)
  t1$contrast <- cn; out <- rbind(out, t1)
}
write.csv(out[, c("contrast", key, setdiff(names(out), c("contrast", key)))], file.path(root, "headline_mdd_power.csv"), row.names = FALSE)
w <- NULL
for (tv in c("total", "truth_only")) for (pr in c("A1", "A5")) {
  x <- oc[oc$test_variance == tv & oc$primary == pr, ]
  a <- aggregate(cbind(prob, prob_revised) ~ dataset_type + n_profiles + N_regulators + outcome, data = x, FUN = mean)
  a <- reshape(a, idvar = key, timevar = "outcome", direction = "wide")
  a$test_variance <- tv; a$primary <- pr; w <- rbind(w, a)
}
j <- aggregate(cbind(p_both_pass, p_any_pass) ~ dataset_type + n_profiles + N_regulators + test_variance, data = jt, FUN = mean)
w <- merge(w, j, by = c(key, "test_variance"))
write.csv(w[order(w$test_variance, w$primary, w$dataset_type, w$n_profiles, w$N_regulators), ], file.path(root, "headline_outcomes.csv"), row.names = FALSE)
cat("ok\n")
