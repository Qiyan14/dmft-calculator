# ==========================================================================
# 10_Risk_Drivers_DMFT.R
# ==========================================================================
# Which part of DMFT (decayed, missing or filled teeth) the calculator's risk
# follows. The calculator's model sees only total DMFT (high vs low), so this
# script takes each participant's risk from the calculator's equation and
# relates it to that participant's D, M and F counts.
#
# HOW TO RUN
#   1. In a fresh R session, run the preprocessing script with the settings of
#      the run (it creates data.dfPH, data.df6_cleaned and stats_PH).
#   2. source("10_Risk_Drivers_DMFT.R")
#
# WHAT IT DOES
#   - refits the calculator's model (HD on the biomarker and age, as script
#     04b) and, when the calculator's model file is found, checks the refit
#     against it;
#   - splits each participant's log-odds into the biomarker's part and age's
#     part (both in the direction of risk: a higher part = a higher risk);
#   - Table 1: Spearman correlation of the risk, the biomarker's part and
#     age's part with D, M, F and total DMFT;
#   - Table 2: D, M and F together (standardized regression of the log-odds),
#     with each count's own share of the variation in risk;
#   - Table 3: each count on the biomarker and age together (negative binomial
#     regression): the ratio of the count per doubling of the biomarker at a
#     given age, and per 10 years of age at a given biomarker level.
#
# OUTPUTS (in OUT_DIR)
#   DMFT_risk_drivers.txt   the three tables and how to read them
#   DMFT_risk_drivers.csv   the same tables, one row per estimate
#   DMFT_risk_drivers.png   risk against each count
# No participant-level values are written to the text or CSV files.
# ==========================================================================


# ==========================================================================
# 1) SETTINGS
# ==========================================================================
MARKER     <- "Bacteroides_heparinolyticus"     # the calculator's biomarker (column of data.dfPH)
AGE        <- "Age_DOS"                         # age (column of data.dfPH)
COMPONENTS <- c("Decayed (D)" = "Teeth_wCarries",   # columns of data.df6_cleaned
                "Missing (M)" = "Missing_Teeth",
                "Filled (F)"  = "Restored_Teeth")
CASE       <- "HD"                              # condL label of the high-DMFT group
# The calculator's model file, to check the refit against. NULL = looked for in
# the working directory and in script 04b's output folder; the check is skipped
# when no file is found.
MODEL_CSV  <- NULL
OUT_DIR    <- "DMFT_risk_drivers"
CHECK_TOL  <- 1e-4                              # largest relative difference from the model file


# ==========================================================================
# 2) DATA OF THE RUN
# ==========================================================================
for (.o in c("data.dfPH", "data.df6_cleaned"))
  if (!exists(.o))
    stop(sprintf("%s not found: run the preprocessing script first, in this R session.", .o), call. = FALSE)
.need <- c("StudyID", "condL", MARKER, AGE)
.miss <- setdiff(.need, names(data.dfPH))
if (length(.miss)) stop("Not in data.dfPH: ", paste(.miss, collapse = ", "), call. = FALSE)
.miss <- setdiff(c("StudyID", unname(COMPONENTS)), names(data.df6_cleaned))
if (length(.miss)) stop("Not in data.df6_cleaned: ", paste(.miss, collapse = ", "), call. = FALSE)

DAT <- as.data.frame(data.dfPH)[, .need]
DAT <- DAT[stats::complete.cases(DAT), , drop = FALSE]
DAT$y <- as.integer(as.character(DAT$condL) == CASE)
if (!any(DAT$y == 1) || !any(DAT$y == 0)) stop("condL in data.dfPH needs both groups (", CASE, " and the other).", call. = FALSE)

.src <- as.data.frame(data.df6_cleaned)
if (anyDuplicated(.src$StudyID[.src$StudyID %in% DAT$StudyID]))
  stop("A StudyID of the cohort appears more than once in data.df6_cleaned.", call. = FALSE)
.rows <- match(DAT$StudyID, .src$StudyID)
if (anyNA(.rows)) stop("Some participants of data.dfPH are not in data.df6_cleaned.", call. = FALSE)
CNT <- as.data.frame(lapply(COMPONENTS, function(v) suppressWarnings(as.numeric(.src[[v]][.rows]))), check.names = FALSE)
names(CNT) <- names(COMPONENTS)
if (anyNA(CNT)) stop("A decayed, missing or filled count is missing for a participant of the cohort.", call. = FALSE)
TOTAL <- rowSums(CNT)
# The groups come from a cutoff on D + M + F, so the totals of the two groups must not overlap.
if (min(TOTAL[DAT$y == 1]) <= max(TOTAL[DAT$y == 0]))
  stop("D + M + F does not separate the two groups: COMPONENTS are not the columns that define DMFT in this run.", call. = FALSE)

N <- nrow(DAT); N_CASE <- sum(DAT$y == 1); N_REF <- N - N_CASE


# ==========================================================================
# 3) THE CALCULATOR'S MODEL AND EACH PARTICIPANT'S RISK
# ==========================================================================
.d  <- data.frame(y = DAT$y, B = as.numeric(DAT[[MARKER]]), Age = as.numeric(DAT[[AGE]]))
FIT <- stats::glm(y ~ B + Age, data = .d, family = stats::binomial())
CO  <- stats::coef(FIT)

# check against the calculator's model file (model-scale coefficients)
if (is.null(MODEL_CSV)) {
  .cand <- c("dmft_age_model.csv", file.path("DMFT_single_biomarker_equation_Biomarkers_Age", "dmft_age_model.csv"))
  MODEL_CSV <- .cand[file.exists(.cand)][1]
}
MODEL_TAB <- NULL
MODEL_NOTE <- "Calculator model file not found: the refit was not checked against it."
if (!is.na(MODEL_CSV) && file.exists(MODEL_CSV)) {
  MODEL_TAB <- utils::read.csv(MODEL_CSV, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8")
  .file <- MODEL_TAB$Estimate_model_scale[match(c("(Intercept)", MARKER, AGE), MODEL_TAB$Term)]
  if (anyNA(.file)) stop("The model file has no model-scale coefficient for the intercept, ", MARKER, " or ", AGE, ".", call. = FALSE)
  .rel <- max(abs(unname(CO) - .file) / pmax(abs(.file), 1e-12))
  if (.rel > CHECK_TOL)
    stop(sprintf(paste("\n\n===== THIS SESSION DOES NOT MATCH THE CALCULATOR'S MODEL =====\n  Refit %s; model file %s",
                       "(largest relative difference %.3g).\n  Run the preprocessing with the settings of the run.\n"),
                 paste(signif(unname(CO), 6), collapse = ", "), paste(signif(.file, 6), collapse = ", "), .rel), call. = FALSE)
  MODEL_NOTE <- sprintf("Refit checked against %s (largest relative difference %.2g).", basename(MODEL_CSV), .rel)
}

LP     <- as.numeric(stats::predict(FIT, type = "link"))    # log-odds
RISK   <- stats::plogis(LP)
PART_B <- CO[["B"]]   * .d$B                               # the biomarker's part of the log-odds
PART_A <- CO[["Age"]] * .d$Age                             # age's part of the log-odds

# log2(raw + delta) of the biomarker, for "per doubling": the column of data.dfPH is standardized to the
# reference group, so it is converted back with that group's mean and SD
L_UNIT <- "per doubling of the biomarker"
.mu <- .sd <- NA_real_
if (exists("stats_PH") && is.data.frame(stats_PH) && all(c("Column", "Mean", "SD") %in% names(stats_PH)) &&
    MARKER %in% stats_PH$Column) {
  .mu <- stats_PH$Mean[match(MARKER, stats_PH$Column)]; .sd <- stats_PH$SD[match(MARKER, stats_PH$Column)]
} else if (!is.null(MODEL_TAB) && all(c("LD_mean_log2", "LD_SD_log2") %in% names(MODEL_TAB))) {
  .mu <- MODEL_TAB$LD_mean_log2[match(MARKER, MODEL_TAB$Term)]; .sd <- MODEL_TAB$LD_SD_log2[match(MARKER, MODEL_TAB$Term)]
}
if (is.finite(.mu) && is.finite(.sd) && .sd > 0) {
  L <- .d$B * .sd + .mu
} else {
  L <- .d$B; L_UNIT <- "per reference-group SD of the biomarker"
}


# ==========================================================================
# 4) TABLE 1: WHAT THE RISK FOLLOWS
# ==========================================================================
.sp <- function(x, y) {
  ct <- suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value)
}
.outcomes <- c(as.list(CNT), list("Total DMFT" = TOTAL))
TAB1 <- do.call(rbind, lapply(names(.outcomes), function(k) {
  r <- .sp(RISK, .outcomes[[k]]); b <- .sp(PART_B, .outcomes[[k]]); a <- .sp(PART_A, .outcomes[[k]])
  data.frame(Count = k, Risk_rho = r[["rho"]], Risk_p = r[["p"]], Biomarker_part_rho = b[["rho"]], Biomarker_part_p = b[["p"]],
             Age_part_rho = a[["rho"]], Age_part_p = a[["p"]], stringsAsFactors = FALSE)
}))


# ==========================================================================
# 5) TABLE 2: D, M AND F TOGETHER
# ==========================================================================
.z  <- as.data.frame(scale(CNT)); names(.z) <- c("D", "M", "Fl")
.z$lp <- as.numeric(scale(LP))
FIT2 <- stats::lm(lp ~ D + M + Fl, data = .z)
.s2  <- summary(FIT2)
.r2  <- .s2$r.squared
.own <- vapply(c("D", "M", "Fl"), function(k)
  .r2 - summary(stats::lm(stats::reformulate(setdiff(c("D", "M", "Fl"), k), response = "lp"), data = .z))$r.squared, numeric(1))
TAB2 <- data.frame(Count = names(COMPONENTS), Std_coefficient = unname(stats::coef(FIT2)[c("D", "M", "Fl")]),
                   p = unname(.s2$coefficients[c("D", "M", "Fl"), "Pr(>|t|)"]), Own_share_R2 = unname(.own), stringsAsFactors = FALSE)


# ==========================================================================
# 6) TABLE 3: EACH COUNT ON THE BIOMARKER AND AGE
# ==========================================================================
.count_model <- function(cnt) {
  dd <- data.frame(cnt = cnt, L = L, Age10 = .d$Age / 10)
  fit <- NULL; how <- "negative binomial"
  if (requireNamespace("MASS", quietly = TRUE))
    fit <- tryCatch(withCallingHandlers(MASS::glm.nb(cnt ~ L + Age10, data = dd),
                                        warning = function(w) invokeRestart("muffleWarning")), error = function(e) NULL)
  if (is.null(fit) || !isTRUE(fit$converged) || !is.finite(fit$theta) || fit$theta > 1e4) {   # no overdispersion to model
    fit <- stats::glm(cnt ~ L + Age10, data = dd, family = stats::quasipoisson()); how <- "quasi-Poisson"
  }
  cf <- summary(fit)$coefficients
  data.frame(Biomarker_ratio = exp(cf["L", 1]), Biomarker_p = cf["L", 4],
             Age_ratio_per_10y = exp(cf["Age10", 1]), Age_p = cf["Age10", 4], Model = how, stringsAsFactors = FALSE)
}
TAB3 <- cbind(Count = names(COMPONENTS), do.call(rbind, lapply(CNT, .count_model)), stringsAsFactors = FALSE)
rownames(TAB3) <- NULL


# ==========================================================================
# 7) OUTPUT
# ==========================================================================
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)
.p   <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
.top <- function(x) names(COMPONENTS)[which.max(x)]
.k1  <- which.max(abs(TAB1$Risk_rho[1:3])); .k2 <- which.max(TAB2$Own_share_R2); .k3 <- which.min(TAB3$Biomarker_p)

TXT <- c(
  "DMFT RISK DRIVERS: which of D, M and F the calculator's risk follows",
  sprintf("Run on %s. %d participants (%d high DMFT, %d low DMFT). Biomarker: %s.", format(Sys.Date()), N, N_CASE, N_REF, MARKER),
  MODEL_NOTE,
  sprintf("Spread of the two parts of the log-odds across participants (SD): biomarker %.2f, age %.2f.", stats::sd(PART_B), stats::sd(PART_A)),
  "",
  "TABLE 1. Spearman correlation with each count (rho, p). A positive rho = more of that count, higher risk.",
  sprintf("  %-13s %-18s %-18s %-18s", "Count", "Risk", "Biomarker's part", "Age's part"),
  sprintf("  %-13s %-18s %-18s %-18s", TAB1$Count,
          sprintf("%+.2f (%s)", TAB1$Risk_rho, .p(TAB1$Risk_p)),
          sprintf("%+.2f (%s)", TAB1$Biomarker_part_rho, .p(TAB1$Biomarker_part_p)),
          sprintf("%+.2f (%s)", TAB1$Age_part_rho, .p(TAB1$Age_part_p))),
  "",
  sprintf("TABLE 2. D, M and F together (standardized regression of the log-odds; R2 = %.2f).", .r2),
  "  Own share = the R2 lost when that count is left out.",
  sprintf("  %-13s %-16s %-10s %-10s", "Count", "Std coefficient", "p", "Own share"),
  sprintf("  %-13s %-16s %-10s %-10s", TAB2$Count, sprintf("%+.2f", TAB2$Std_coefficient), .p(TAB2$p), sprintf("%.3f", TAB2$Own_share_R2)),
  "",
  sprintf("TABLE 3. Each count on the biomarker and age together. Ratio of the count %s (at a given age)", L_UNIT),
  "  and per 10 years of age (at a given biomarker level). A ratio below 1 = fewer teeth with that status.",
  sprintf("  %-13s %-22s %-22s %-18s", "Count", "Biomarker ratio (p)", "Age ratio/10 y (p)", "Model"),
  sprintf("  %-13s %-22s %-22s %-18s", TAB3$Count, sprintf("%.3f (%s)", TAB3$Biomarker_ratio, .p(TAB3$Biomarker_p)),
          sprintf("%.3f (%s)", TAB3$Age_ratio_per_10y, .p(TAB3$Age_p)), TAB3$Model),
  "",
  "READING THE TABLES",
  sprintf("  The risk follows %s most closely (rho %+.2f).", TAB1$Count[.k1], TAB1$Risk_rho[.k1]),
  sprintf("  With the three counts together, %s has the largest own share of the variation in risk (%.3f of R2 %.2f).",
          TAB2$Count[.k2], TAB2$Own_share_R2[.k2], .r2),
  sprintf("  At a given age, the biomarker is most clearly related to %s (ratio %.3f %s, p %s).",
          TAB3$Count[.k3], TAB3$Biomarker_ratio[.k3], L_UNIT, .p(TAB3$Biomarker_p[.k3])),
  "  These describe this cohort; the calculator itself takes only the biomarker and age and does not know a person's D, M and F.")
writeLines(TXT, file.path(OUT_DIR, "DMFT_risk_drivers.txt"), useBytes = TRUE)

.long <- rbind(
  data.frame(Table = "1 Spearman", Count = rep(TAB1$Count, 3), Quantity = rep(c("Risk", "Biomarker part", "Age part"), each = nrow(TAB1)),
             Estimate = c(TAB1$Risk_rho, TAB1$Biomarker_part_rho, TAB1$Age_part_rho),
             p = c(TAB1$Risk_p, TAB1$Biomarker_part_p, TAB1$Age_part_p), Note = "rho", stringsAsFactors = FALSE),
  data.frame(Table = "2 Together", Count = rep(TAB2$Count, 2), Quantity = rep(c("Std coefficient", "Own share of R2"), each = nrow(TAB2)),
             Estimate = c(TAB2$Std_coefficient, TAB2$Own_share_R2), p = c(TAB2$p, rep(NA, nrow(TAB2))),
             Note = sprintf("R2 %.4f", .r2), stringsAsFactors = FALSE),
  data.frame(Table = "3 Count models", Count = rep(TAB3$Count, 2), Quantity = rep(c(paste("Ratio", L_UNIT), "Ratio per 10 years of age"), each = nrow(TAB3)),
             Estimate = c(TAB3$Biomarker_ratio, TAB3$Age_ratio_per_10y), p = c(TAB3$Biomarker_p, TAB3$Age_p),
             Note = rep(TAB3$Model, 2), stringsAsFactors = FALSE))
utils::write.csv(.long, file.path(OUT_DIR, "DMFT_risk_drivers.csv"), row.names = FALSE, na = "")

grDevices::png(file.path(OUT_DIR, "DMFT_risk_drivers.png"), width = 2400, height = 900, res = 300)
graphics::par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.2, 0.8), mgp = c(2.4, 0.8, 0))
for (k in names(COMPONENTS)) {
  x <- CNT[[k]]
  graphics::plot(jitter(x, amount = 0.15), 100 * RISK, pch = ifelse(DAT$y == 1, 16, 1), col = "grey30", cex = 0.8,
                 xlab = sub(" \\(", " teeth (", k), ylab = "Estimated risk of high DMFT (%)", ylim = c(0, 100), las = 1,
                 main = sprintf("rho = %+.2f", TAB1$Risk_rho[TAB1$Count == k]), font.main = 1, cex.main = 1)
  if (length(unique(x)) > 3) {
    lw <- stats::lowess(x, 100 * RISK)
    graphics::lines(lw$x, pmin(pmax(lw$y, 0), 100), lwd = 2)       # the smooth line kept inside 0-100%
  }
}
graphics::legend("bottomright", legend = c("High DMFT", "Low DMFT"), pch = c(16, 1), col = "grey30", bty = "n", cex = 0.8)
grDevices::dev.off()

cat(paste(TXT, collapse = "\n"), "\n\n")
cat("Written to", normalizePath(OUT_DIR, winslash = "/"), "\n")
