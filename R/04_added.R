# Added after the main analysis: selection by drainage charting, hemoglobin >=11 stratum, pattern contrast, eICU baseline -> out/added.csv
suppressMessages({library(data.table); library(mice); library(splines); library(sandwich)}); set.seed(20261226)
R <- list(); put <- function(k, est = NA, lo = NA, hi = NA, p = NA, n = NA, txt = "") R[[length(R) + 1]] <<- data.table(k, est, lo, hi, p, n, txt)
rub <- function(b, v) { m <- length(b); q <- mean(b); B <- var(b); t <- mean(v) + (1 + 1/m) * B; df <- if (B < 1e-12) Inf else (m - 1) * (1 + mean(v) / ((1 + 1/m) * B))^2; s <- sqrt(t); c(q, q - qt(.975, df) * s, q + qt(.975, df) * s, 2 * pt(-abs(q / s), df)) }
A <- readRDS("private/an_all.rds"); A[, `:=`(prod9 = as.integer(ffp | pltx | cryo), anti = as.integer(p2y | oac), strict = as.integer(full & !is.na(full)), mx = fifelse(is.na(mx), 0, mx))]
inc <- A$stay_id %in% readRDS("private/an_mimic.rds")$stay_id; stopifnot(all(inc == (A$strict == 1 & A$mx < 200))); cat("target", nrow(A), "strict<200", sum(inc), "\n")
B <- A[!inc]; I <- A[inc]
for (z in list(c("Age, y","age"),c("Male sex","male"),c("Nonelective admission","urg"),c("CABG","cabg"),c("Valve surgery","valve"),c("Thoracic aortic surgery","aorta"),c("Heart failure","chf"),c("Chronic kidney disease","ckd"),c("Diabetes mellitus","dm"),c("Hemoglobin, g/dL","hb"),c("Platelets, x 10^9/L","plt"),c("Lactate, mmol/L","lac"),c("Vasopressor infusion","vaso"),c("Invasive ventilation","vent"),c("Red cell transfusion, hours 9 to 24","rbc"))) {
  f <- \(x) if (all(x %in% c(0, 1, NA))) sprintf("%d (%.1f)", sum(x), 100 * mean(x)) else sprintf("%.1f (%.1f\u2013%.1f)", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE)); x <- I[[z[2]]]; y <- B[[z[2]]]
  put(paste0("sel:", z[1]), est = (mean(x, na.rm = TRUE) - mean(y, na.rm = TRUE)) / sqrt((var(x, na.rm = TRUE) + var(y, na.rm = TRUE)) / 2), txt = paste(f(x), f(y), sep = "|")) }
put("sel:n", txt = paste(nrow(I), nrow(B), sep = "|")); put("sel:reason", txt = sprintf("%d no complete hourly charting; %d any interval >=200", sum(A$strict == 0), sum(A$strict == 1 & A$mx >= 200)))
M3 <- "ns(age,3)+male+yr+hr+map+ns(hb,3)+cr+plt+valve+ns(early,3)+cabg+aorta+urg+wt+chf+ckd+dm+liver+copd+af+inr+lac+vaso+inot+vent+orrbc+prod9+anti"
v <- c("age","male","yr","hr","map","hb","cr","plt","valve","early","cabg","aorta","urg","wt","chf","ckd","dm","liver","copd","af","inr","lac","vaso","inot","vent","orrbc","prod9","anti","ex","late","rbc")
IM <- function(d) { m <- mice(d[, ..v], m = 20, maxit = 5, method = "pmm", printFlag = FALSE); lapply(1:20, \(i) as.data.frame(complete(m, i))) }
run <- function(k, L, x = "ex", rhs = M3, w = NULL, term = x) { z <- sapply(L, \(d) { d$w_ <- if (is.null(w)) 1 else w[seq_len(nrow(d))]; m <- suppressWarnings(glm(as.formula(paste("rbc~", x, "+", rhs)), if (is.null(w)) binomial else quasibinomial, d, weights = w_)); V <- if (is.null(w)) vcov(m) else vcovHC(m, "HC0"); c(coef(m)[term], V[term, term]) }); s <- rub(z[1, ], z[2, ]); put(k, exp(s[1]), exp(s[2]), exp(s[3]), s[4], nrow(L[[1]]), "") }
# relaxed charting rule: at least one record in each window, every charted interval <200 mL
r <- A[both == TRUE & mx < 200]; Lr <- IM(r); for (i in 1:20) Lr[[i]]$late50 <- Lr[[i]]$late / 50
run("relaxed:binary", Lr); run("relaxed:per50", Lr, "late50"); put("relaxed:events", txt = sprintf("%d/%d (%.1f%%) vs %d/%d (%.1f%%)", r[ex == 1, sum(rbc)], r[ex == 1, .N], r[ex == 1, 100 * mean(rbc)], r[ex == 0, sum(rbc)], r[ex == 0, .N], r[ex == 0, 100 * mean(rbc)]))
# inverse probability of selection weights (complete hourly charting among at-risk untransfused patients)
A[, inc := as.integer(inc)]; sel <- glm(as.integer(strict == 1) ~ ns(age, 3) + male + yr + urg + cabg + valve + aorta + chf + ckd + dm + liver + copd + af + vaso + inot + vent + orrbc + prod9, binomial, A); w <- mean(A$strict) / fitted(sel); w <- pmin(pmax(w, quantile(w, .01)), quantile(w, .99)); wi <- w[A$inc == 1]
Li <- IM(A[inc == 1]); for (i in 1:20) Li[[i]]$late50 <- Li[[i]]$late / 50; run("ipsw:binary", Li, w = wi); run("ipsw:per50", Li, "late50", w = wi); put("ipsw:w", txt = sprintf("%.2f-%.2f", min(wi), max(wi)))
# hemoglobin >=11 g/dL at hour 9
M2 <- "age+male+yr+hr+map+hb+cr+plt+valve+ns(early,3)"; h <- lapply(Li, \(d) d[d$hb >= 11, ]); run("hb11:binary", h, rhs = M2); run("hb11:per50", h, "late50", rhs = M2)
for (i in 1:20) Li[[i]]$h11 <- as.integer(Li[[i]]$hb >= 11); run("hb11:interaction", Li, "ex*h11", term = "ex:h11")
# high-high versus high-low
e <- lapply(Li, \(d) d[d$early >= 100, ]); run("high-high vs high-low", e); put("miss", txt = paste(sapply(v, \(x) sprintf("%s %.1f", x, 100 * mean(is.na(A[inc == 1][[x]])))), collapse = "; "))
# eICU baseline
b <- readRDS("private/an_eicu.rds"); f <- \(x) if (all(x %in% c(0, 1, NA))) sprintf("%d (%.1f)", sum(x), 100 * mean(x)) else sprintf("%.1f (%.1f\u2013%.1f)", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
for (z in list(c("Age, y","age"),c("Male sex","male"),c("Valve surgery","valve"),c("Drainage hours 4 to <6, mL","early"),c("Drainage hours 6 to <8, mL","late"),c("Hemoglobin, g/dL","hb"),c("Platelets, x 10^9/L","plt"),c("Creatinine, mg/dL","cr"),c("MAP, mm Hg","map"),c("Vasopressor infusion","vaso"))) put(paste0("eicu:", z[1]), txt = paste(f(b[ex == 0][[z[2]]]), f(b[ex == 1][[z[2]]]), sep = "|"))
put("eicu:n", txt = paste(b[ex == 0, .N], b[ex == 1, .N], sep = "|")); put("eicu:hosp", n = uniqueN(b$hospitalid)); a <- readRDS("private/an_mimic.rds"); put("cv:gap", txt = sprintf("%.1f", a[rbc == 1, median(rbch)])); put("obs", n = a[, sum(endh < 24)])
x <- rbindlist(R); fwrite(x, "out/added.csv"); options(width = 200); print(x, nrows = 99)
