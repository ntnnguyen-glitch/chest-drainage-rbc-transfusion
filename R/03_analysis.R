# Main, secondary, confounding, subgroup, sensitivity and eICU analyses -> out/results.csv
suppressMessages({library(data.table); library(survival); library(mice); library(splines); library(pROC); library(MatchIt); library(WeightIt); library(cobalt); library(sandwich); library(rms); library(ggplot2)})
set.seed(20261225); a <- readRDS("private/an_mimic.rds"); R <- list()
put <- function(block, analysis, metric, est = NA, lo = NA, hi = NA, p = NA, n = NA, events = "", txt = "") R[[length(R) + 1]] <<- data.table(block, analysis, metric, n, events, est, lo, hi, p, txt)
a[, `:=`(late50 = late / 50, early50 = early / 50, prod9 = as.integer(ffp | pltx | cryo), anti = as.integer(p2y | oac), row = .I)]
nt <- function(y, d = a, g = "ex") { z <- d[!is.na(get(y))]; f <- function(k) sprintf("%d/%d (%.1f%%)", sum(z[get(g) == k][[y]]), z[get(g) == k, .N], 100 * mean(z[get(g) == k][[y]])); paste(f(1), "vs", f(0)) }
# ---- multiple imputation (m = 20)
v3 <- c("age","male","yr","hr","map","hb","cr","plt","valve","early","cabg","aorta","urg","wt","chf","ckd","dm","liver","copd","af","inr","lac","vaso","inot","vent","orrbc","prod9","anti","hbfall","d0_4","cryst","coll")
iv <- c(v3, "ex", "late", "rbc", "ptt", "fib", "ph", "temp"); mi <- mice(a[, ..iv], m = 20, maxit = 5, method = "pmm", printFlag = FALSE); M <- lapply(1:20, \(i) cbind(as.data.table(complete(mi, i)), a[, .SD, .SDcols = setdiff(names(a), iv)]))
M1 <- "age+male+yr"; M2 <- "age+male+yr+hr+map+hb+cr+plt+valve+ns(early,3)"
M3 <- "ns(age,3)+male+yr+hr+map+ns(hb,3)+cr+plt+valve+ns(early,3)+cabg+aorta+urg+wt+chf+ckd+dm+liver+copd+af+inr+lac+vaso+inot+vent+orrbc+prod9+anti"
rub <- function(b, v) { m <- length(b); q <- mean(b); B <- var(b); t <- mean(v) + (1 + 1/m) * B; df <- if (B < 1e-12) Inf else (m - 1) * (1 + mean(v) / ((1 + 1/m) * B))^2; s <- sqrt(t); c(q, q - qt(.975, df) * s, q + qt(.975, df) * s, 2 * pt(-abs(q / s), df)) }
fit <- function(y, rhs, x = "ex", sub = NULL, kind = "logit", tm = NULL, term = x, w = NULL, DD = M) {
  z <- lapply(DD, \(d) { if (!is.null(sub)) d <- d[eval(sub)]; d <- as.data.frame(d)
    if (kind == "logit") m <- glm(as.formula(paste(y, "~", x, "+", rhs)), binomial, d)
    if (kind == "pois") m <- glm(as.formula(paste(y, "~", x, "+", rhs)), poisson, d)
    if (kind == "lm") m <- lm(as.formula(paste(y, "~", x, "+", rhs)), d)
    if (kind == "cox") m <- coxph(as.formula(sprintf("Surv(%s,%s)~%s+%s", tm, y, x, rhs)), d)
    V <- if (kind %in% c("pois", "lm")) vcovHC(m, type = "HC0") else vcov(m); list(b = coef(m)[term], v = V[cbind(term, term)]) })
  s <- sapply(seq_along(term), \(k) rub(sapply(z, \(q) q$b[k]), sapply(z, \(q) q$v[k]))); colnames(s) <- term; s }
E1 <- function(s, k = 1) list(exp(s[1, k]), exp(s[2, k]), exp(s[3, k]), s[4, k])
P <- function(block, an, metric, s, n = NA, ev = "", k = 1, txt = "") { e <- E1(s, k); put(block, an, metric, e[[1]], e[[2]], e[[3]], e[[4]], n, ev, txt) }
N <- nrow(a); ev <- nt("rbc")
# ================= 1. PRIMARY
for (k in 1:4) { rh <- c("1", M1, M2, M3)[k]; nm <- c("Unadjusted","Model 1","Model 2","Model 3")[k]; P("1A", nm, "OR", fit("rbc", rh), N, ev); P("1A", nm, "RR", fit("rbc", rh, kind = "pois"), N, ev); P("1A", nm, "HR", fit("rbc", rh, kind = "cox", tm = "t24"), N, ev) }
sd1 <- survdiff(Surv(t24, rbc) ~ ex, a); put("1B", "Kaplan-Meier, log-rank", "chi2", sd1$chisq, p = pchisq(sd1$chisq, 1, lower = FALSE), n = N)
gc <- function(d) { m <- glm(as.formula(paste("rbc~ex+", M3)), binomial, d); p1 <- mean(predict(m, transform(d, ex = 1), type = "response")); p0 <- mean(predict(m, transform(d, ex = 0), type = "response")); c(p1, p0) }
g0 <- rowMeans(sapply(M, \(d) gc(as.data.frame(d)))); gb <- replicate(500, { d <- as.data.frame(M[[sample(20, 1)]]); suppressWarnings(gc(d[sample(N, replace = TRUE), ])) }); rd <- gb[1, ] - gb[2, ]
z <- (g0[1] - g0[2]) / sd(rd); put("1B", "Standardized risk difference (500 bootstraps)", "RD", 100 * (g0[1] - g0[2]), 100 * quantile(rd, .025), 100 * quantile(rd, .975), 2 * pnorm(-abs(z)), N, sprintf("%.1f%% vs %.1f%%", 100 * g0[1], 100 * g0[2]))
P("1C", "Per 50 mL, hours 6 to <8", "OR", fit("rbc", M3, "late50"), N)
P("1C", "Per 50 mL, hours 4 to <6 (same model)", "OR", fit("rbc", sub("ns\\(early,3\\)", "early50", M3), "late50", term = c("late50", "early50")), N, k = 2)
for (d in M) d[, cat := cut(late, c(-1, 49.9, 99.9, 149.9, 1e4), labels = c("c0", "c50", "c100", "c150"))]; a[, cat := M[[1]]$cat]
s <- fit("rbc", M3, "cat", term = c("catc50", "catc100", "catc150")); cc <- a[, .(n = .N, e = sum(rbc)), cat][order(cat)]; lb <- c("<50 mL", "50-<100 mL", "100-<150 mL", ">=150 mL")
for (k in 1:4) { e <- if (k == 1) list(1, NA, NA, NA) else E1(s, k - 1); put("1D", lb[k], "OR", e[[1]], e[[2]], e[[3]], e[[4]], cc$n[k], sprintf("%d (%.1f%%)", cc$e[k], 100 * cc$e[k] / cc$n[k])) }
for (d in M) d[, ct := as.integer(cat)]; P("1D", "Trend per category", "OR", fit("rbc", M3, "ct"), N)
s <- fit("rbc", gsub("\\+ns\\(early,3\\)", "", M3), "pat", term = paste0("pat", levels(a$pat)[-1])); cc <- a[, .(n = .N, e = sum(rbc)), pat][order(pat)]
for (k in 1:4) { e <- if (k == 1) list(1, NA, NA, NA) else E1(s, k - 1); put("1E", levels(a$pat)[k], "OR", e[[1]], e[[2]], e[[3]], e[[4]], cc$n[k], sprintf("%d (%.1f%%)", cc$e[k], 100 * cc$e[k] / cc$n[k])) }
# Hb x drainage matrix
a[, hbg := cut(hb, c(0, 9, 10, 11, 30), right = FALSE, labels = c("<9", "9-<10", "10-<11", ">=11"))]
for (h in levels(a$hbg)) for (x in 0:1) { d <- a[hbg == h & ex == x]; b <- binom.test(sum(d$rbc), nrow(d))$conf.int; put("1F", h, paste0("risk", x), 100 * mean(d$rbc), 100 * b[1], 100 * b[2], n = nrow(d), events = sprintf("%d/%d", sum(d$rbc), nrow(d)), p = if (x == 1) fisher.test(table(a[hbg == h]$ex, a[hbg == h]$rbc))$p.value else NA) }
# spline, incremental value (first imputed set)
D <- as.data.frame(M[[1]]); f0 <- glm(as.formula(paste("rbc~", M3)), binomial, D); f1 <- update(f0, . ~ . + late); f2 <- update(f0, . ~ . + ns(late, 3))
lr <- function(x, y) { q <- anova(x, y, test = "Chisq"); q$`Pr(>Chi)`[2] }
put("1G", "Spline, overall P", "RCS", p = lr(f0, f2), n = N); put("1G", "Spline, P for nonlinearity", "RCS", p = lr(f1, f2), n = N)
nri <- function(p0, p1, y) { u <- p1 > p0; (mean(u[y == 1]) - mean(!u[y == 1])) + (mean(!u[y == 0]) - mean(u[y == 0])) }; idi <- function(p0, p1, y) (mean(p1[y == 1]) - mean(p0[y == 1])) - (mean(p1[y == 0]) - mean(p0[y == 0]))
inc <- function(nm, m0, m1) { p0 <- fitted(m0); p1 <- fitted(m1); y <- D$rbc; r0 <- roc(y, p0, quiet = TRUE); r1 <- roc(y, p1, quiet = TRUE); ci <- \(r) { q <- ci.auc(r); sprintf("%.3f (%.3f-%.3f)", q[2], q[1], q[3]) }
  B <- replicate(500, { i <- sample(N, replace = TRUE); c(nri(p0[i], p1[i], y[i]), idi(p0[i], p1[i], y[i])) }); pv <- \(e, b) 2 * pnorm(-abs(e / sd(b)))
  put("1G", paste0(nm, ": AUC"), "AUC", as.numeric(auc(r1) - auc(r0)), p = roc.test(r0, r1)$p.value, txt = paste(ci(r0), "->", ci(r1)), n = N); put("1G", paste0(nm, ": likelihood ratio"), "LR", p = lr(m0, m1), n = N)
  e <- nri(p0, p1, y); put("1G", paste0(nm, ": continuous NRI"), "NRI", e, quantile(B[1, ], .025), quantile(B[1, ], .975), pv(e, B[1, ]), N); e <- idi(p0, p1, y); put("1G", paste0(nm, ": IDI"), "IDI", e, quantile(B[2, ], .025), quantile(B[2, ], .975), pv(e, B[2, ]), N) }
inc("Added to Model 3", f0, f1); h0 <- glm(rbc ~ ns(hb, 3), binomial, D); inc("Added to hemoglobin alone", h0, update(h0, . ~ . + late))
op <- mean(replicate(200, { i <- sample(N, replace = TRUE); m <- suppressWarnings(update(f1, data = D[i, ])); as.numeric(auc(roc(D$rbc[i], fitted(m), quiet = TRUE)) - auc(roc(D$rbc, predict(m, D, type = "response"), quiet = TRUE))) })); put("1G", "Optimism-corrected AUC (200 bootstraps), Model 3 + drainage", "AUCc", as.numeric(auc(roc(D$rbc, fitted(f1), quiet = TRUE))) - op, n = N)
nb <- \(p, t) mean(p >= t & D$rbc == 1) - mean(p >= t & D$rbc == 0) * t / (1 - t); for (t in c(.1, .15, .2)) put("1G", sprintf("Net benefit at %d%% threshold", 100 * t), "NB", nb(fitted(f1), t), txt = sprintf("%.4f without drainage; %.4f treat all", nb(fitted(f0), t), mean(D$rbc) - mean(1 - D$rbc) * t / (1 - t)), n = N)
# ================= 3. CONFOUNDING (needed by secondary block)
D$pm <- 0; ff <- as.formula(paste("ex~", M3)); W <- weightit(ff, D, method = "glm", estimand = "ATE", stabilize = TRUE); W <- trim(W, at = .99, lower = TRUE); O <- weightit(ff, D, method = "glm", estimand = "ATO")
mt <- matchit(ff, D, method = "nearest", caliper = .2, ratio = 1); md <- match.data(mt)
wf <- function(y, w, d = D, cl = NULL, rhs = "1") { d$w_ <- w; m <- suppressWarnings(glm(as.formula(paste(y, "~ex+", rhs)), quasibinomial, d, weights = w_)); V <- if (is.null(cl)) vcovHC(m, "HC0") else vcovCL(m, cl); b <- coef(m)["ex"]; s <- sqrt(V["ex", "ex"]); matrix(c(b, b - 1.96 * s, b + 1.96 * s, 2 * pnorm(-abs(b / s))), 4) }
smd <- \(w) { b <- bal.tab(ff, D, weights = w, method = "weighting", s.d.denom = "pooled", binary = "std", un = TRUE)$Balance; c(max(abs(b$Diff.Un), na.rm = TRUE), max(abs(b$Diff.Adj), na.rm = TRUE)) }
ms <- max(abs(bal.tab(mt, binary = "std")$Balance$Diff.Adj), na.rm = TRUE); s1 <- smd(W$weights); s2 <- smd(O$weights)
P("3", "Stabilized IPTW, truncated at 1st and 99th percentiles", "OR", wf("rbc", W$weights), N, txt = sprintf("%.2f -> %.2f", s1[1], s1[2])); P("3", "Overlap weighting", "OR", wf("rbc", O$weights), N, txt = sprintf("%.2f -> %.2f", s2[1], s2[2]))
P("3", "Propensity score matching 1:1 (caliper 0.2)", "OR", wf("rbc", md$weights, md, md$subclass), nrow(md), nt("rbc", as.data.table(md)), txt = sprintf("%.2f -> %.2f", s1[1], ms))
P("3", "Doubly robust (IPTW + Model 3)", "OR", wf("rbc", W$weights, rhs = M3), N)
cx <- a[complete.cases(a[, ..v3])]; P("3", "Complete cases", "OR", fit("rbc", M3, DD = list(cx, cx)), nrow(cx))
P("3", "Model 3 + drainage hours 0 to <4, hemoglobin change since admission, fluids", "OR", fit("rbc", paste0(M3, "+d0_4+hbfall+cryst+coll")), N); P("3", "Model 3 + fibrinogen, PTT, pH, temperature", "OR", fit("rbc", paste0(M3, "+fib+ptt+ph+temp")), N)
ph <- cox.zph(coxph(as.formula(paste("Surv(t24,rbc)~ex+", M3)), D)); for (d in M) d[, sid := .I]
hs <- function(lo, hi) { z <- sapply(M, \(d) { d <- as.data.frame(d); d <- d[d$t24 > lo, ]; d$s_ <- pmin(d$t24, hi); d$e_ <- as.integer(d$rbc == 1 & d$t24 <= hi); m <- coxph(as.formula(paste("Surv(s_,e_)~ex+", M3)), d); c(coef(m)["ex"], vcov(m)["ex", "ex"]) }); matrix(rub(z[1, ], z[2, ]), 4) }
P("3s", "HR hours 9-12", "HR", hs(0, 3), N); P("3s", "HR hours 12-24", "HR", hs(3, 15), a[t24 > 3, .N])
put("3", "Schoenfeld test, exposure", "PH", p = ph$table["ex", "p"], n = N)
rr <- fit("rbc", M3, kind = "pois"); r <- exp(rr[1:2, 1]); ev2 <- r + sqrt(r * (r - 1)); put("3", "E-value (adjusted RR)", "E-value", ev2[1], ev2[2], txt = sprintf("%.2f / %.2f", ev2[1], ev2[2]))
# ================= 2. SECONDARY
a[, hblast := fifelse(is.na(hblast), hb, hblast)]; a[, `:=`(rbc_lo = as.integer(rbc & hblast < 8), rbc_hi = as.integer(rbc & hblast >= 8))]; for (i in 1:20) M[[i]][, `:=`(rbc_lo = a$rbc_lo, rbc_hi = a$rbc_hi)]
D$rbc_lo <- a$rbc_lo; D$rbc_hi <- a$rbc_hi
sec <- c(rbc48 = "Red cell transfusion, hours 9 to 48", rbc2 = "Two or more red cell administrations", rbc_hi = "Red cells with last hemoglobin >=8 g/dL", rbc_lo = "Red cells with last hemoglobin <8 g/dL", hemo = "Plasma, platelets, or cryoprecipitate", anyprod = "Any blood component", drop15 = "Hemoglobin decrease >=1.5 g/dL", drop2 = "Hemoglobin decrease >=2 g/dL", hb8 = "Lowest hemoglobin <8 g/dL", hi200 = "Any later hour with drainage >=200 mL", reexp = "Reexploration or control of bleeding", rbs = "Procedure for retained blood or effusion within 30 days", vent24 = "Ventilation >24 hours", vaso24 = "Vasopressor at hour 24", aki = "Acute kidney injury (creatinine)", icu3 = "ICU stay >3 days", hosp = "In-hospital mortality", dth30 = "30-day mortality", dth365 = "One-year mortality")
for (y in names(sec)) { ne <- sum(a[[y]], na.rm = TRUE); rh <- if (ne >= 150) M3 else if (ne >= 60) M2 else "age+hb+early"; mdl <- if (ne >= 150) "Model 3" else if (ne >= 60) "Model 2" else "Reduced"
  s <- suppressWarnings(fit(y, rh)); P("2", sec[y], "OR", s, sum(!is.na(a[[y]])), nt(y), txt = mdl); k <- !is.na(D[[y]]); P("2w", sec[y], "OR", wf(y, W$weights[k], D[k, ]), sum(k)) }
for (y in c("dr924", "drop", "nadir")) { s <- fit(y, M3, kind = "lm"); q <- a[, .(m = median(get(y), na.rm = TRUE)), ex][order(-ex)]$m; put("2", c(dr924 = "Total drainage, hours 9 to 24, mL", drop = "Hemoglobin decrease, g/dL", nadir = "Lowest hemoglobin, g/dL")[y], "beta", s[1, 1], s[2, 1], s[3, 1], s[4, 1], sum(!is.na(a[[y]])), sprintf("%.1f vs %.1f (median)", q[1], q[2]), "Model 3") }
for (y in c("iculos", "hlos")) { for (d in M) d[, ly := log(pmax(get(y), .1))]; s <- fit("ly", M3, kind = "lm", sub = quote(hosp == 0)); q <- a[hosp == 0, .(m = median(get(y))), ex][order(-ex)]$m; P("2", c(iculos = "ICU length of stay, survivors", hlos = "Hospital length of stay, survivors")[y], "GMR", s, a[hosp == 0, .N], sprintf("%.1f vs %.1f days (median)", q[1], q[2]), txt = "Model 3") }
# ================= 4. SUBGROUPS + SENSITIVITY
sg <- list(`Age >=70 years` = quote(age >= 70), `Female sex` = quote(male == 0), `Hemoglobin >=10 g/dL` = quote(hb >= 10), `Drainage hours 4 to <6 >=100 mL` = quote(early >= 100), `Isolated CABG` = quote(cabg == 1 & valve == 0 & aorta == 0), `Valve surgery` = quote(valve == 1), `Vasopressor infusion` = quote(vaso == 1), `Invasive ventilation` = quote(vent == 1), `Platelets <150 x 10^9/L` = quote(plt < 150), `Red cells in operating or recovery room` = quote(orrbc == 1), `Nonelective admission` = quote(urg == 1), `Chronic kidney disease` = quote(ckd == 1), `Weight <80 kg` = quote(wt < 80))
for (nm in names(sg)) { for (d in M) d[, sgv := as.integer(eval(sg[[nm]]))]; pi <- fit("rbc", paste0(M3, "+sgv"), "ex*sgv", term = "ex:sgv")[4, 1]
  for (k in 1:0) { d <- a; d <- M[[1]][sgv == k]; P("4B", paste0(nm, ": ", c("No", "Yes")[k + 1]), "OR", suppressWarnings(fit("rbc", M2, sub = bquote(sgv == .(k)))), nrow(d), nt("rbc", d), txt = pi) } }
S <- function(nm, sub = NULL, x = "ex", rhs = M3, y = "rbc") { d <- if (is.null(sub)) M[[1]] else M[[1]][eval(sub)]; ne <- sum(d[[y]]); P("4A", nm, "OR", suppressWarnings(fit(y, rhs, x, sub)), nrow(d), nt(y, d, x)) }
for (d in M) d[, `:=`(e75 = as.integer(late >= 75), e125 = as.integer(late >= 125), e150 = as.integer(late >= 150), ekg = as.integer(late / wt >= 1), rise = as.integer(late >= early & late >= 50), rbc18 = as.integer(rbc & rbch <= 18), lag = as.integer(rbc & rbch > 10), mx_ = mx)]
S("Cutoff >=75 mL", x = "e75"); S("Cutoff >=125 mL", x = "e125"); S("Cutoff >=150 mL", x = "e150"); S("Weight-indexed cutoff >=1 mL/kg over 2 hours", x = "ekg"); S("Drainage not falling (hours 6 to <8 >= hours 4 to <6, and >=50 mL)", x = "rise")
S("Every hourly interval <150 mL", quote(mx < 150)); S("Every hourly interval <100 mL", quote(mx < 100)); S("No red cells in operating or recovery room", quote(orrbc == 0)); S("No other blood component by hour 9", quote(prod9 == 0)); S("Hemoglobin >=9 g/dL at hour 9", quote(hb >= 9)); S("No preoperative P2Y12 inhibitor or anticoagulant", quote(anti == 0))
S("Transfusions in the first hour after the landmark removed", quote(is.na(rbch) | rbch > 10)); S("No reexploration", quote(reexp == 0)); S("Still in the ICU at hour 24", quote(endh >= 24)); S("Outcome window ending at hour 18", y = "rbc18"); S("Isolated CABG", quote(cabg == 1 & valve == 0 & aorta == 0)); S("Period 2008-2013", quote(yr %in% c("2008 - 2010", "2011 - 2013"))); S("Period 2014-2022", quote(!yr %in% c("2008 - 2010", "2011 - 2013")))
for (d in M) d[, hp := fifelse(is.na(hbpre), 0, hbpre)][, hm := as.integer(is.na(hbpre))]; S("Preoperative hemoglobin added", rhs = paste0(M3, "+hp+hm"))
# ================= eICU
b <- readRDS("private/an_eicu.rds"); b[, late50 := late / 50]; put("5", "Missing in eICU (%)", "miss", txt = paste(sapply(c("hb","plt","cr","hr","map"), \(x) sprintf("%s %.1f", x, 100 * mean(is.na(b[[x]])))), collapse = "; "))
b[is.nan(hr), hr := NA]; b[is.nan(map), map := NA]; bv <- c("ex","late50","rbc","age","male","early","hb","plt","cr","valve","vaso","hr","map"); mb <- mice(b[, ..bv], m = 20, maxit = 5, method = "pmm", printFlag = FALSE); B <- lapply(1:20, \(i) cbind(as.data.table(complete(mb, i)), b[, .(hospitalid, t24, nh, drop15, hb8, hospm = hosp)]))
fe <- function(rh, x = "ex", y = "rbc", sub = NULL, kind = "l") { z <- sapply(B, \(d) { if (!is.null(sub)) d <- d[eval(sub)]; d <- d[!is.na(get(y))]; m <- if (kind == "l") glm(as.formula(paste(y, "~", x, "+", rh)), binomial, d) else coxph(as.formula(paste("Surv(t24,rbc)~", x, "+", rh)), d, cluster = hospitalid); V <- if (kind == "l") vcovCL(m, d$hospitalid) else vcov(m); c(coef(m)[x], V[x, x]) }); matrix(rub(z[1, ], z[2, ]), 4) }
e2 <- "age+male+early+hb+plt+cr+valve+vaso"; ne <- nrow(b); eb <- nt("rbc", b)
P("5", "Unadjusted", "OR", fe("1"), ne, eb); P("5", "Adjusted for age, sex, drainage hours 4 to <6, hemoglobin", "OR", fe("age+male+early+hb"), ne, eb); P("5", "Full adjustment", "OR", fe(e2), ne, eb); P("5", "Full adjustment, Cox", "HR", fe(e2, kind = "c"), ne, eb); P("5", "Per 50 mL, full adjustment", "OR", fe(e2, "late50"), ne)
P("5", "Four charted 1-hour intervals, full adjustment", "OR", fe(e2, sub = quote(nh == 4)), b[nh == 4, .N], nt("rbc", b[nh == 4])); P("5", "Hemoglobin decrease >=1.5 g/dL, full adjustment", "OR", fe(e2, y = "drop15"), b[!is.na(drop15), .N], nt("drop15", b))
RR <- rbindlist(R); RR[block == "2", holm := p.adjust(p, "holm")]
a[, `:=`(rw = as.integer(race4 == "White"), rb = as.integer(race4 == "Black"), ro = as.integer(race4 == "Other"), ru = as.integer(race4 == "Unknown or not obtained"))]
t1 <- rbindlist(lapply(list(c("Age, y","age"),c("Male sex","male"),c("Weight, kg","wt"),c("Nonelective admission","urg"),c("CABG","cabg"),c("Valve surgery","valve"),c("Thoracic aortic surgery","aorta"),c("Heart failure","chf"),c("Chronic kidney disease","ckd"),c("Diabetes mellitus","dm"),c("Preoperative P2Y12 inhibitor or oral anticoagulant","anti"),c("Red cells in operating or recovery room","orrbc"),c("Plasma, platelets, or cryoprecipitate by hour 9","prod9"),c("Drainage hours 4 to <6, mL","early"),c("Drainage hours 6 to <8, mL","late"),c("Hemoglobin, g/dL","hb"),c("Platelets, x 10^9/L","plt"),c("INR","inr"),c("Lactate, mmol/L","lac"),c("Creatinine, mg/dL","cr"),c("White race","rw"),c("Black race","rb"),c("Other race","ro"),c("Race unknown or not obtained","ru"),c("MAP, mmHg","map"),c("Vasopressor infusion","vaso"),c("Invasive ventilation","vent")), \(z) { x <- a[[z[2]]]; g <- a$ex; bin <- all(x %in% c(0, 1, NA)); f <- \(v) if (bin) sprintf("%d (%.1f)", sum(v, na.rm = TRUE), 100 * mean(v, na.rm = TRUE)) else sprintf("%.1f (%.1f–%.1f)", median(v, na.rm = TRUE), quantile(v, .25, na.rm = TRUE), quantile(v, .75, na.rm = TRUE))
  data.table(bien = z[1], ref = f(x[g == 0]), exp = f(x[g == 1]), smd = (mean(x[g == 1], na.rm = TRUE) - mean(x[g == 0], na.rm = TRUE)) / sqrt((var(x[g == 1], na.rm = TRUE) + var(x[g == 0], na.rm = TRUE)) / 2), p = if (bin) suppressWarnings(chisq.test(g, x)$p.value) else wilcox.test(x ~ g)$p.value) })); fwrite(t1, "out/table1.csv")
fwrite(RR, "out/results.csv"); saveRDS(list(D = D, a = a, f2 = f2, W = W, O = O, B1 = B[[1]]), "private/fig.rds")
