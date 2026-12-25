# Analytic cohorts: private/an_mimic.rds, private/an_eicu.rds; flow counts: out/flow_*.csv
DOC <- Sys.getenv("DOC", "strict")  # "all" keeps every at-risk untransfused patient, for selection analyses
suppressMessages(library(data.table)); H <- function(a, b) as.numeric(difftime(a, b, units = "hours"))
d <- lapply(readRDS("private/mimic.rds"), as.data.table)
c0 <- d$c0[rn == 1 & age >= 18]; flow <- data.table(step = "First ICU stay, age >=18 y, CVICU, cardiopulmonary bypass code on the same day", n = nrow(c0))
add <- function(s, n) flow <<- rbind(flow, data.table(step = s, n = n))
c0[, endh := H(pmin(outtime, dischtime, deathtime, na.rm = TRUE), intime)]
tt <- c0[, .(stay_id, hadm_id, intime)]
o <- merge(d$out, tt, by = "stay_id")[ml >= 0 & ml <= 2000]; o[, `:=`(h = H(ct, intime), sh = H(sto, intime))]
q <- o[itemid %in% c(226588, 226589, 229413, 229414)]
w <- dcast(q[h >= 4 & h < 8 & sh <= 9, .(ml = sum(ml)), .(stay_id, k = paste0("d", floor(h)))], stay_id ~ k, value.var = "ml")
c0 <- merge(c0, w, by = "stay_id", all.x = TRUE)
c0 <- merge(c0, q[h >= 0 & h < 4 & sh <= 9, .(d0_4 = sum(ml)), stay_id], by = "stay_id", all.x = TRUE)[is.na(d0_4), d0_4 := 0]
i <- merge(d$inp[!sd %in% "Rewritten"], tt, by = "stay_id"); i[, `:=`(h = H(st, intime), he = H(et, intime))]
rb <- i[itemid == 225168 & amt > 0]
c0 <- merge(c0, rb[h >= 0, .(rbch = min(h)), stay_id], by = "stay_id", all.x = TRUE)
c0[, full := !is.na(d4) & !is.na(d5) & !is.na(d6) & !is.na(d7)]; add("Drainage charted in all four 1-hour intervals from hour 4 to <8, filed by hour 9", c0[, sum(full)])
c0[, mx := pmax(d4, d5, d6, d7, na.rm = TRUE)]; add("Every interval <200 mL", c0[full == TRUE, sum(mx < 200)])
c0[, atrisk := endh > 9]; add("In the ICU after hour 9", c0[full & mx < 200, sum(atrisk)])
c0[, norbc := is.na(rbch) | rbch > 9]; a <- if (DOC == "all") c0[atrisk & norbc] else c0[full & mx < 200 & atrisk & norbc]; add("No ICU red cell transfusion by hour 9 (analytic cohort)", nrow(a))
a[, `:=`(both = (!is.na(d4) | !is.na(d5)) & (!is.na(d6) | !is.na(d7)), early = rowSums(cbind(d4, d5), na.rm = TRUE), late = rowSums(cbind(d6, d7), na.rm = TRUE))][, ex := as.integer(late >= 100)]
# ---- covariates known by hour 9
L <- merge(d$lab, tt[, .(stay_id, hadm_id, intime)], by = "hadm_id")[stay_id %in% a$stay_id]; L[, `:=`(h = H(ct, intime), sh = H(sto, intime))]
last <- function(it, nm, lo, hi, from = -24, x = L) { z <- x[itemid %in% it & h >= from & h <= 9 & (is.na(sh) | sh <= 9) & v >= lo & v <= hi][order(h)][, .(v = v[.N]), stay_id]; setnames(z, "v", nm); a <<- merge(a, z, by = "stay_id", all.x = TRUE) }
last(51222, "hb", 3, 22, 0); last(51265, "plt", 1, 1500); last(51237, "inr", .5, 20, 0); last(51214, "fib", 20, 1500, 0); last(51275, "ptt", 10, 200, 0)
last(50813, "lac", .1, 30, 0); last(50912, "cr", .1, 25); last(50820, "ph", 6.7, 7.8, 0)
a <- merge(a, L[itemid == 51222 & h >= 0 & h <= 9 & v > 3][order(h)][, .(hb1 = v[1]), stay_id], by = "stay_id", all.x = TRUE)[, hbfall := hb1 - hb]
a <- merge(a, L[itemid == 50912 & h < 0 & v > 0][order(-h)][, .(crpre = v[1]), stay_id], by = "stay_id", all.x = TRUE)
a <- merge(a, L[itemid == 51222 & h < 0 & v > 3][order(-h)][, .(hbpre = v[1]), stay_id], by = "stay_id", all.x = TRUE)
C <- merge(d$ce, tt, by = "stay_id")[stay_id %in% a$stay_id]; C[, `:=`(h = H(ct, intime), sh = NA_real_)]
C[itemid == 223761, `:=`(v = (v - 32) / 1.8)][itemid == 223761, itemid := 223762L]
last(220045, "hr", 20, 220, 0, C); last(c(220052, 220181, 225312), "map", 20, 180, 0, C); last(223762, "temp", 30, 42, 0, C); last(220074, "cvp", -5, 40, 0, C); last(c(226512, 224639), "wt", 30, 300, -24, C)
has <- function(nm, ids) { force(ids); a[, (nm) := as.integer(stay_id %in% ids)]; invisible() }
vaso <- c(221906, 221289, 221749, 222315, 221662)
has("vaso", i[itemid %in% vaso & h <= 9 & he >= 8, stay_id]); has("inot", i[itemid %in% c(221653, 221986) & h <= 9 & he >= 8, stay_id])
has("ffp", i[itemid %in% c(220970, 226367) & amt > 0 & h <= 9, stay_id]); has("pltx", i[itemid %in% c(225170, 226369) & amt > 0 & h <= 9, stay_id]); has("cryo", i[itemid %in% c(225171, 226371) & amt > 0 & h <= 9, stay_id])
has("orrbc", i[itemid %in% c(226368, 227070) & amt > 0 & h <= 9, stay_id]); has("cs", i[itemid %in% c(225173, 226372) & amt > 0 & h <= 9, stay_id]); has("prot", i[itemid == 229068 & h <= 9, stay_id])
a <- merge(a, i[itemid %in% c(226364, 225828, 225158) & h <= 9 & h > -12, .(cryst = sum(amt[tolower(u) == "ml"], na.rm = TRUE) / 1000), stay_id], by = "stay_id", all.x = TRUE)[is.na(cryst), cryst := 0]
a <- merge(a, i[itemid %in% c(226365, 220864, 220862) & h <= 9 & h > -12, .(coll = sum(amt[tolower(u) == "ml"], na.rm = TRUE) / 1000), stay_id], by = "stay_id", all.x = TRUE)[is.na(coll), coll := 0]
pe <- merge(d$pe, tt, by = "stay_id"); pe[, `:=`(h = H(st, intime), he = H(et, intime))]
has("vent", pe[itemid == 225792 & h <= 9 & he > 9, stay_id]); a <- merge(a, pe[itemid == 225792 & h <= 12, .(vend = max(he)), stay_id], by = "stay_id", all.x = TRUE)
rx <- merge(d$rx, tt, by = "hadm_id")[H(st, intime) < 0]
has("p2y", rx[grepl("clopid|ticag|prasug|eptif|tirof", drug), stay_id]); has("oac", rx[grepl("warf|apix|rivar|dabig", drug), stay_id]); has("hep", rx[grepl("heparin", drug) & !grepl("flush|lock", drug), stay_id])
p <- merge(d$px, a[, .(stay_id, hadm_id, intime)], by = "hadm_id"); p[, dd := as.integer(as.Date(d) - as.Date(intime))]
px <- function(nm, r9, r10, lo = 0, hi = 0) has(nm, p[dd >= lo & dd <= hi & ((v == 9 & grepl(r9, code)) | (v == 10 & grepl(r10, code))), stay_id])
px("cabg", "^361", "^021"); px("valve", "^35[0123]", "^02[QRU][FGHJ]"); px("aorta", "^384[45]|^3834", "^02[RQBV][WX]")
dx <- function(nm, r9, r10) a[, (nm) := as.integer(hadm_id %in% d$dx[(v == 9 & grepl(r9, code)) | (v == 10 & grepl(r10, code)), hadm_id])]
dx("chf", "^428", "^I50"); dx("ckd", "^585", "^N18"); dx("dm", "^250", "^E1[0-4]"); dx("liver", "^57[123]", "^K7[0-4]"); dx("copd", "^49[0-6]", "^J4[0-7]"); dx("af", "^4273", "^I48"); dx("pvd", "^44[0-3]", "^I7[0-3]")
a[, `:=`(male = as.integer(gender == "M"), yr = factor(yg), urg = as.integer(!grepl("ELECTIVE|SAME DAY|SURGICAL", admission_type)))]
# ---- outcomes after hour 9
a[, `:=`(rbc = as.integer(!is.na(rbch) & rbch <= pmin(24, endh)), t24 = pmin(rbch, endh, 24, na.rm = TRUE) - 9, rbc48 = as.integer(!is.na(rbch) & rbch <= pmin(48, endh)), t48 = pmin(rbch, endh, 48, na.rm = TRUE) - 9)]
r2 <- merge(rb, a[, .(stay_id, endh)], by = "stay_id")[h > 9 & h <= 24 & h <= endh, .(nr = uniqueN(st), volr = sum(amt)), stay_id]
a <- merge(a, r2, by = "stay_id", all.x = TRUE); a[is.na(nr), `:=`(nr = 0L, volr = 0)]; a[, rbc2 := as.integer(nr >= 2)]
has("hemo", i[itemid %in% c(220970, 225170, 225171) & amt > 0 & h > 9 & h <= 24, stay_id]); a[, anyprod := as.integer(rbc | hemo)]
hb2 <- L[itemid == 51222 & h > 9 & h <= 24 & v > 3, .(nadir = min(v), hbt = h[which.min(v)]), stay_id]; a <- merge(a, hb2, by = "stay_id", all.x = TRUE)
a[, `:=`(drop = hb - nadir)][, `:=`(drop15 = as.integer(drop >= 1.5), drop2 = as.integer(drop >= 2), hb8 = as.integer(nadir < 8), hb75 = as.integer(nadir < 7.5))]
pre <- merge(L[itemid == 51222 & h > 9 & h <= 24 & v > 3], a[, .(stay_id, rr = rbch)], by = "stay_id")[is.na(rr) | h <= rr][order(h)][, .(hblast = v[.N]), stay_id]; a <- merge(a, pre, by = "stay_id", all.x = TRUE)
q2 <- q[h >= 9 & h <= 24 & stay_id %in% a$stay_id, .(ml = sum(ml)), .(stay_id, k = floor(h))]
a <- merge(a, q2[, .(dr924 = sum(ml), pk = max(ml)), stay_id], by = "stay_id", all.x = TRUE); a[is.na(dr924), `:=`(dr924 = 0, pk = 0)]; a[, hi200 := as.integer(pk >= 200)]
ro9 <- "^3403|^3941|^3998|^3712|^3401"; ro10 <- "^0W3[89BCDQ]|^0WC[89BCD]0|^0WJ[89BCD]0|^02JA0|^02CN0|^0W9[BCD]0"
px("reop", ro9, ro10, 1, 14); has("copen", pe[itemid == 225467 & h > 9, stay_id]); a[, reexp := as.integer(reop | copen)]
px("rbs", paste0(ro9, "|^3491|^3404|^370"), paste0(ro10, "|^0W9[9BD]3|^0W9[9BD]4"), 1, 30)
a[, vent24 := as.integer(!is.na(vend) & vend > 24)]; has("vaso24", i[itemid %in% vaso & h <= 24 & he >= 24, stay_id])
crl <- merge(L[itemid == 50912 & h > 9 & v > 0], a[, .(stay_id, b = fifelse(is.na(crpre), cr, crpre))], by = "stay_id")
a[, aki := as.integer(stay_id %in% crl[(h <= 57 & v >= b + .3) | (h <= 177 & v >= 1.5 * b), stay_id])]; a[is.na(crpre) & is.na(cr), aki := NA]
a[, `:=`(iculos = H(outtime, intime) / 24, hlos = H(dischtime, intime) / 24, hosp = as.integer(!is.na(deathtime)), dth30 = as.integer(!is.na(dod) & as.integer(as.Date(dod) - as.Date(intime)) <= 30), dth365 = as.integer(!is.na(dod) & as.integer(as.Date(dod) - as.Date(intime)) <= 365))]
a[, `:=`(icu3 = as.integer(iculos > 3))]
a[, pat := factor(fcase(early < 100 & late < 100, "Low-Low", early >= 100 & late < 100, "High-Low", early < 100 & late >= 100, "Low-High", default = "High-High"), levels = c("Low-Low", "High-Low", "Low-High", "High-High"))]
a[, race4 := fcase(grepl("WHITE|PORTUG", race), "White", grepl("BLACK", race), "Black", grepl("UNKNOWN|UNABLE|DECLINED", race), "Unknown or not obtained", default = "Other")]
if (DOC == "all") { saveRDS(a, "private/an_all.rds"); quit(save = "no") }
saveRDS(a, "private/an_mimic.rds"); saveRDS(c0, "private/c0.rds"); fwrite(flow, "out/flow_mimic.csv"); print(flow)
print(a[, .(n = .N, rbc = sum(rbc), pct = round(100 * mean(rbc), 1)), ex]); print(a[, .(n = .N, rbc = round(100 * mean(rbc), 1)), pat])
print(sapply(a[, .(hb, plt, inr, fib, ptt, lac, cr, ph, hr, map, temp, cvp, wt, nadir, hbpre)], \(x) round(100 * mean(is.na(x)), 1)))
print(sapply(a[, .(early, late, d0_4, hb, plt, inr, lac, cr, cryst, coll, dr924, iculos)], \(x) round(quantile(x, c(0, .25, .5, .75, 1), na.rm = TRUE), 1)))
print(a[, lapply(.SD, \(x) round(100 * mean(x, na.rm = TRUE), 1)), ex, .SDcols = c("vaso","inot","ffp","pltx","cryo","orrbc","cs","prot","vent","p2y","oac","cabg","valve","aorta","urg","rbc48","rbc2","hemo","drop15","drop2","hb8","hi200","reexp","reop","copen","rbs","vent24","vaso24","aki","icu3","hosp","dth30","dth365")] |> t())
# ================= eICU
e <- lapply(readRDS("private/eicu.rds"), as.data.table); pt <- e$pt; pt[, id := as.numeric(patientunitstayid)]
for (z in c("io","tr","ph","inf","lab","vp")) e[[z]][, id := as.numeric(id)]
io <- e$io[v >= 0 & v <= 2000]; io[, kk := tolower(k)]
dr <- io[grepl("output", tolower(p)) & grepl("chest|mediast|pleur", kk)]; rr <- rbind(io[grepl("prbc|packed rbc|red blood", kk) & v > 0 & grepl("intake", tolower(p)), .(id, o)], e$tr[grepl("packed red blood cells", tolower(s)), .(id, o)])
pt[, `:=`(age = suppressWarnings(as.numeric(fifelse(age == "> 89", "90", age))), end = as.numeric(unitdischargeoffset))]
b <- pt[age >= 18 & unitvisitnumber == "1" & !grepl("abdominal", tolower(apacheadmissiondx))][order(as.numeric(hospitaldischargeyear), id)][!duplicated(uniquepid)]
fe <- data.table(step = "Cardiac or thoracic aortic surgery (APACHE admission diagnosis), first ICU stay, age >=18 y", n = nrow(b))
b <- b[hospitalid %in% pt[id %in% rr$id, hospitalid]]; fe <- rbind(fe, data.table(step = "Hospital recorded any red cell transfusion", n = nrow(b)))
g <- dcast(dr[o >= 240 & o < 480, .(ml = sum(v)), .(id, k = paste0("d", floor(o / 60)))], id ~ k, value.var = "ml"); b <- merge(b, g, by = "id", all.x = TRUE)
b[, `:=`(nh = (!is.na(d4)) + (!is.na(d5)) + (!is.na(d6)) + (!is.na(d7)), mx = pmax(d4, d5, d6, d7, na.rm = TRUE), early = rowSums(.SD[, .(d4, d5)], na.rm = TRUE), late = rowSums(.SD[, .(d6, d7)], na.rm = TRUE)), .SDcols = c("d4","d5","d6","d7")]
b <- b[(!is.na(d4) | !is.na(d5)) & (!is.na(d6) | !is.na(d7))]; fe <- rbind(fe, data.table(step = "Drainage charted in both windows (hours 4 to <6 and 6 to <8)", n = nrow(b)))
b <- b[mx < 200]; fe <- rbind(fe, data.table(step = "Every interval <200 mL", n = nrow(b)))
b <- merge(b, rr[o >= 0, .(rbch = min(o) / 60), id], by = "id", all.x = TRUE); b <- b[end > 540 & (is.na(rbch) | rbch > 9)]; fe <- rbind(fe, data.table(step = "In the ICU and no red cell transfusion by hour 9 (external cohort)", n = nrow(b)))
b[, `:=`(ex = as.integer(late >= 100), rbc = as.integer(!is.na(rbch) & rbch <= pmin(24, end / 60)), male = as.integer(gender == "Male"), hosp = as.integer(hospitaldischargestatus == "Expired"), t24 = pmin(rbch, end / 60, 24, na.rm = TRUE) - 9)]
el <- function(kn, nm, lo, hi) { z <- e$lab[k == kn & o >= 0 & o <= 540 & v >= lo & v <= hi][order(o)][, .(x = v[.N]), id]; setnames(z, "x", nm); b <<- merge(b, z, by = "id", all.x = TRUE) }
el("Hgb", "hb", 3, 22); el("platelets x 1000", "plt", 1, 1500); el("creatinine", "cr", .1, 25); el("PT - INR", "inr", .5, 20)
b <- merge(b, e$vp[o >= 420 & o <= 540, .(hr = median(hr, na.rm = TRUE), map = median(map[map > 20 & map < 180], na.rm = TRUE)), id], by = "id", all.x = TRUE)
b[, `:=`(vaso = as.integer(id %in% e$inf[o >= 360 & o <= 540 & grepl("norepi|levoph|epineph|vasopr|phenyl|neo|dopa", tolower(d)), id]), valve = as.integer(grepl("valv", tolower(apacheadmissiondx))))]
b <- merge(b, e$lab[k == "Hgb" & o > 540 & o <= 1440 & v > 3, .(nadir = min(v)), id], by = "id", all.x = TRUE)[, `:=`(drop = hb - nadir)][, `:=`(drop15 = as.integer(drop >= 1.5), hb8 = as.integer(nadir < 8))]
saveRDS(b, "private/an_eicu.rds"); fwrite(fe, "out/flow_eicu.csv"); print(fe); print(b[, .(n = .N, rbc = sum(rbc), pct = round(100 * mean(rbc), 1), hosp = sum(hosp), nhosp = uniqueN(hospitalid)), ex]); print(table(b$nh))
