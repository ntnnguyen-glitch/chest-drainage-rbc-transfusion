# Extract cardiac surgery cohort data from raw csv.gz (DuckDB) -> private/*.rds
suppressPackageStartupMessages({library(DBI); library(duckdb)})
ROOT <- Sys.getenv("DATA_ROOT", "data")
db <- commandArgs(TRUE)[1]; con <- dbConnect(duckdb(), dbdir = sprintf("private/%s.duckdb", db))
for (s in c("SET threads=9", "SET memory_limit='16GB'", "SET preserve_insertion_order=false")) invisible(dbExecute(con, s))
src <- function(p) sprintf("read_csv('%s',header=true,all_varchar=true,delim=',',quote='\"',escape='\"')", normalizePath(file.path(ROOT, p)))
mk <- function(nm, sql) { t <- Sys.time(); dbExecute(con, paste("CREATE OR REPLACE TABLE", nm, "AS", sql))
  cat(nm, dbGetQuery(con, paste("select count(*) n from", nm))$n, round(as.numeric(Sys.time() - t, units = "secs")), "s\n") }
if (db == "mimic") {
  M <- function(f) src(paste0("mimic-iv-3.1/", f, ".csv.gz"))
  mk("proc", sprintf("SELECT hadm_id::BIGINT hadm_id, chartdate::DATE d, trim(icd_code) code, icd_version::INT v FROM %s", M("hosp/procedures_icd")))
  mk("c0", sprintf("WITH s AS (SELECT subject_id::BIGINT subject_id, hadm_id::BIGINT hadm_id, stay_id::BIGINT stay_id, first_careunit, intime::TIMESTAMP intime, outtime::TIMESTAMP outtime,
      row_number() OVER (PARTITION BY subject_id ORDER BY intime::TIMESTAMP) rn FROM %s),
      b AS (SELECT hadm_id, d FROM proc WHERE (v=9 AND code='3961') OR (v=10 AND code='5A1221Z') GROUP BY ALL)
      SELECT s.*, p.gender, p.anchor_age::INT + year(intime) - p.anchor_year::INT age, p.anchor_year_group yg, p.dod::DATE dod, a.deathtime::TIMESTAMP deathtime, a.dischtime::TIMESTAMP dischtime, a.admittime::TIMESTAMP admittime, a.admission_type, a.race
      FROM s JOIN b ON b.hadm_id=s.hadm_id AND b.d=s.intime::DATE JOIN %s p ON p.subject_id::BIGINT=s.subject_id JOIN %s a ON a.hadm_id::BIGINT=s.hadm_id
      WHERE first_careunit LIKE '%%CVICU%%'", M("icu/icustays"), M("hosp/patients"), M("hosp/admissions")))
  mk("px", "SELECT * FROM proc WHERE hadm_id IN (SELECT hadm_id FROM c0)")
  mk("dx", sprintf("SELECT hadm_id::BIGINT hadm_id, trim(icd_code) code, icd_version::INT v FROM %s WHERE hadm_id::BIGINT IN (SELECT hadm_id FROM c0)", M("hosp/diagnoses_icd")))
  mk("out", sprintf("SELECT stay_id::BIGINT stay_id, itemid::INT itemid, charttime::TIMESTAMP ct, storetime::TIMESTAMP sto, value::DOUBLE ml FROM %s WHERE itemid IN ('226588','226589','229413','229414','226592','226612') AND stay_id::BIGINT IN (SELECT stay_id FROM c0)", M("icu/outputevents")))
  mk("inp", sprintf("SELECT stay_id::BIGINT stay_id, itemid::INT itemid, starttime::TIMESTAMP st, endtime::TIMESTAMP et, amount::DOUBLE amt, amountuom u, TRY_CAST(rate AS DOUBLE) rate, statusdescription sd FROM %s
      WHERE itemid IN ('225168','220970','225170','225171','225173','226364','226365','226367','226368','226369','226370','226371','226372','227070','221906','221289','221749','222315','221662','221653','221986','229058','229249','229068','225152','225828','225158','220864','220862') AND stay_id::BIGINT IN (SELECT stay_id FROM c0)", M("icu/inputevents")))
  mk("pe", sprintf("SELECT stay_id::BIGINT stay_id, itemid::INT itemid, starttime::TIMESTAMP st, endtime::TIMESTAMP et FROM %s WHERE itemid IN ('225792','225467','225802','225441','225433','225449','224270') AND stay_id::BIGINT IN (SELECT stay_id FROM c0)", M("icu/procedureevents")))
  mk("rx", sprintf("SELECT hadm_id::BIGINT hadm_id, lower(drug) drug, TRY_CAST(starttime AS TIMESTAMP) st FROM %s WHERE hadm_id::BIGINT IN (SELECT hadm_id FROM c0) AND regexp_matches(lower(drug),'clopidogrel|ticagrelor|prasugrel|warfarin|apixaban|rivaroxaban|dabigatran|heparin|aspirin|eptifibatide|tirofiban|tranexamic|aminocaproic|desmopressin')", M("hosp/prescriptions")))
  mk("lab", sprintf("SELECT hadm_id::BIGINT hadm_id, itemid::INT itemid, charttime::TIMESTAMP ct, TRY_CAST(storetime AS TIMESTAMP) sto, TRY_CAST(valuenum AS DOUBLE) v FROM %s WHERE itemid IN ('51222','50811','51265','51237','51214','51275','50813','50912','51006','50820','50808') AND TRY_CAST(hadm_id AS BIGINT) IN (SELECT hadm_id FROM c0) AND valuenum<>''", M("hosp/labevents")))
  mk("ce", sprintf("SELECT stay_id::BIGINT stay_id, itemid::INT itemid, charttime::TIMESTAMP ct, TRY_CAST(valuenum AS DOUBLE) v FROM %s WHERE itemid IN ('220045','220052','220181','225312','223761','223762','226512','224639','220074') AND stay_id<>'' AND stay_id::BIGINT IN (SELECT stay_id FROM c0) AND valuenum<>''", M("icu/chartevents")))
  tb <- c("c0","px","dx","out","inp","pe","rx","lab","ce")
} else {
  E <- function(f) src(paste0("data eICU/", f, ".csv.gz"))
  mk("pt", sprintf("SELECT * FROM %s WHERE regexp_matches(lower(apacheadmissiondx),'cabg|coronary artery bypass|valv|aneurysm.*thorac|aortic.*(ascending|dissection)|cardiac surgery|cardiovascular surgery|ventricular aneur|septal|heart transplant')", E("patient")))
  idin <- "patientunitstayid::BIGINT IN (SELECT patientunitstayid::BIGINT FROM pt)"
  mk("io", sprintf("SELECT patientunitstayid::BIGINT id, intakeoutputoffset::INT o, intakeoutputentryoffset::INT eo, cellpath p, celllabel k, TRY_CAST(cellvaluenumeric AS DOUBLE) v FROM %s WHERE %s AND regexp_matches(lower(celllabel||cellpath),'chest|mediast|pleur|prbc|packed|rbc|red blood|red cell|transfus|blood product|ffp|plasma|platelet|cryo|cell saver|\\bct\\b')", E("intakeOutput"), idin))
  mk("tr", sprintf("SELECT patientunitstayid::BIGINT id, treatmentoffset::INT o, treatmentstring s FROM %s WHERE %s", E("treatment"), idin))
  mk("apr", sprintf("SELECT * FROM %s WHERE %s AND apacheversion='IVa'", E("apachePatientResult"), idin))
  mk("ph", sprintf("SELECT patientunitstayid::BIGINT id, pasthistorypath s FROM %s WHERE %s", E("pastHistory"), idin))
  mk("inf", sprintf("SELECT patientunitstayid::BIGINT id, infusionoffset::INT o, drugname d, TRY_CAST(drugrate AS DOUBLE) r FROM %s WHERE %s AND regexp_matches(lower(drugname),'norepi|levophed|epineph|vasopress|phenyleph|neo-?syn|dopamine|milrin|dobut')", E("infusionDrug"), idin))
  mk("lab", sprintf("SELECT patientunitstayid::BIGINT id, labresultoffset::INT o, labname k, TRY_CAST(labresult AS DOUBLE) v FROM %s WHERE labname IN ('Hgb','platelets x 1000','PT - INR','creatinine','lactate','fibrinogen','BUN') AND %s", E("lab"), idin))
  mk("vp", sprintf("SELECT patientunitstayid::BIGINT id, observationoffset::INT o, TRY_CAST(heartrate AS DOUBLE) hr, TRY_CAST(systemicmean AS DOUBLE) map FROM %s WHERE %s AND observationoffset::INT BETWEEN 0 AND 600", E("vitalPeriodic"), idin))
  tb <- c("pt","io","tr","apr","ph","inf","lab","vp")
}
saveRDS(lapply(setNames(nm = tb), \(t) dbReadTable(con, t)), sprintf("private/%s.rds", db), compress = FALSE)
dbDisconnect(con, shutdown = TRUE); cat("DONE\n")
