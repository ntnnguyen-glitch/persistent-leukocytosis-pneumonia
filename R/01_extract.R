# Build one stay-level analysis file per database from the PhysioNet csv.gz tables.
# Usage: Rscript R/01_extract.R <mimic|eicu> <database root> <private dir>
# The output (<private dir>/<source>_extract.rds) holds patient-level data and must stay
# outside any shared folder.
suppressPackageStartupMessages({library(DBI); library(duckdb)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript R/01_extract.R <mimic|eicu> <root> <private dir>")
src <- args[1]; root <- normalizePath(args[2], mustWork = TRUE); priv <- args[3]
stopifnot(src %in% c("mimic", "eicu"))
dir.create(priv, recursive = TRUE, showWarnings = FALSE)
Sys.umask("077")

con <- suppressMessages(dbConnect(duckdb()))
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
invisible(dbExecute(con, "SET threads = 4"))
invisible(dbExecute(con, "SET memory_limit = '6GB'"))
raw <- function(name) {
  path <- gsub("'", "''", file.path(root, paste0(name, ".csv.gz")))
  sprintf("read_csv('%s', header = true, all_varchar = true, delim = ',', quote = chr(34), escape = chr(34))", path)
}
make <- function(name, sql) invisible(dbExecute(con, sprintf("CREATE OR REPLACE TEMP TABLE %s AS %s", name, sql)))
mapped <- function(column, mapping) {
  whens <- vapply(names(mapping), function(k)
    sprintf("WHEN %s IN (%s) THEN '%s'", column, paste0("'", mapping[[k]], "'", collapse = ", "), k), "")
  paste("CASE", paste(whens, collapse = " "), "END")
}
mins <- function(col) sprintf("date_diff('second', adm, try_cast(%s AS TIMESTAMP)) / 60.0", col)

pn9 <- "(icd_version = '9' AND regexp_matches(icd_code, '^48[0-6]'))"
pn10 <- "(icd_version = '10' AND regexp_matches(icd_code, '^J1[2-8]'))"
icd <- function(p9, p10) sprintf("((icd_version = '9' AND regexp_matches(icd_code, '%s')) OR (icd_version = '10' AND regexp_matches(icd_code, '%s')))", p9, p10)

if (src == "mimic") {
  # Pneumonia among the first five discharge diagnoses of the hospitalization.
  make("dx", sprintf("
    SELECT hadm_id,
      bool_or(seq_num::int <= 5 AND (%s OR %s)) pn,
      bool_or(seq_num = '1' AND (%s OR %s)) narrow,
      bool_or(seq_num IN ('2', '3') AND (%s OR %s)) pn23,
      bool_or(seq_num = '1' AND %s) sep_arf1,
      bool_or((icd_version = '9' AND try_cast(substr(icd_code, 1, 3) AS int) BETWEEN 200 AND 208)
              OR (icd_version = '10' AND regexp_matches(icd_code, '^C(8[1-9]|9[0-6])'))) heme,
      bool_or(%s) copd, bool_or(%s) chf, bool_or(%s) dm, bool_or(%s) ckd
    FROM %s GROUP BY 1", pn9, pn10, pn9, pn10, pn9, pn10,
    icd("^(038|99591|99592|78552|51881|51882|51884|5185)", "^(A40|A41|R652|J960|J962|J80)"),
    icd("^(49[0-2]|496)", "^J4[1-4]"), icd("^428", "^I50"), icd("^250", "^E1[0-4]"), icd("^585", "^N18"),
    raw("hosp/diagnoses_icd")))
  # First ICU stay of each hospitalization; times in minutes from ICU admission.
  make("base", sprintf("
    WITH stays AS (FROM %s QUALIFY row_number() OVER (PARTITION BY hadm_id ORDER BY intime::timestamp, stay_id::bigint) = 1)
    SELECT i.stay_id id, i.subject_id pid, '1' site, i.hadm_id hosp, i.intime::timestamp adm,
      %s dur, %s discharge, %s death,
      least(discharge, coalesce(death, discharge)) obs,
      least(90, p.anchor_age::int + year(adm) - p.anchor_year::int) age, (gender = 'M')::int male,
      hospital_expire_flag::int y,
      CASE WHEN y = 0 THEN 0 WHEN death IS NOT NULL THEN (death <= dur)::int END icudied,
      heme::int heme, narrow::int narrow, (narrow OR (sep_arf1 AND pn23))::int narrow2_dx, 1 cap_str,
      copd::int copd, chf::int chf, dm::int dm, ckd::int ckd,
      (i.first_careunit IN ('Surgical Intensive Care Unit (SICU)', 'Trauma SICU (TSICU)', 'Cardiac Vascular Intensive Care Unit (CVICU)',
        'Neuro Surgical Intensive Care Unit (Neuro SICU)', 'Surgery/Vascular/Intermediate', 'Surgery/Trauma', 'PACU'))::int icu_surg
    FROM stays i JOIN %s h USING (hadm_id, subject_id) JOIN %s p USING (subject_id) JOIN dx USING (hadm_id)
    WHERE pn AND age >= 18 AND gender IN ('M', 'F') AND hospital_expire_flag IN ('0', '1')",
    raw("icu/icustays"), mins("i.outtime"), mins("h.dischtime"), mins("h.deathtime"),
    raw("hosp/admissions"), raw("hosp/patients")))
  lab_map <- list(wbc = c("51300", "51301", "51755", "51756"), hb = "51222", cr = c("50912", "52546"),
                  bun = c("51006", "52647"), plt = c("51265", "53189"), lac = "50813")
  lab_sql <- sprintf("SELECT id, %s t, %s k, try_cast(valuenum AS DOUBLE) v, lower(trim(valueuom)) u
    FROM pop JOIN %s ON hadm_id = hosp WHERE k IS NOT NULL AND t >= -360 AND t < 2880",
    mins("charttime"), mapped("itemid", lab_map), raw("hosp/labevents"))
  vit_map <- list(hr = "220045", rr = c("220210", "224690"), sat = "220277", art = c("220052", "225312"), cuff = "220181",
                  tf = "223761", tc = "223762", fio2 = "223835", gcse = "220739", gcsv = "223900", gcsm = "223901")
  vit_sql <- sprintf("SELECT id, %s t, %s k, try_cast(valuenum AS DOUBLE) v
    FROM pop JOIN %s ON stay_id = id WHERE k IS NOT NULL AND t >= 0 AND t < 1440",
    mins("charttime"), mapped("itemid", vit_map), raw("icu/chartevents"))
  med_sql <- sprintf("SELECT id, lower(drug) drug, lower(route) route, %s st, %s en FROM pop JOIN %s ON hadm_id = hosp",
    mins("starttime"), mins("stoptime"), raw("hosp/prescriptions"))
  # Organ support running at any time during ICU day 1, [0, 24) h.
  sup_sql <- sprintf("
    WITH vaso AS (SELECT id, 1 vaso1 FROM pop JOIN %s e ON e.stay_id = pop.id
        WHERE e.itemid IN ('221906', '221289', '221749', '222315', '221662')
          AND %s < 1440 AND %s >= 0 GROUP BY 1),
      imv AS (SELECT id, 1 imv1 FROM pop JOIN %s e ON e.stay_id = pop.id
        WHERE e.itemid = '225792' AND %s < 1440 AND %s >= 0 GROUP BY 1)
    SELECT pop.id, coalesce(vaso1, 0) vaso1, coalesce(imv1, 0) imv1
    FROM pop LEFT JOIN vaso USING (id) LEFT JOIN imv USING (id)",
    raw("icu/inputevents"), mins("e.starttime"), mins("e.endtime"),
    raw("icu/procedureevents"), mins("e.starttime"), mins("e.endtime"))
} else {
  pn_rx <- "regexp_matches(lower(diagnosisstring), '[|]pneumonia($|[|])') AND NOT regexp_matches(lower(diagnosisstring), 'aspiration|[|]ventilator-associated')"
  # Non-suspected pneumonia recorded in the first 24 h of the unit stay.
  make("dx", sprintf("
    SELECT patientunitstayid,
      bool_or(%s) pn,
      bool_or((%s) AND NOT regexp_matches(lower(diagnosisstring), 'hospital acquired')) pn_nonhap,
      bool_or((%s) AND regexp_matches(lower(diagnosisstring), 'hospital acquired')) pn_hap,
      bool_or(regexp_matches(lower(diagnosisstring), 'leukemia|leukaemia|lymphoma|multiple myeloma|myelodysplas')) heme,
      bool_or(regexp_matches(lower(diagnosisstring), 'copd|chronic obstructive')) copd,
      bool_or(regexp_matches(lower(diagnosisstring), 'congestive heart failure|[|]chf')) chf,
      bool_or(regexp_matches(lower(diagnosisstring), 'diabetes mellitus')) dm,
      bool_or(regexp_matches(lower(diagnosisstring), 'chronic kidney disease|chronic renal')) ckd
    FROM %s WHERE diagnosisoffset::int BETWEEN 0 AND 1440 AND lower(diagnosisstring) NOT LIKE '%%suspected%%'
    GROUP BY 1", pn_rx, pn_rx, pn_rx, raw("diagnosis")))
  make("hist", sprintf("
    SELECT patientunitstayid,
      bool_or(regexp_matches(lower(pasthistorypath), '/copd')) copd_h,
      bool_or(regexp_matches(lower(pasthistorypath), 'congestive heart failure')) chf_h,
      bool_or(regexp_matches(lower(pasthistorypath), 'diabetes')) dm_h,
      bool_or(regexp_matches(lower(pasthistorypath), 'renal insufficiency|renal failure')) ckd_h
    FROM %s GROUP BY 1", raw("pastHistory")))
  make("base", sprintf("
    WITH stays AS (FROM %s QUALIFY row_number() OVER (PARTITION BY patienthealthsystemstayid
                   ORDER BY hospitaladmitoffset::int DESC, unitvisitnumber::int, patientunitstayid::int) = 1)
    SELECT s.patientunitstayid id, uniquepid pid, hospitalid site, patienthealthsystemstayid hosp,
      CASE WHEN trim(age) = '> 89' THEN 90 ELSE try_cast(age AS int) END age_num, (gender = 'Male')::int male,
      unitdischargeoffset::int dur, hospitaldischargeoffset::int obs, obs discharge,
      (hospitaldischargestatus = 'Expired')::int y, CASE WHEN y = 1 THEN obs END death,
      CASE unitdischargestatus WHEN 'Expired' THEN 1 WHEN 'Alive' THEN 0 END icudied,
      heme::int heme,
      (lower(trim(apacheadmissiondx)) IN ('pneumonia, bacterial', 'pneumonia, viral', 'pneumonia, fungal',
        'pneumonia, parasitic', 'pneumonia, other'))::int narrow,
      0 narrow2_dx, (pn_nonhap AND NOT pn_hap)::int cap_str,
      (unittype IN ('SICU', 'CSICU', 'CTICU') OR unitadmitsource IN ('Operating Room', 'Recovery Room', 'PACU'))::int icu_surg,
      (copd OR coalesce(copd_h, false))::int copd, (chf OR coalesce(chf_h, false))::int chf,
      (dm OR coalesce(dm_h, false))::int dm, (ckd OR coalesce(ckd_h, false))::int ckd
    FROM stays s JOIN dx USING (patientunitstayid) LEFT JOIN hist USING (patientunitstayid)
    WHERE pn AND age_num >= 18 AND gender IN ('Male', 'Female') AND hospitaldischargestatus IN ('Alive', 'Expired')",
    raw("patient")))
  invisible(dbExecute(con, "ALTER TABLE base RENAME age_num TO age"))
  lab_map <- list(wbc = "wbc x 1000", hb = "hgb", cr = "creatinine", bun = "bun", plt = "platelets x 1000", lac = "lactate")
  lab_sql <- sprintf("SELECT id, labresultoffset::int t, %s k, try_cast(labresult AS DOUBLE) v, lower(trim(labmeasurenamesystem)) u
    FROM pop JOIN %s ON patientunitstayid = id WHERE k IS NOT NULL AND t >= -360 AND t < 2880",
    mapped("lower(labname)", lab_map), raw("lab"))
  vit_sql <- sprintf("
    WITH m AS (SELECT id, observationoffset::int t, try_cast(heartrate AS DOUBLE) hr, try_cast(respiration AS DOUBLE) rr,
      try_cast(sao2 AS DOUBLE) sat, try_cast(systemicmean AS DOUBLE) art
      FROM pop JOIN %s ON patientunitstayid = id WHERE t >= 0 AND t < 1440)
    SELECT * FROM (UNPIVOT m ON hr, rr, sat, art INTO NAME k VALUE v)
    UNION ALL SELECT id, observationoffset::int, 'cuff', try_cast(noninvasivemean AS DOUBLE)
      FROM pop JOIN %s ON patientunitstayid = id WHERE observationoffset::int BETWEEN 0 AND 1439
    UNION ALL SELECT id, nursingchartoffset::int, CASE nursingchartcelltypevalname WHEN 'Temperature (C)' THEN 'tc' ELSE 'gcs' END,
      try_cast(nursingchartvalue AS DOUBLE)
      FROM pop JOIN %s ON patientunitstayid = id
      WHERE nursingchartcelltypevalname IN ('Temperature (C)', 'GCS Total') AND nursingchartoffset::int BETWEEN 0 AND 1439
    UNION ALL SELECT id, respchartoffset::int, 'fio2', try_cast(replace(respchartvalue, '%%', '') AS DOUBLE)
      FROM pop JOIN %s ON patientunitstayid = id
      WHERE lower(respchartvaluelabel) IN ('fio2', 'fio2 (%%)') AND respchartoffset::int BETWEEN 0 AND 1439",
    raw("vitalPeriodic"), raw("vitalAperiodic"), raw("nurseCharting"), raw("respiratoryCharting"))
  med_sql <- sprintf("SELECT id, lower(drugname) drug, lower(routeadmin) route, try_cast(drugstartoffset AS DOUBLE) st,
    try_cast(drugstopoffset AS DOUBLE) en FROM pop JOIN %s ON patientunitstayid = id
    WHERE lower(coalesce(drugordercancelled, '')) NOT IN ('yes', 'true', '1')", raw("medication"))
  sup_sql <- sprintf("
    WITH vaso AS (
        SELECT id, 1 vaso1 FROM pop JOIN %s e ON e.patientunitstayid = pop.id
        WHERE regexp_matches(lower(e.drugname), 'norepinephrine|levophed|epinephrine|phenylephrine|neo-synephrine|vasopressin|dopamine')
          AND coalesce(try_cast(e.drugrate AS DOUBLE), 0) > 0 AND try_cast(e.infusionoffset AS int) BETWEEN 0 AND 1439
        UNION
        SELECT id, 1 FROM pop JOIN %s t ON t.patientunitstayid = pop.id
        WHERE regexp_matches(lower(t.treatmentstring), 'vasopressors') AND try_cast(t.treatmentoffset AS int) BETWEEN 0 AND 1439),
      imv AS (
        SELECT id, 1 imv1 FROM pop JOIN %s t ON t.patientunitstayid = pop.id
        WHERE lower(t.treatmentstring) LIKE '%%mechanical ventilation%%' AND try_cast(t.treatmentoffset AS int) BETWEEN 0 AND 1439
        UNION
        SELECT id, 1 FROM pop JOIN %s a ON a.patientunitstayid = pop.id WHERE a.oobintubday1 = '1')
    SELECT pop.id, CASE WHEN pop.id IN (SELECT id FROM vaso) THEN 1 ELSE 0 END vaso1,
      CASE WHEN pop.id IN (SELECT id FROM imv) THEN 1 ELSE 0 END imv1 FROM pop",
    raw("infusionDrug"), raw("treatment"), raw("treatment"), raw("apachePredVar"))
}

# Landmark: still in the index ICU and alive in hospital beyond 48 h.
make("pop", "FROM base WHERE dur > 2880 AND obs > 2880")
make("support", sup_sql)

# Laboratory values in [0, 48) h; repeated results at the same minute are reduced to their median.
make("lab", sprintf("SELECT id, t, k, median(v) v FROM (%s) WHERE
    (k = 'wbc' AND v BETWEEN 0.1 AND 250 AND u IN ('k/ul', 'k/mcl', '10^3/ul', '10*3/ul')) OR
    (k = 'plt' AND v BETWEEN 1 AND 2000 AND u IN ('k/ul', 'k/mcl', '10^3/ul', '10*3/ul')) OR
    (k = 'hb' AND v BETWEEN 2 AND 24 AND u = 'g/dl') OR
    (k = 'cr' AND v BETWEEN 0.1 AND 30 AND u = 'mg/dl') OR
    (k = 'bun' AND v BETWEEN 1 AND 300 AND u = 'mg/dl') OR
    (k = 'lac' AND v BETWEEN 0.1 AND 30 AND trim(u) = 'mmol/l') GROUP BY ALL", lab_sql))
lab_keys <- setdiff(names(lab_map), "lac")
first_day <- paste(sprintf("arg_min(v, t) FILTER (WHERE k = '%s' AND t >= 0 AND t < 1440) %s1", lab_keys, lab_keys), collapse = ", ")
make("labs", sprintf("SELECT id, %s,
    arg_min(v, t) FILTER (WHERE k = 'wbc' AND t >= 1440) wbc2,
    arg_min(v, t) FILTER (WHERE k = 'wbc' AND t >= -360 AND t < 1440) wbc1_ext,
    max(v) FILTER (WHERE k = 'lac' AND t >= -360 AND t < 1440) lac1,
    min(t) FILTER (WHERE k = 'wbc' AND t >= 0 AND t < 1440) t1, min(t) FILTER (WHERE k = 'wbc' AND t >= 1440) t2,
    count(*) FILTER (WHERE k = 'wbc' AND t >= 0 AND t < 1440) nw1, count(*) FILTER (WHERE k = 'wbc' AND t >= 1440) nw2
  FROM lab GROUP BY 1", first_day))
# Day-1 vital signs: median of per-minute medians in [0, 24) h; MAP prefers arterial readings.
# Highest temperature and FiO2, lowest Glasgow Coma Scale (charted total or the sum of the three components) in [0, 24) h.
make("vitals", sprintf("
  WITH r0 AS (SELECT id, t, CASE WHEN k IN ('tf', 'tc') THEN 'temp' ELSE k END k,
        CASE WHEN k = 'tf' THEN (v - 32) / 1.8 WHEN k = 'fio2' AND v <= 1 THEN v * 100 ELSE v END v FROM (%s)),
    clean AS (SELECT id, t, k, median(v) v FROM r0 WHERE
      (k = 'hr' AND v BETWEEN 20 AND 250) OR (k = 'rr' AND v BETWEEN 4 AND 80) OR
      (k = 'sat' AND v BETWEEN 50 AND 100) OR (k IN ('art', 'cuff') AND v BETWEEN 25 AND 180) OR
      (k = 'temp' AND v BETWEEN 30 AND 43) OR (k = 'fio2' AND v BETWEEN 21 AND 100) OR
      (k = 'gcs' AND v BETWEEN 3 AND 15) OR (k = 'gcse' AND v BETWEEN 1 AND 4) OR (k = 'gcsv' AND v BETWEEN 1 AND 5) OR
      (k = 'gcsm' AND v BETWEEN 1 AND 6) GROUP BY ALL),
    gsum AS (SELECT id, min(s) gmin FROM (SELECT id, t, sum(v) s FROM clean WHERE k IN ('gcse', 'gcsv', 'gcsm')
             GROUP BY 1, 2 HAVING count(*) = 3) GROUP BY 1),
    agg AS (SELECT id, median(v) FILTER (WHERE k = 'hr') hr, median(v) FILTER (WHERE k = 'rr') rr,
      median(v) FILTER (WHERE k = 'sat') sat,
      coalesce(median(v) FILTER (WHERE k = 'art'), median(v) FILTER (WHERE k = 'cuff')) map1,
      max(v) FILTER (WHERE k = 'temp') tmax1, max(v) FILTER (WHERE k = 'fio2') fio2max1,
      min(v) FILTER (WHERE k = 'gcs') gtot FROM clean GROUP BY 1)
  SELECT agg.* EXCLUDE (gtot), coalesce(least(gtot, gmin), gtot, gmin) gcs1 FROM agg LEFT JOIN gsum USING (id)", vit_sql))
# Systemic corticosteroid order active between ICU admission and the day-2 WBC sample.
# Missing when no medication order of any kind is recorded in that interval.
make("meds", sprintf("
  WITH orders AS (%s)
  SELECT m.id, max((regexp_matches(drug, 'predniso|prednilo|methylpred|dexamethasone|hydrocortisone|solu.medrol|solu.cortef|decadron')
      AND regexp_matches(coalesce(route, ''), '(^po$|^iv|^im$|oral|intraven|intramus|by mouth|gastric|nasogast|feeding tube|^ng$|^og$)')
      AND NOT regexp_matches(drug, 'cream|ointment|eye drop|ophth|suppos|topical|rectal|otic'))::int) steroid
  FROM orders m JOIN labs l USING (id)
  WHERE st < t2 AND coalesce(en, st) >= 0 AND drug IS NOT NULL GROUP BY 1", med_sql))
# Any systemic antibiotic order active from 6 h before ICU admission to 24 h; med_any marks observed medication records.
make("abx", sprintf("
  WITH orders AS (%s)
  SELECT id, max((regexp_matches(drug, 'cillin|cef|ceph|penem|floxacin|mycin|micin|cycline|vancomycin|linezolid|metronidazole|sulfamethoxazole|trimethoprim|aztreonam|colistin|polymyxin|daptomycin|tazobactam|sulbactam')
      AND NOT regexp_matches(drug || ' ' || coalesce(route, ''), 'ophth|topical|cream|ointment|eye|otic|vaginal|lock|flush'))::int) abx1,
    1 med_any
  FROM orders WHERE st < 1440 AND coalesce(en, st) >= -360 AND drug IS NOT NULL GROUP BY 1", med_sql))
make("final", "SELECT p.id, p.pid, p.site, p.hosp, p.dur, p.obs, p.discharge, p.death, p.age, p.male, p.y, p.icudied,
    p.heme, p.narrow, p.narrow2_dx, p.cap_str, p.icu_surg, p.copd, p.chf, p.dm, p.ckd, l.* EXCLUDE (id), v.* EXCLUDE (id),
    s.steroid, o.vaso1, o.imv1, a.abx1, a.med_any
  FROM pop p LEFT JOIN labs l USING (id) LEFT JOIN vitals v USING (id) LEFT JOIN meds s USING (id)
  LEFT JOIN support o USING (id) LEFT JOIN abx a USING (id)")
d <- dbGetQuery(con, "SELECT * FROM final")
stopifnot(!anyDuplicated(d$id), !anyDuplicated(d$hosp))
for (v in c("id", "pid", "site", "hosp")) d[[v]] <- as.character(d[[v]])
flow <- dbGetQuery(con, "SELECT count(*) total, count(*) FILTER (WHERE dur > 1440 AND obs > 1440) at24,
  count(*) FILTER (WHERE dur > 2880 AND obs > 2880) at48 FROM base")
flow <- lapply(flow, as.numeric)
saveRDS(list(data = d, flow = flow), file.path(priv, paste0(src, "_extract.rds")))
message(src, ": ", nrow(d), " stays at the 48-h landmark saved")
