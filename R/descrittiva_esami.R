# =====================================================================================
# Descrittiva dei 27 esami ematochimici su tutto il dataset (tutte le visite, nessuna
# selezione di pazienti), come in JASP e come in ERRE/scripts/descrittiva.R:
# validi, mancanti, media, DS, mediana, Q1-Q3, min-max, asimmetria (con errore standard),
# Shapiro-Wilk. Riassunto: media ± DS se |asimmetria| <= 1, altrimenti mediana [Q1-Q3].
# 25 esami sono quelli del LASSO (ESAMI in comuni.R); in piu' azotemia e HbA1c.
#
# Uso (dalla cartella principale del repository):
#   Rscript R/descrittiva_esami.R 2026-11-25 file=data/raw/database_25-11-26.xlsx pulisci=1
# In RStudio/Positron: modificare i default qui sotto e fare source("R/descrittiva_esami.R").
#
# pulisci = 1: valori fuori dai limiti di plausibilita' del LASSO -> mancanti (es. LDL = 0)
# pulisci = 0: valori grezzi, come nell'Excel
# Scrive in results/<estrazione>/descrittiva/:
#   esami_27_tutte-le-visite_<pulita|grezza>.csv, .tex (tabella LaTeX ruotata), .docx (Word)
# Richiede: readxl. La tabella LaTeX richiede rotating, booktabs, threeparttable.
# =====================================================================================

source("R/funzioni/comuni.R")

arg <- leggi_argomenti(list(estrazione = "2026-11-25",
                            file = "data/raw/database_25-11-26.xlsx",
                            pulisci = 1))
if (!file.exists(arg$file)) stop("File non trovato: ", arg$file)
VARIANTE <- if (arg$pulisci == 1) "pulita" else "grezza"
ANALISI  <- sprintf("%s_tutte-le-visite_esami-27_%s", arg$estrazione, VARIANTE)

# Esami: nome nelle analisi, colonna dell'Excel, nome in inglese, unita' (testo e LaTeX),
# fattore di scala per la visualizzazione
esami <- data.frame(rbind(
  c("plt", "PLT", "Platelet count", "x10^3/uL", "$\\times 10^3$/\\textmu L", 1e3),
  c("gr", "GR", "Red blood cell count", "x10^6/uL", "$\\times 10^6$/\\textmu L", 1e6),
  c("hb", "Hb", "Haemoglobin", "g/dL", "g/dL", 1),
  c("mcv", "MCV", "MCV", "fL", "fL", 1),
  c("gb", "GB", "White blood cell count", "x10^3/uL", "$\\times 10^3$/\\textmu L", 1e3),
  c("neutrofili", "Neutrofili", "Neutrophils", "%", "\\%", 1),
  c("linfociti", "Linfociti", "Lymphocytes", "%", "\\%", 1),
  c("albumina", "Albumina", "Albumin", "g/dL", "g/dL", 1),
  c("proteine_totali", "Proteine Totali Siero", "Total proteins", "g/dL", "g/dL", 1),
  c("gammaglobuline", "Gammaglobuline", "Gamma-globulins", "g/dL", "g/dL", 1),
  c("inr", "INR", "INR", "", "", 1),
  c("pt", "PT", "Prothrombin activity", "%", "\\%", 1),
  c("bilirubina", "Bilirubina Totale", "Total bilirubin", "mg/dL", "mg/dL", 1),
  c("ast", "GOT/AST", "AST", "U/L", "U/L", 1),
  c("alt", "GPT/ALT", "ALT", "U/L", "U/L", 1),
  c("ggt", "GGT", "GGT", "U/L", "U/L", 1),
  c("alp", "ALP", "ALP", "U/L", "U/L", 1),
  c("creatinina", "Creatinina", "Creatinine", "mg/dL", "mg/dL", 1),
  c("azotemia", "Azotemia", "Blood urea nitrogen", "mg/dL", "mg/dL", 1),
  c("sodio", "Sodio", "Sodium", "mmol/L", "mmol/L", 1),
  c("potassio", "Potassio", "Potassium", "mmol/L", "mmol/L", 1),
  c("glicemia", "Glicemia", "Glucose", "mg/dL", "mg/dL", 1),
  c("hba1c", "HbA1c", "HbA1c", "%", "\\%", 1),
  c("colesterolo_tot", "Colesterolo Totale", "Total cholesterol", "mg/dL", "mg/dL", 1),
  c("hdl", "Colesterolo HDL", "HDL cholesterol", "mg/dL", "mg/dL", 1),
  c("ldl", "Colesterolo LDL", "LDL cholesterol", "mg/dL", "mg/dL", 1),
  c("trigliceridi", "Trigliceridi", "Triglycerides", "mg/dL", "mg/dL", 1)), stringsAsFactors = FALSE)
names(esami) <- c("var", "excel", "nome", "unita", "unita_tex", "scala")
esami$scala <- as.numeric(esami$scala)
stopifnot(nrow(esami) == 27, all(ESAMI %in% esami$var))

gruppi_tex <- list("Blood count" = c("plt", "gr", "hb", "mcv", "gb", "neutrofili", "linfociti"),
                   "Liver synthesis and proteins" = c("albumina", "proteine_totali", "gammaglobuline", "inr", "pt", "bilirubina"),
                   "Liver enzymes" = c("ast", "alt", "ggt", "alp"),
                   "Renal function and electrolytes" = c("creatinina", "azotemia", "sodio", "potassio"),
                   "Metabolic" = c("glicemia", "hba1c", "colesterolo_tot", "hdl", "ldl", "trigliceridi"))
stopifnot(setequal(unlist(gruppi_tex), esami$var))

# ---- Lettura (riga 1 dell'Excel = sezioni, riga 2 = nomi delle colonne) ----
d <- readxl::read_excel(arg$file, skip = 1, col_types = "text", .name_repair = "minimal")
mancano <- setdiff(c(esami$excel, "Codice Paziente"), names(d))
if (length(mancano)) stop("Colonne non trovate nell'Excel: ", paste(mancano, collapse = ", "))
N <- nrow(d); N_PAZ <- length(unique(d[["Codice Paziente"]]))

# Testo -> numero: refusi e N/D diventano mancanti (contati in non_numerici)
dd <- data.frame(lapply(setNames(esami$excel, esami$var),
                        function(c) suppressWarnings(as.numeric(gsub(",", ".", trimws(d[[c]]))))))
non_numerici <- sapply(esami$excel, function(c) { x <- trimws(d[[c]]); x <- x[!is.na(x) & x != ""]
  sum(is.na(suppressWarnings(as.numeric(gsub(",", ".", x))))) })
fuori_limiti <- sapply(esami$var, function(v) { lim <- LIMITI_PLAUSIBILI[[v]]
  if (is.null(lim)) 0L else sum(!is.na(dd[[v]]) & (dd[[v]] < lim[1] | dd[[v]] > lim[2])) })
if (arg$pulisci == 1) dd <- pulisci_implausibili(dd)

cat(sprintf("\n==== Estrazione %s: descrittiva dei 27 esami, tutte le visite (%d visite, %d pazienti), valori %s ====\n",
            arg$estrazione, N, N_PAZ, if (arg$pulisci == 1) "implausibili come mancanti" else "grezzi"))

# ---- Funzioni (come ERRE/scripts/descrittiva.R) ----
asimm <- function(x) { n <- length(x); m <- mean(x); s <- sd(x)               # come JASP (G1 corretto)
  n / ((n - 1) * (n - 2)) * sum(((x - m) / s)^3) }
se_asimm <- function(n) sqrt(6 * n * (n - 1) / ((n - 2) * (n + 1) * (n + 3)))
dec <- function(x) { m <- abs(median(x, na.rm = TRUE)); if (m >= 100) 0 else if (m >= 10) 1 else 2 }
f <- function(x, k) formatC(x, format = "f", digits = k)
p_txt <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))

# ---- Tabella ----
tab <- do.call(rbind, lapply(seq_len(nrow(esami)), function(i) {
  v <- esami$var[i]; x <- dd[[v]] / esami$scala[i]; xv <- x[!is.na(x)]; k <- dec(xv)
  q <- quantile(xv, c(0.25, 0.5, 0.75), names = FALSE); sk <- asimm(xv)
  sw <- if (length(xv) >= 3 && length(xv) <= 5000) shapiro.test(xv) else list(statistic = NA, p.value = NA)
  data.frame(analisi = ANALISI, variabile = v, nome = esami$nome[i], unita = esami$unita[i],
             nel_lasso = v %in% ESAMI, validi = length(xv), mancanti = sum(is.na(x)),
             non_numerici = non_numerici[[i]], fuori_limiti = fuori_limiti[[v]],
             media = mean(xv), ds = sd(xv), mediana = q[2], q1 = q[1], q3 = q[3], min = min(xv), max = max(xv),
             asimmetria = sk, se_asimmetria = se_asimm(length(xv)),
             shapiro_W = unname(sw$statistic), shapiro_p = sw$p.value, parametrica = abs(sk) <= 1,
             riassunto = if (abs(sk) <= 1) paste0(f(mean(xv), k), " ± ", f(sd(xv), k))
                         else paste0(f(q[2], k), " [", f(q[1], k), "-", f(q[3], k), "]"),
             decimali = k, row.names = NULL)
}))
options(width = 220)
print(data.frame(variabile = tab$variabile, unita = tab$unita, lasso = tab$nel_lasso, validi = tab$validi,
                 mancanti = tab$mancanti, fuori_lim = tab$fuori_limiti,
                 media = signif(tab$media, 4), DS = signif(tab$ds, 3), mediana = signif(tab$mediana, 4),
                 Q1 = signif(tab$q1, 4), Q3 = signif(tab$q3, 4), min = signif(tab$min, 4), max = signif(tab$max, 4),
                 asimmetria = round(tab$asimmetria, 3), SW_p = p_txt(tab$shapiro_p), riassunto = tab$riassunto),
      row.names = FALSE)

dir_out <- cartella_risultati(list(id = arg$estrazione), "descrittiva")
radice <- file.path(dir_out, paste0("esami_27_tutte-le-visite_", VARIANTE))
write.csv(tab, paste0(radice, ".csv"), row.names = FALSE)

# ---- Tabella LaTeX (ruotata, come la Tabella 1 del report di ERRE) ----
tex <- c("\\begin{sidewaystable}", "\\centering", "\\begin{threeparttable}",
         paste0("\\caption{Laboratory tests at all visits (", N, " visits, ", N_PAZ, " patients",
                if (arg$pulisci == 1) "; implausible values treated as missing" else "",
                "). The summary reported in the text is in bold: ",
                "mean $\\pm$ SD for variables with absolute skewness up to 1, median [Q1--Q3] for the others.}"),
         "\\label{tab:esami-visite}", "\\footnotesize", "\\setlength{\\tabcolsep}{6pt}",
         "\\begin{tabular}{l l r r r r r r r}", "\\toprule",
         "Variable & Unit & Available & Missing, n (\\%) & Mean $\\pm$ SD & Median [Q1--Q3] & Range & Skewness & Shapiro--Wilk $p$ \\\\",
         "\\midrule")
for (gn in names(gruppi_tex)) {
  tex <- c(tex, "\\addlinespace[3pt]", paste0("\\multicolumn{9}{l}{\\textit{", gn, "}} \\\\"))
  for (v in gruppi_tex[[gn]]) {
    r <- tab[tab$variabile == v, ]; ci <- esami[esami$var == v, ]; k <- r$decimali
    ms <- paste0(f(r$media, k), " $\\pm$ ", f(r$ds, k)); mq <- paste0(f(r$mediana, k), " [", f(r$q1, k), "--", f(r$q3, k), "]")
    if (r$parametrica) ms <- paste0("\\textbf{", ms, "}") else mq <- paste0("\\textbf{", mq, "}")
    pp <- ifelse(r$shapiro_p < 0.001, "$<$0.001", formatC(r$shapiro_p, format = "f", digits = 3))
    tex <- c(tex, paste0(ci$nome, " & ", ci$unita_tex, " & ", r$validi, " & ", r$mancanti, " (", f(100 * r$mancanti / N, 1), ") & ",
                         ms, " & ", mq, " & ", f(r$min, k), "--", f(r$max, k), " & ",
                         gsub("-", "$-$", f(r$asimmetria, 2)), " & ", pp, " \\\\"))
  }
}
tex <- c(tex, "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}\\footnotesize",
         "\\item MCV, mean corpuscular volume; INR, international normalised ratio; AST, aspartate aminotransferase; ALT, alanine aminotransferase; GGT, gamma-glutamyl transferase; ALP, alkaline phosphatase; HbA1c, glycated haemoglobin.",
         "\\end{tablenotes}", "\\end{threeparttable}", "\\end{sidewaystable}")
writeLines(tex, paste0(radice, ".tex"), useBytes = TRUE)
# ---- Tabella Word (la stessa del sito) ----
source("R/funzioni/pagine.R")
f_docx <- word_descrittiva(arg$estrazione, VARIANTE)
cat("\nTabelle salvate:", paste0(radice, c(".csv", ".tex")), f_docx, "\n")
