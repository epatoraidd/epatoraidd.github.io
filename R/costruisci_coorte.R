# =====================================================================================
# Costruzione della coorte "con varici" da un dataset (file Excel della clinica).
# Stesse regole della coorte 355 del dataset 2026-11-25 (prima in Python, non importato):
# rifatta in R e verificata il 2026-12-15 sul dataset 2026-11-25 (stessi 355 pazienti, stessi
# 92 eventi, stessi esami; tempi uguali a meno dell'arrotondamento a 4 decimali).
#
#   - visite ordinate per data; baseline NOCB: per ogni campo il primo valore non vuoto;
#   - esclusi al baseline, in quest'ordine: ascite, encefalopatia, sanguinamento GI o HCC;
#     varici; scompenso epatico in atto; poi i pazienti con una sola visita;
#   - outcome: prima visita di follow-up (dopo la prima) con ascite, encefalopatia,
#     sanguinamento GI, HCC o varici (valore > 0);
#   - tempo_date_anni: (data dell'evento o dell'ultima visita - data della prima visita) / 365.25;
#   - oss_prima_visita / oss_ultima_visita: "Anni di Osservazione" alla prima e all'ultima visita
#     (tempo immortale; mancanti se la colonna non c'e', come nel dataset 2026-12-14).
#
# Uso (dalla cartella principale):
#   Rscript R/costruisci_coorte.R 2026-12-14 file="data/raw/2026-12-14/Database epato 14.12.2026.xlsx"
#   Rscript R/costruisci_coorte.R 2026-11-25 file=data/raw/database_25-11-26.xlsx verifica=coorte355
# Scrive data/<id>/coorte<N>_con_followup.csv e i sottocampioni B = 200 e B = 1000 (python/sottocampioni.py);
# con verifica=<coorte> invece confronta con la coorte gia' salvata e non scrive nulla.
# Stampa il blocco della coorte da mettere in sorgenti/<id>.yml (scritto dallo script se il file non c'e').
# =====================================================================================

source("R/funzioni/comuni.R")

arg <- leggi_argomenti(list(dataset = "2026-11-25", file = "data/raw/database_25-11-26.xlsx",
                            verifica = ""))
if (!file.exists(arg$file)) stop("File non trovato: ", arg$file)

COLONNE_ESAMI <- c(plt = "PLT", gr = "GR", gb = "GB", neutrofili = "Neutrofili", linfociti = "Linfociti",
  hb = "Hb", mcv = "MCV", proteine_totali = "Proteine Totali Siero", albumina = "Albumina",
  gammaglobuline = "Gammaglobuline", inr = "INR", pt = "PT", bilirubina = "Bilirubina Totale",
  creatinina = "Creatinina", sodio = "Sodio", potassio = "Potassio", glicemia = "Glicemia",
  colesterolo_tot = "Colesterolo Totale", hdl = "Colesterolo HDL", ldl = "Colesterolo LDL",
  trigliceridi = "Trigliceridi", ast = "GOT/AST", alt = "GPT/ALT", ggt = "GGT", alp = "ALP")
stopifnot(identical(names(COLONNE_ESAMI), ESAMI))
COLONNE_CLINICA <- c(ascite = "Ascite", encefalopatia = "Encefalopatia",
  sanguinamento = "Sanguinamento Gastrointestinale", hcc = "HCC", varici = "Varici",
  scompenso = "Scompenso Epatico In Atto")

# ---- Lettura (riga 1 dell'Excel = sezioni, riga 2 = nomi delle colonne) ----
d <- readxl::read_excel(arg$file, skip = 1, col_types = "text", .name_repair = "minimal")
mancano <- setdiff(c("Codice Paziente", "Data Valutazione", COLONNE_ESAMI, COLONNE_CLINICA), names(d))
if (length(mancano)) stop("Colonne non trovate nell'Excel: ", paste(mancano, collapse = ", "))
num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", trimws(x))))

v <- data.frame(codice = d[["Codice Paziente"]], data = num(d[["Data Valutazione"]]), riga = seq_len(nrow(d)))
if (anyNA(v$codice) || anyNA(v$data)) stop("Visite senza codice paziente o senza data valutazione")
for (k in names(COLONNE_ESAMI)) v[[k]] <- num(d[[COLONNE_ESAMI[[k]]]])
for (k in names(COLONNE_CLINICA)) v[[k]] <- num(d[[COLONNE_CLINICA[[k]]]])
v$oss <- if ("Anni di Osservazione" %in% names(d)) num(d[["Anni di Osservazione"]]) else NA_real_
v <- v[order(v$codice, v$data, v$riga), ]
N_VISITE <- nrow(v); N_PAZ <- length(unique(v$codice))

# ---- Un record per paziente ----
primo <- function(x) { x <- x[!is.na(x)]; if (length(x)) x[1] else NA }
ultimo <- function(x) { x <- x[!is.na(x)]; if (length(x)) x[length(x)] else NA }
complicanza <- function(p) with(p, (ascite > 0) | (encefalopatia > 0) | (sanguinamento > 0) | (hcc > 0) | (varici > 0))
paz <- do.call(rbind, lapply(split(v, v$codice), function(p) {
  r <- as.data.frame(lapply(p[c(ESAMI, names(COLONNE_CLINICA))], primo))
  fu <- p[-1, ]
  ev <- which(complicanza(fu) %in% TRUE)
  t_fine <- if (length(ev)) fu$data[ev[1]] else max(p$data)
  data.frame(codice = p$codice[1], visite = nrow(p), evento = as.integer(length(ev) > 0),
             tempo_date_anni = round((t_fine - p$data[1]) / 365.25, 4),
             oss_prima_visita = primo(p$oss), oss_ultima_visita = ultimo(p$oss), r)
}))

# ---- Selezione ----
si <- function(x) !is.na(x) & x > 0
passi <- list(
  list(motivo = "ascite, encefalopatia, sanguinamento GI o HCC al baseline",
       esclude = function(p) si(p$ascite) | si(p$encefalopatia) | si(p$sanguinamento) | si(p$hcc)),
  list(motivo = "varici al baseline", esclude = function(p) si(p$varici)),
  list(motivo = "scompenso in atto al baseline", esclude = function(p) si(p$scompenso)),
  list(motivo = "una sola visita (nessun follow-up)", esclude = function(p) p$visite < 2))
selezione <- list(); coorte <- paz
for (s in passi) {
  e <- s$esclude(coorte)
  selezione[[length(selezione) + 1]] <- list(motivo = s$motivo, esclusi = sum(e))
  coorte <- coorte[!e, ]
}
coorte <- coorte[order(coorte$codice), c("codice", "evento", "tempo_date_anni", "oss_prima_visita",
                                         "oss_ultima_visita", ESAMI)]
rownames(coorte) <- NULL
NOME <- paste0("coorte", nrow(coorte))

cat(sprintf("\n==== Dataset %s: costruzione della coorte con varici ====\n", arg$dataset))
cat(sprintf("Excel: %s (%d visite, %d pazienti)\n", arg$file, N_VISITE, N_PAZ))
for (s in selezione) cat(sprintf("  esclusi %4d  %s\n", s$esclusi, s$motivo))
cat(sprintf("Coorte: %d pazienti, %d eventi (%s)\n", nrow(coorte), sum(coorte$evento), NOME))
cat(sprintf("Follow-up mediano %.2f anni; esami mancanti al baseline: %s\n", median(coorte$tempo_date_anni),
            paste(sprintf("%s %d", ESAMI, colSums(is.na(coorte[ESAMI])))[colSums(is.na(coorte[ESAMI])) > 0], collapse = ", ")))

# ---- Verifica su una coorte gia' salvata ----
if (nzchar(arg$verifica)) {
  o <- leggi_coorte(leggi_dataset(arg$dataset), arg$verifica)
  stopifnot(setequal(o$codice, coorte$codice))
  m <- merge(o, coorte, by = "codice", suffixes = c(".vecchia", ".nuova"))
  diff_num <- function(a, b) sum(xor(is.na(a), is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) > 1e-6))
  cat(sprintf("\nVerifica con %s: stessi pazienti; eventi diversi %d; tempo, differenza massima %.6f anni\n",
              arg$verifica, sum(m$evento.vecchia != m$evento.nuova), max(abs(m$tempo_date_anni.vecchia - m$tempo_date_anni.nuova))))
  for (k in c(ESAMI, "oss_prima_visita", "oss_ultima_visita"))
    cat(sprintf("  %-18s valori diversi: %d\n", k, diff_num(m[[paste0(k, ".vecchia")]], m[[paste0(k, ".nuova")]])))
  quit(save = "no")
}

# ---- Scrittura ----
dir_dati <- file.path("data", arg$dataset); dir.create(dir_dati, showWarnings = FALSE, recursive = TRUE)
f_coorte <- paste0(NOME, "_con_followup.csv")
write.csv(coorte, file.path(dir_dati, f_coorte), row.names = FALSE, na = "")
sotto <- list()
for (B in c(200, 1000)) {
  f_sub <- sprintf("%s_sottocampioni_B%d.csv", NOME, B)
  if (system2("python3", c("python/sottocampioni.py", nrow(coorte), B, shQuote(file.path(dir_dati, f_sub)))) != 0)
    stop("python/sottocampioni.py non riuscito")
  sotto[[as.character(B)]] <- f_sub
}
blocco <- list(descrizione = paste0("Stessi criteri e stesso outcome della coorte 355 del dataset 2026-11-25. ",
                 "Esclusi: ", paste(sprintf("%s (%d)", sapply(selezione, `[[`, "motivo"),
                                                       sapply(selezione, `[[`, "esclusi")), collapse = "; "), "."),
               file = f_coorte, pazienti = nrow(coorte), eventi = sum(coorte$evento), outcome = "con_varici",
               selezione = selezione, sottocampioni = sotto)
f_yml <- file.path("sorgenti", paste0(arg$dataset, ".yml"))
if (!file.exists(f_yml)) {
  scheda <- list(id = arg$dataset, descrizione = paste("Dataset del", format(as.Date(arg$dataset), "%d/%m/%Y")),
                 file_excel = basename(arg$file), pazienti = N_PAZ, visite = N_VISITE,
                 coorti = setNames(list(blocco), NOME))
  writeLines(c(sprintf("# Dataset %s: scheda scritta da R/costruisci_coorte.R", arg$dataset),
               yaml::as.yaml(scheda, indent.mapping.sequence = TRUE)), f_yml)
  cat("\nScheda del dataset scritta:", f_yml, "\n")
} else {
  cat("\n", f_yml, "esiste gia': blocco della coorte da controllare/aggiungere a mano:\n")
  cat(yaml::as.yaml(setNames(list(blocco), NOME), indent.mapping.sequence = TRUE))
}
cat("Coorte salvata:", file.path(dir_dati, f_coorte), "\n")
