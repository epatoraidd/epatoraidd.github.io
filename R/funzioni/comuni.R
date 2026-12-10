# =====================================================================================
# Funzioni comuni a tutte le analisi. Si caricano con source("R/funzioni/comuni.R")
# dalla cartella principale del repository.
# =====================================================================================

# I 25 esami di laboratorio al baseline
ESAMI <- c("plt", "gr", "gb", "neutrofili", "linfociti", "hb", "mcv", "proteine_totali", "albumina",
           "gammaglobuline", "inr", "pt", "bilirubina", "creatinina", "sodio", "potassio", "glicemia",
           "colesterolo_tot", "hdl", "ldl", "trigliceridi", "ast", "alt", "ggt", "alp")

# Limiti di plausibilita': i valori fuori dai limiti diventano mancanti
LIMITI_PLAUSIBILI <- list(gb = c(1000, 50000), sodio = c(120, 160), proteine_totali = c(4, 10),
                          pt = c(20, 150), gr = c(1.5e6, 9e6), ldl = c(1, 400), hdl = c(5, 200),
                          colesterolo_tot = c(40, 600), trigliceridi = c(10, 3000))

# Argomenti da riga di comando nella forma chiave=valore (es. B=1000).
# Il primo argomento senza "=" e' l'estrazione. In RStudio/Positron (source) si usano i default.
leggi_argomenti <- function(default) {
  a <- commandArgs(trailingOnly = TRUE)
  pos <- a[!grepl("=", a)]
  if (length(pos) >= 1) default$estrazione <- pos[1]
  for (kv in a[grepl("=", a)]) {
    k <- sub("=.*", "", kv); v <- sub("^[^=]*=", "", kv)
    if (!k %in% names(default)) stop("Argomento sconosciuto: ", k)
    default[[k]] <- if (is.numeric(default[[k]])) as.numeric(v) else v
  }
  default
}

# Configurazione di un'estrazione (estrazioni/<id>.yml)
leggi_estrazione <- function(id) {
  f <- file.path("estrazioni", paste0(id, ".yml"))
  if (!file.exists(f)) stop("Configurazione non trovata: ", f,
                            ". Esegui lo script dalla cartella principale (getwd() = ", getwd(), ")")
  yaml::read_yaml(f)
}

# Coorte di un'estrazione, con controllo di pazienti ed eventi attesi
leggi_coorte <- function(est, coorte) {
  cfg <- est$coorti[[coorte]]
  if (is.null(cfg)) stop("Coorte ", coorte, " non definita in estrazioni/", est$id, ".yml")
  f <- file.path("data", est$id, cfg$file)
  if (!file.exists(f)) stop("File non trovato: ", f)
  dat <- read.csv(f)
  if (nrow(dat) != cfg$pazienti || sum(dat$evento) != cfg$eventi)
    stop(sprintf("Coorte %s/%s: attesi %d pazienti e %d eventi, trovati %d e %d",
                 est$id, coorte, cfg$pazienti, cfg$eventi, nrow(dat), sum(dat$evento)))
  attr(dat, "file") <- f
  dat
}

# Valori implausibili -> mancanti
pulisci_implausibili <- function(dat, limiti = LIMITI_PLAUSIBILI) {
  for (v in names(limiti)) {
    x <- dat[[v]]
    x[!is.na(x) & (x < limiti[[v]][1] | x > limiti[[v]][2])] <- NA
    dat[[v]] <- x
  }
  dat
}

asimmetria <- function(x) {
  x <- x[!is.na(x)]; m <- mean(x); s <- sqrt(mean((x - m)^2)); mean((x - m)^3) / s^3
}

# Logaritmo se |asimmetria| > 1, mediana per i mancanti, standardizzazione
matrice_standardizzata <- function(dat, esami = ESAMI) {
  sapply(esami, function(v) {
    x <- dat[[v]]
    if (abs(asimmetria(x)) > 1 && min(x, na.rm = TRUE) > 0) x <- log(x)
    x[is.na(x)] <- median(x, na.rm = TRUE)
    (x - mean(x)) / sd(x)
  })
}

# Cartella dei risultati di un'analisi: results/<estrazione>/<area>/
cartella_risultati <- function(est, area) {
  d <- file.path("results", est$id, area)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}
