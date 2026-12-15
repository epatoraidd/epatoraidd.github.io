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
# Il primo argomento senza "=" e' il dataset. In RStudio/Positron (source) si usano i default.
leggi_argomenti <- function(default) {
  a <- commandArgs(trailingOnly = TRUE)
  pos <- a[!grepl("=", a)]
  if (length(pos) >= 1) default$dataset <- pos[1]
  for (kv in a[grepl("=", a)]) {
    k <- sub("=.*", "", kv); v <- sub("^[^=]*=", "", kv)
    if (!k %in% names(default)) stop("Argomento sconosciuto: ", k)
    default[[k]] <- if (is.numeric(default[[k]])) as.numeric(v) else v
  }
  default
}

# Scheda di un dataset (sorgenti/<id>.yml)
leggi_dataset <- function(id) {
  f <- file.path("sorgenti", paste0(id, ".yml"))
  if (!file.exists(f)) stop("Configurazione non trovata: ", f,
                            ". Esegui lo script dalla cartella principale (getwd() = ", getwd(), ")")
  yaml::read_yaml(f)
}

# Coorte di un dataset, con controllo di pazienti ed eventi attesi
leggi_coorte <- function(est, coorte) {
  cfg <- est$coorti[[coorte]]
  if (is.null(cfg)) stop("Coorte ", coorte, " non definita in sorgenti/", est$id, ".yml")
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

# Cartella dei risultati di un'analisi: results/<dataset>/<area>/
cartella_risultati <- function(est, area) {
  d <- file.path("results", est$id, area)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# Stability selection con LASSO-Cox (Meinshausen e Buhlmann, 2010), su una matrice gia' standardizzata.
# sub: matrice B x (n/2) di indici dei sottocampioni (meta' dei pazienti ciascuno).
# 40 penalita'; si tengono quelle stimate in almeno l'80% dei sottocampioni.
# Regione delle penalita': dalla piu' forte finche' il numero medio di esami scelti per sottocampione
# (q) resta <= q_max = sqrt(pfer * (2 * soglia - 1) * p): cosi' il numero atteso di falsi positivi
# e' al massimo pfer. Selezionati: gli esami con frequenza >= soglia in almeno una penalita' della regione.
# regola = "almeno_k" (regola dell'analisi preliminare, 25/11/2026): lambda di riferimento = la penalita'
# piu' forte con almeno min_esami esami con frequenza >= soglia; selezionati gli esami con frequenza >= soglia
# a quella penalita' (frequenza_regione = frequenza alla lambda di riferimento, lambda_confine = lambda di riferimento).
# max_esami (solo regola almeno_k): se piu' esami superano la soglia alla lambda di riferimento, si tengono i
# primi max_esami per frequenza (elaborazione 03, decisione dell'utente 2026-12-15). Inf = nessun limite.
stability_lasso <- function(X, tempo, evento, sub, soglia = 0.6, pfer = 1, regola = "mb", min_esami = 4,
                            max_esami = Inf) {
  y <- survival::Surv(pmax(tempo, 1e-3), evento)
  ties <- if (packageVersion("glmnet") >= "5.0") list(cox.ties = "breslow") else list()
  lam <- do.call(glmnet::glmnet, c(list(x = X, y = y, family = "cox", alpha = 1, nlambda = 40,
                                        lambda.min.ratio = 0.02, standardize = FALSE), ties))$lambda
  sel <- matrix(0, ncol(X), length(lam), dimnames = list(colnames(X), NULL)); den <- numeric(length(lam))
  for (b in seq_len(nrow(sub))) {
    i <- sub[b, ]
    f <- do.call(glmnet::glmnet, c(list(x = X[i, ], y = y[i], family = "cox", alpha = 1, lambda = lam,
                                        standardize = FALSE), ties))
    k <- match(signif(f$lambda, 10), signif(lam, 10))   # il percorso puo' fermarsi prima
    sel[, k] <- sel[, k] + (as.matrix(f$beta) != 0); den[k] <- den[k] + 1
  }
  tieni <- den >= 0.8 * nrow(sub)
  freq <- sweep(sel[, tieni, drop = FALSE], 2, den[tieni], "/")
  lam <- lam[tieni]                                     # dalla penalita' piu' forte alla piu' debole
  q <- colSums(freq)                                    # esami scelti in media per sottocampione
  if (regola == "almeno_k") {
    jref <- which(colSums(freq >= soglia) >= min_esami)[1]
    if (is.na(jref)) jref <- ncol(freq)
    f_rif <- freq[, jref]
    sel <- names(which(f_rif >= soglia))
    if (is.finite(max_esami)) sel <- sel[sel %in% names(head(sort(f_rif[sel], decreasing = TRUE), max_esami))]
    return(list(selezionati = sel, frequenza_regione = f_rif, freq = freq, lambda = lam,
                regione = seq_along(lam) <= jref, q = q, q_max = NA, lambda_confine = lam[jref]))
  }
  q_max <- sqrt(pfer * (2 * soglia - 1) * ncol(X))
  regione <- cumsum(q > q_max) == 0                     # penalita' forti fino al primo superamento di q_max
  f_reg <- if (any(regione)) apply(freq[, regione, drop = FALSE], 1, max) else setNames(rep(0, nrow(freq)), rownames(freq))
  list(selezionati = names(which(f_reg >= soglia)), frequenza_regione = f_reg, freq = freq, lambda = lam,
       regione = regione, q = q, q_max = q_max,
       lambda_confine = if (any(regione)) min(lam[regione]) else NA)
}
