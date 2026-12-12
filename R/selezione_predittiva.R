# =====================================================================================
# Numero di esami scelto in base alla previsione (regola fissata il 2026-12-11 12:13, prima
# di vedere il risultato; vedi CLAUDE.md):
#   1. ordine degli esami: lambda stabile del LASSO-Cox (penalita' piu' forte con frequenza
#      >= soglia), dalla piu' alta; a parita', frequenza massima sul percorso;
#   2. RSF con i primi k esami, k = 1..K; AUC a 4 anni in validazione incrociata;
#   3. k scelto = il piu' piccolo con AUC media >= AUC massima - 1 errore standard
#      (errore standard con la correzione di Nadeau e Bengio per la CV ripetuta, dal 2026-12-11 12:41);
#   4. stima onesta: ordine, curva e scelta di k rifatti nel training di ogni fold esterno
#      (stessi fold di R/rsf.R), poi RSF con i k esami scelti valutata sul test.
#
# Uso (dalla cartella principale del repository, dopo R/lasso_cox.R):
#   Rscript R/selezione_predittiva.R 2026-11-25 coorte=coorte355
# Scrive in results/<dataset>/selezione/<coorte>_tempo-date_h<orizzonte>_:
#   curva.csv (coorte intera), scelta.csv, annidata_fold.csv, annidata_metriche.csv,
#   annidata_calibrazione_{gruppi,curva,indici}.csv (solo aggregati), riepilogo.txt
# Richiede: randomForestSRC, survival, glmnet, timeROC
# =====================================================================================

source("R/funzioni/comuni.R")
source("R/funzioni/modelli.R")

arg <- leggi_argomenti(list(dataset = "2026-11-25", coorte = "coorte355", orizzonte = 4, K = 8,
                            fold = 5, ripetizioni = 10, fold_interni = 5, ripetizioni_interne = 2,
                            ntree = 1000, nodesize = 15, nsplit = 10, B = 1000, soglia = 0.6,
                            seme = 42, core = 10))
imposta_modelli(arg$orizzonte, arg$ntree, arg$nodesize, arg$nsplit)

est <- leggi_dataset(arg$dataset)
dat <- pulisci_implausibili(leggi_coorte(est, arg$coorte))
d0  <- data.frame(tempo = dat$tempo_date_anni, evento = dat$evento, dat[, ESAMI])
VARIANTE <- sprintf("tempo-date_h%g", arg$orizzonte)
ANALISI  <- sprintf("%s_%s_%s_selezione-predittiva", est$id, arg$coorte, VARIANTE)
radice   <- file.path(cartella_risultati(est, "selezione"), sprintf("%s_%s_", arg$coorte, VARIANTE))

# ---- 1. ordine degli esami ---------------------------------------------------------------
ordina <- function(lambda_stabile, frequenza_massima, esami) {
  ls <- ifelse(is.na(lambda_stabile), -Inf, lambda_stabile)
  esami[order(-ls, -frequenza_massima)]
}
ordine_da_stability <- function(st) {
  ls <- apply(st$freq, 1, function(r) if (any(r >= arg$soglia)) st$lambda[which(r >= arg$soglia)[1]] else NA)
  ordina(ls, apply(st$freq, 1, max), rownames(st$freq))
}

# ---- 2. curva: AUC a 4 anni della RSF con i primi k esami ---------------------------------
# Restituisce una riga per fold e k. Mediane dei mancanti stimate nel training di ogni fold.
curva <- function(d, ordine, fold, seme_base, core = 1) {
  compiti <- expand.grid(f = seq_len(max(fold[[1]])), r = seq_along(fold))
  uno <- function(i) {
    r <- compiti$r[i]; f <- compiti$f[i]; te_i <- fold[[r]] == f
    tr <- d[!te_i, ]; te <- d[te_i, ]
    m <- mediane(tr, ESAMI); tr <- imputa(tr, ESAMI, m); te <- imputa(te, ESAMI, m)
    do.call(rbind, lapply(seq_len(arg$K), function(k)
      data.frame(ripetizione = r, fold = f, k = k,
                 auc = auc_h(te$tempo, te$evento, rischio_rsf(tr, te, ordine[1:k], seme_base + i)))))
  }
  ris <- if (core > 1) parallel::mclapply(seq_len(nrow(compiti)), uno, mc.cores = core)
         else lapply(seq_len(nrow(compiti)), uno)
  if (any(sapply(ris, inherits, "try-error"))) stop("Errore nella curva: ", ris[[which(sapply(ris, inherits, "try-error"))[1]]])
  do.call(rbind, ris)
}

# ---- 3. scelta di k: regola dell'errore standard ------------------------------------------
# n_fold: fold per ripetizione (per la correzione di Nadeau e Bengio)
riassumi <- function(cv, n_fold) {
  a <- do.call(rbind, lapply(split(cv$auc, cv$k), function(x)
    c(auc_media = mean(x), ds = sd(x), n_fold = length(x), es = es_nadeau_bengio(x, n_fold))))
  data.frame(k = as.integer(rownames(a)), a)
}
scegli_k <- function(a) {
  b <- which.max(a$auc_media)
  min(a$k[a$auc_media >= a$auc_media[b] - a$es[b]])
}

cat(sprintf("\n==== Dataset %s, %s: numero di esami scelto per previsione (RSF, AUC a %g anni) ====\n",
            est$id, arg$coorte, arg$orizzonte))
t0 <- Sys.time()
options(rf.cores = 1)

# ---- coorte intera: ordine dal LASSO-Cox (R/lasso_cox.R, B = 1000), curva, scelta ---------
lasso <- read.csv(file.path("results", est$id, "lasso", sprintf("%s_tempo-date_B1000_frequenze_25_esami.csv", arg$coorte)),
                  stringsAsFactors = FALSE)
ORDINE <- ordina(lasso$lambda_stabile, lasso$frequenza_massima, lasso$esame)
fold <- crea_fold(d0$evento, arg$fold, arg$ripetizioni, arg$seme)
cv_tutti <- curva(d0, ORDINE, fold, arg$seme * 1000, core = arg$core)
a <- riassumi(cv_tutti, arg$fold)
a$esame_aggiunto <- ORDINE[a$k]
K_SCELTO <- scegli_k(a)
b <- which.max(a$auc_media)
cat(sprintf("Curva sulla coorte intera: %.1f minuti\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- 4. stima onesta: tutta la procedura nel training di ogni fold esterno ---------------
compiti <- expand.grid(fold = seq_len(arg$fold), ripetizione = seq_len(arg$ripetizioni))
uno_fold <- function(i) {
  r <- compiti$ripetizione[i]; f <- compiti$fold[i]; seme <- arg$seme * 1000 + i
  te_i <- fold[[r]] == f
  tr <- d0[!te_i, ]; te <- d0[te_i, ]
  m <- mediane(tr, ESAMI); tr_i <- imputa(tr, ESAMI, m); te_i2 <- imputa(te, ESAMI, m)
  st <- stability_lasso(matrice_standardizzata(tr_i), tr_i$tempo, tr_i$evento,
                        sottocampioni(nrow(tr_i), arg$B, seme), soglia = arg$soglia)
  ordine <- ordine_da_stability(st)
  fi <- crea_fold(tr$evento, arg$fold_interni, arg$ripetizioni_interne, seme)
  k <- scegli_k(riassumi(curva(tr, ordine, fi, seme * 100), arg$fold_interni))
  rischio <- rischio_rsf(tr_i, te_i2, ordine[1:k], seme)
  out <- data.frame(analisi = ANALISI, ripetizione = r, fold = f, k_scelto = k,
             esami = paste(ordine[1:k], collapse = ","), n_test = nrow(te), eventi_test = sum(te$evento),
             t(metriche(te$tempo, te$evento, rischio, soglia_km(tr_i))))
  attr(out, "previsioni") <- data.frame(paziente = which(fold[[r]] == f), modello = "rsf_predittiva_annidata",
                                        rischio = rischio)
  out
}
ris <- parallel::mclapply(seq_len(nrow(compiti)), uno_fold, mc.cores = arg$core)
if (any(sapply(ris, inherits, "try-error"))) stop("Errore in un fold: ", ris[[which(sapply(ris, inherits, "try-error"))[1]]])
ann <- do.call(rbind, ris)
cal <- calibrazione_modelli(media_previsioni(do.call(rbind, lapply(ris, attr, "previsioni"))),
                            d0$tempo, d0$evento, ANALISI)
cat(sprintf("Totale: %.1f minuti\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

nomi_m <- c("c_index", "auc", "brier", "accuratezza", "sensibilita", "specificita", "soglia")
ann_m <- data.frame(analisi = ANALISI, modello = "rsf_predittiva", metrica = nomi_m,
                    media = colMeans(ann[, nomi_m]), ds = apply(ann[, nomi_m], 2, sd), row.names = NULL)

write.csv(cbind(analisi = ANALISI, a), paste0(radice, "curva.csv"), row.names = FALSE)
write.csv(data.frame(analisi = ANALISI, k_scelto = K_SCELTO, esami = paste(ORDINE[1:K_SCELTO], collapse = ","),
                     k_massimo = a$k[b], auc_massima = a$auc_media[b], es_massimo = a$es[b],
                     soglia_1es = a$auc_media[b] - a$es[b], ordine = paste(ORDINE, collapse = ",")),
          paste0(radice, "scelta.csv"), row.names = FALSE)
write.csv(ann, paste0(radice, "annidata_fold.csv"), row.names = FALSE)
write.csv(ann_m, paste0(radice, "annidata_metriche.csv"), row.names = FALSE)
for (k in names(cal)) write.csv(cal[[k]], paste0(radice, "annidata_calibrazione_", k, ".csv"), row.names = FALSE)

sink(paste0(radice, "riepilogo.txt"), split = TRUE)
cat("=====================================================================\n")
cat("ANALISI:   ", ANALISI, "\n")
cat(sprintf("Coorte:     %s, %d pazienti, %d eventi\n", arg$coorte, nrow(d0), sum(d0$evento)))
cat(sprintf("Regola:     RSF con i primi k esami (k = 1..%d), AUC a %g anni, CV %d x %d; k = il piu' piccolo entro 1 ES (Nadeau-Bengio) dal massimo\n",
            arg$K, arg$orizzonte, arg$fold, arg$ripetizioni))
cat(sprintf("Data dell'esecuzione: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
cat("=====================================================================\n\n")
print(a[, c("k", "esame_aggiunto", "auc_media", "ds", "es")], row.names = FALSE, digits = 3)
cat(sprintf("\nAUC massima %.3f con k = %d; soglia (massimo - 1 ES) %.3f\n", a$auc_media[b], a$k[b], a$auc_media[b] - a$es[b]))
cat(sprintf("k scelto: %d -> %s\n", K_SCELTO, paste(ORDINE[1:K_SCELTO], collapse = ", ")))
cat("\nStima onesta (procedura rifatta in ogni fold esterno):\n")
print(ann_m[, c("metrica", "media", "ds")], row.names = FALSE, digits = 3)
cat("\nCalibrazione della stima onesta:\n"); print(cal$indici[, c("indice", "valore")], row.names = FALSE, digits = 3)
cat("\nk scelto nei fold esterni:\n"); print(table(ann$k_scelto))
cat("\nInsiemi di esami scelti nei fold esterni:\n"); print(sort(table(ann$esami), decreasing = TRUE))
sink()
