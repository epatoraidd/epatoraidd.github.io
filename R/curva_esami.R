# =====================================================================================
# AUC a 4 anni al crescere del numero di esami, con oblique RSF (aorsf) e Cox.
# Gli esami entrano nell'ordine del LASSO-Cox (lambda stabile: penalita' piu' forte con frequenza
# >= soglia, dalla piu' alta; a parita', frequenza massima sul percorso), come in
# R/selezione_predittiva.R (che fa la stessa curva con la RSF). Per k = 1..K si stimano i due modelli
# con i primi k esami negli stessi 50 fold di R/rsf.R (5 fold x 10 ripetizioni, seme 42).
# Mediane dei mancanti e trasformazioni del Cox stimate nel training di ogni fold.
# L'ordine e' stimato su tutta la coorte: la curva descrive quanto aggiunge ogni esame, non e'
# una stima onesta della procedura.
#
# Uso (dalla cartella principale del repository, dopo R/lasso_cox.R):
#   Rscript R/curva_esami.R 2026-11-25 coorte=coorte355
# Scrive results/<dataset>/curva/<coorte>_tempo-date_h<orizzonte>_cv<fold>x<ripetizioni>_:
#   curva.csv (modello, k, esame aggiunto, AUC media, DS, errore standard di Nadeau e Bengio),
#   curva_fold.csv, riepilogo.txt
# Richiede: aorsf, survival, timeROC, randomForestSRC (caricato da modelli.R)
# =====================================================================================

source("R/funzioni/comuni.R")
source("R/funzioni/modelli.R")

arg <- leggi_argomenti(list(dataset = "2026-11-25", coorte = "coorte355", orizzonte = 4, K = 8,
                            fold = 5, ripetizioni = 10, ntree = 1000, soglia = 0.6, seme = 42, core = 10))
imposta_modelli(arg$orizzonte, arg$ntree)

est <- leggi_dataset(arg$dataset)
dat <- pulisci_implausibili(leggi_coorte(est, arg$coorte))
d0  <- data.frame(tempo = dat$tempo_date_anni, evento = dat$evento, dat[, ESAMI])
VARIANTE <- sprintf("tempo-date_h%g_cv%dx%d", arg$orizzonte, arg$fold, arg$ripetizioni)
ANALISI  <- sprintf("%s_%s_%s", est$id, arg$coorte, VARIANTE)
radice   <- file.path(cartella_risultati(est, "curva"), sprintf("%s_%s_", arg$coorte, VARIANTE))

lasso <- read.csv(file.path("results", est$id, "lasso", sprintf("%s_tempo-date_B1000_frequenze_25_esami.csv", arg$coorte)),
                  stringsAsFactors = FALSE)
ls <- ifelse(is.na(lasso$lambda_stabile), -Inf, lasso$lambda_stabile)
ORDINE <- lasso$esame[order(-ls, -lasso$frequenza_massima)]

fold <- crea_fold(d0$evento, arg$fold, arg$ripetizioni, arg$seme)
compiti <- expand.grid(f = seq_len(arg$fold), r = seq_len(arg$ripetizioni))

cat(sprintf("\n==== Dataset %s, %s: AUC a %g anni al crescere del numero di esami (oblique RSF e Cox) ====\n",
            est$id, arg$coorte, arg$orizzonte))
t0 <- Sys.time()
uno <- function(i) {
  r <- compiti$r[i]; f <- compiti$f[i]; te_i <- fold[[r]] == f
  tr <- d0[!te_i, ]; te <- d0[te_i, ]
  m <- mediane(tr, ESAMI); tr <- imputa(tr, ESAMI, m); te <- imputa(te, ESAMI, m)
  do.call(rbind, lapply(seq_len(arg$K), function(k) {
    v <- ORDINE[1:k]
    data.frame(ripetizione = r, fold = f, k = k,
               modello = c("orsf", "cox"),
               auc = c(auc_h(te$tempo, te$evento, rischio_orsf(tr, te, v, arg$seme * 1000 + i)),
                       auc_h(te$tempo, te$evento, rischio_cox(tr, te, v))))
  }))
}
ris <- parallel::mclapply(seq_len(nrow(compiti)), uno, mc.cores = arg$core)
if (any(sapply(ris, inherits, "try-error"))) stop("Errore in un fold: ", ris[[which(sapply(ris, inherits, "try-error"))[1]]])
cv <- data.frame(analisi = ANALISI, do.call(rbind, ris))
cat(sprintf("Tempo: %.1f minuti\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

a <- do.call(rbind, lapply(split(cv, list(cv$modello, cv$k)), function(x)
  data.frame(analisi = ANALISI, modello = x$modello[1], k = x$k[1], esame_aggiunto = ORDINE[x$k[1]],
             auc_media = mean(x$auc), ds = sd(x$auc), n_fold = nrow(x), es = es_nadeau_bengio(x$auc, arg$fold))))
a <- a[order(a$modello, a$k), ]

write.csv(a, paste0(radice, "curva.csv"), row.names = FALSE)
write.csv(cv, paste0(radice, "curva_fold.csv"), row.names = FALSE)

sink(paste0(radice, "riepilogo.txt"), split = TRUE)
cat("=====================================================================\n")
cat("ANALISI:   ", ANALISI, "\n")
cat(sprintf("Coorte:     %s, %d pazienti, %d eventi\n", arg$coorte, nrow(d0), sum(d0$evento)))
cat(sprintf("Curva:      oblique RSF (aorsf, n_tree %d, altri parametri predefiniti) e Cox con i primi k esami (k = 1..%d),\n",
            arg$ntree, arg$K))
cat(sprintf("            ordine del LASSO-Cox (lambda stabile, soglia %.1f); AUC a %g anni, CV %d x %d, seme %d\n",
            arg$soglia, arg$orizzonte, arg$fold, arg$ripetizioni, arg$seme))
cat(sprintf("Data dell'esecuzione: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
cat("=====================================================================\n\n")
print(a[, c("modello", "k", "esame_aggiunto", "auc_media", "ds", "es")], row.names = FALSE, digits = 3)
sink()
