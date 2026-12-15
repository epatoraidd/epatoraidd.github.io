# =====================================================================================
# Random Survival Forest (con Cox come confronto) per un dataset e una coorte, con
# validazione incrociata ripetuta e metriche a un orizzonte fissato.
#
# Uso (dalla cartella principale del repository):
#   Rscript R/rsf.R 2026-11-25 coorte=coorte355 orizzonte=4
# In RStudio/Positron: modificare i default qui sotto e fare source("R/rsf.R").
#
# Insiemi di esami, valutati negli stessi fold con RSF (randomForestSRC), oblique RSF (aorsf, parametri
# predefiniti, n_tree = ntree) e Cox (tranne "tutti"):
#   modello    esami del LASSO-Cox con la regola dell'analisi principale (regola=almeno_k, min_esami = 4,
#              B = 1000; file _almeno4 di results/<dataset>/lasso/): modello principale
#   annidata   lo stesso LASSO-Cox (stessa regola, B_annidata sottocampioni) rifatto nel solo training di
#              ogni fold: stima onesta della procedura, che non ha visto i pazienti di test
#   mb         esami del LASSO-Cox con la regola di Meinshausen e Buhlmann (analisi di sensibilita')
#   tutti      i 25 esami
# Se una selezione non sceglie nessun esame, il rischio previsto e' lo stesso per tutti
# (incidenza cumulativa del training).
# In ogni fold, tutto si stima sul training: mediane per i mancanti, trasformazioni,
# selezione, modello, soglia di classificazione.
# Metriche sul test di ogni fold, all'orizzonte (anni):
#   C-index (Harrell), AUC dipendente dal tempo (IPCW, timeROC), Brier (IPCW),
#   accuratezza, sensibilita', specificita' (IPCW: i censurati prima dell'orizzonte non contano).
#   Soglia di rischio: incidenza cumulativa all'orizzonte (Kaplan-Meier) nel training.
# Modelli finali su tutta la coorte: RSF per ogni insieme di esami; importanza per permutazione (VIMP)
# con intervallo di confidenza al 95% (subsampling, Ishwaran e Lu 2019); stessa importanza per l'oblique RSF.
#
# Scrive in results/<dataset>/rsf/<coorte>_tempo-date_h<orizzonte>_cv<fold>x<ripetizioni>_:
#   metriche_fold.csv, metriche.csv, selezione_annidata.csv, iperparametri.csv, importanza.csv,
#   calibrazione_{gruppi,curva,indici}.csv (RSF, ORSF e Cox, 4 esami e annidata; solo aggregati),
#   orsf_ottimizzazione.csv (oblique RSF ottimizzata nel training di ogni fold: analisi di sensibilita'),
#   terzili_km.csv, terzili_a_rischio.csv (curve di incidenza cumulativa per terzile, media sulle ripetizioni),
#   terzili_metriche.csv, terzili_gruppi.csv (ORSF e Cox, 4 esami e annidata: terzili di rischio
#   con limiti stimati nel training, sensibilita'/specificita' IPCW per "alto" e "medio o alto"),
#   riepilogo.txt
# Richiede: randomForestSRC, aorsf, survival, glmnet, timeROC
# =====================================================================================

source("R/funzioni/comuni.R")
source("R/funzioni/modelli.R")

arg <- leggi_argomenti(list(dataset = "2026-11-25", coorte = "coorte355",
                            orizzonte = 4, fold = 5, ripetizioni = 10, ntree = 1000, nodesize = 15,
                            nsplit = 10, B_annidata = 1000, B_vimp = 100, soglia = 0.6, min_esami = 4, max_esami = 0, seme = 42, core = 10))
H <- arg$orizzonte
imposta_modelli(H, arg$ntree, arg$nodesize, arg$nsplit)

est <- leggi_dataset(arg$dataset)
dat <- pulisci_implausibili(leggi_coorte(est, arg$coorte))
tempo <- dat$tempo_date_anni; evento <- dat$evento
# Esami scelti dal LASSO-Cox sull'intera coorte (R/lasso_cox.R, B = 1000), con le due regole
leggi_sel <- function(suffisso) {
  f <- file.path("results", est$id, "lasso", sprintf("%s_tempo-date_B1000%s_frequenze_25_esami.csv", arg$coorte, suffisso))
  if (!file.exists(f)) stop("Lanciare prima R/lasso_cox.R: manca ", f)
  x <- read.csv(f, stringsAsFactors = FALSE); x$esame[x$selezionato == "si"]
}
# max_esami > 0 (elaborazione 03): al massimo max_esami esami, i primi per frequenza, anche nella selezione annidata.
# Con regola diversa da quella dei 4 esami i file hanno un nome a parte, per non sovrascrivere l'analisi principale.
SUFF_REGOLA <- sprintf("_almeno%d%s", arg$min_esami, if (arg$max_esami > 0) sprintf("_primi%d", arg$max_esami) else "")
MAX_ESAMI <- if (arg$max_esami > 0) arg$max_esami else Inf
INSIEMI <- list(modello = leggi_sel(SUFF_REGOLA), mb = leggi_sel(""), tutti = ESAMI)
stopifnot(length(INSIEMI$modello) > 0, all(unlist(INSIEMI) %in% ESAMI))
VARIANTE <- sprintf("tempo-date_h%g_cv%dx%d%s", H, arg$fold, arg$ripetizioni, if (SUFF_REGOLA == "_almeno4") "" else SUFF_REGOLA)
ANALISI  <- sprintf("%s_%s_%s", est$id, arg$coorte, VARIANTE)
radice   <- file.path(cartella_risultati(est, "rsf"), sprintf("%s_%s_", arg$coorte, VARIANTE))

fold <- crea_fold(evento, arg$fold, arg$ripetizioni, arg$seme)
MODELLI_TERZILI <- c("orsf_modello", "orsf_annidata", "cox_modello", "cox_annidata")
compiti <- expand.grid(fold = seq_len(arg$fold), ripetizione = seq_len(arg$ripetizioni))

uno_fold <- function(k) {
  r <- compiti$ripetizione[k]; f <- compiti$fold[k]; seme <- arg$seme * 1000 + k
  te_i <- fold[[r]] == f
  d <- data.frame(tempo = tempo, evento = evento, dat[, ESAMI])
  tr <- d[!te_i, ]; te <- d[te_i, ]
  m <- mediane(tr, ESAMI); tr <- imputa(tr, ESAMI, m); te <- imputa(te, ESAMI, m)
  # selezione annidata: LASSO-Cox (regola del modello) sul solo training
  sub <- sottocampioni(nrow(tr), arg$B_annidata, seme)
  sel <- stability_lasso(matrice_standardizzata(tr), tr$tempo, tr$evento, sub, soglia = arg$soglia,
                         regola = "almeno_k", min_esami = arg$min_esami, max_esami = MAX_ESAMI)$selezionati
  soglia <- soglia_km(tr)
  ott <- ottimizza_orsf(tr, INSIEMI$modello, seme)      # analisi di sensibilita' (vedi CLAUDE.md)
  rischi <- list(rsf_modello = rischio_rsf(tr, te, INSIEMI$modello, seme),
                 rsf_annidata = rischio_rsf(tr, te, sel, seme),
                 rsf_mb = rischio_rsf(tr, te, INSIEMI$mb, seme),
                 rsf_tutti = rischio_rsf(tr, te, INSIEMI$tutti, seme),
                 orsf_modello = rischio_orsf(tr, te, INSIEMI$modello, seme, training = TRUE),
                 orsf_annidata = rischio_orsf(tr, te, sel, seme, training = TRUE),
                 orsf_mb = rischio_orsf(tr, te, INSIEMI$mb, seme),
                 orsf_tutti = rischio_orsf(tr, te, INSIEMI$tutti, seme),
                 orsf_ottimizzata = rischio_orsf(tr, te, INSIEMI$modello, seme, leaf_min_obs = ott$scelta$leaf_min_obs,
                                                 mtry = ott$scelta$mtry),
                 cox_modello = rischio_cox(tr, te, INSIEMI$modello, training = TRUE),
                 cox_annidata = rischio_cox(tr, te, sel, training = TRUE),
                 cox_mb = rischio_cox(tr, te, INSIEMI$mb))
  out <- do.call(rbind, lapply(names(rischi), function(mod)
    data.frame(analisi = ANALISI, ripetizione = r, fold = f, modello = mod,
               n_test = nrow(te), eventi_test = sum(te$evento),
               t(metriche(te$tempo, te$evento, rischi[[mod]], soglia)))))
  attr(out, "selezionati") <- sel
  attr(out, "ottimizzazione") <- data.frame(ripetizione = r, fold = f, ott$griglia,
                                            scelto = seq_len(nrow(ott$griglia)) == as.integer(rownames(ott$scelta)))
  # terzili di rischio (limiti stimati sul training) per oblique RSF e Cox
  ter <- lapply(MODELLI_TERZILI, function(mod) terzili(te$tempo, te$evento, rischi[[mod]], attr(rischi[[mod]], "training")))
  names(ter) <- MODELLI_TERZILI
  attr(out, "terzili_metriche") <- do.call(rbind, lapply(MODELLI_TERZILI, function(mod)
    data.frame(ripetizione = r, fold = f, modello = mod, ter[[mod]]$metriche)))
  attr(out, "terzili") <- do.call(rbind, lapply(MODELLI_TERZILI, function(mod)
    data.frame(ripetizione = r, paziente = which(te_i), modello = mod, terzile = ter[[mod]]$terzile,
               rischio = as.numeric(rischi[[mod]]))))
  cal <- c("rsf_modello", "rsf_annidata", "orsf_modello", "orsf_annidata", "orsf_ottimizzata", "cox_modello", "cox_annidata")
  attr(out, "previsioni") <- do.call(rbind, lapply(cal, function(mod)
    data.frame(paziente = which(te_i), modello = mod, rischio = rischi[[mod]])))
  out
}

cat(sprintf("\n==== Dataset %s, %s: RSF e Cox, CV %d x %d, orizzonte %g anni (%d pazienti, %d eventi) ====\n",
            est$id, arg$coorte, arg$fold, arg$ripetizioni, H, nrow(dat), sum(evento)))
t0 <- Sys.time()
options(rf.cores = 1)
ris <- parallel::mclapply(seq_len(nrow(compiti)), uno_fold, mc.cores = arg$core)
errori <- sapply(ris, inherits, "try-error")
if (any(errori)) stop("Errore in un fold: ", ris[[which(errori)[1]]])
per_fold <- do.call(rbind, ris)
sel_fold <- lapply(ris, attr, "selezionati")
cal <- calibrazione_modelli(media_previsioni(do.call(rbind, lapply(ris, attr, "previsioni"))),
                            tempo, evento, ANALISI)
# Terzili: sensibilita'/specificita' per fold (media e DS); per terzile, pazienti, eventi, rischio previsto
# medio e incidenza KM a H sui pazienti di test riuniti per ripetizione (ognuno una volta), poi media
# sulle ripetizioni. Solo aggregati.
ter_fold <- do.call(rbind, lapply(ris, attr, "terzili_metriche"))
ter_m <- do.call(rbind, lapply(split(ter_fold, list(ter_fold$modello, ter_fold$regola), drop = TRUE), function(x)
  do.call(rbind, lapply(c("sensibilita", "specificita", "accuratezza", "limite"), function(k)
    data.frame(analisi = ANALISI, modello = x$modello[1], regola = x$regola[1], metrica = k,
               media = mean(x[[k]]), ds = sd(x[[k]]))))))
ter_p <- do.call(rbind, lapply(ris, attr, "terzili"))
ter_g <- do.call(rbind, lapply(split(ter_p, list(ter_p$modello, ter_p$ripetizione), drop = TRUE), function(x)
  data.frame(modello = x$modello[1], ripetizione = x$ripetizione[1],
             incidenza_terzili(tempo[x$paziente], evento[x$paziente], x$terzile),
             rischio_previsto = as.numeric(tapply(x$rischio, factor(x$terzile, 1:3), mean)))))
ter_g <- aggregate(cbind(pazienti, eventi, rischio_previsto, incidenza_km) ~ modello + terzile, data = ter_g, FUN = mean)
# Curve di incidenza cumulativa (1 - Kaplan-Meier) per terzile, su una griglia di tempi: una curva per
# ripetizione (pazienti di test riuniti), poi media puntuale sulle ripetizioni; pazienti a rischio
# ai tempi indicati, media sulle ripetizioni. Solo aggregati.
GRIGLIA_T <- seq(0, 10, by = 0.05); T_RISCHIO <- seq(0, 10, by = 2)
km_rep <- do.call(rbind, lapply(split(ter_p, list(ter_p$modello, ter_p$ripetizione), drop = TRUE), function(x)
  do.call(rbind, lapply(1:3, function(k) {
    i <- x$paziente[x$terzile == k]
    s <- summary(survfit(Surv(tempo[i], evento[i]) ~ 1), times = GRIGLIA_T, extend = TRUE)
    nr <- summary(survfit(Surv(tempo[i], evento[i]) ~ 1), times = T_RISCHIO, extend = TRUE)$n.risk
    data.frame(modello = x$modello[1], ripetizione = x$ripetizione[1], terzile = k, tempo = GRIGLIA_T,
               incidenza = 1 - s$surv, inferiore = 1 - s$upper, superiore = 1 - s$lower,
               a_rischio = ifelse(GRIGLIA_T %in% T_RISCHIO, nr[match(GRIGLIA_T, T_RISCHIO)], NA))
  }))))
ter_km <- aggregate(cbind(incidenza, inferiore, superiore) ~ modello + terzile + tempo, data = km_rep, FUN = mean)
ter_km <- data.frame(analisi = ANALISI, ter_km[order(ter_km$modello, ter_km$terzile, ter_km$tempo), ], row.names = NULL)
ter_nr <- aggregate(a_rischio ~ modello + terzile + tempo, data = km_rep[!is.na(km_rep$a_rischio), ], FUN = mean)
ter_nr <- data.frame(analisi = ANALISI, ter_nr[order(ter_nr$modello, ter_nr$terzile, ter_nr$tempo), ], row.names = NULL)
rm(km_rep)
# Ottimizzazione dell'oblique RSF: combinazione scelta nei fold e Brier out-of-bag medio della griglia
ott_fold <- do.call(rbind, lapply(ris, attr, "ottimizzazione"))
ott_tab <- aggregate(cbind(brier_oob, scelto) ~ leaf_min_obs + mtry, data = ott_fold, FUN = mean)
ott_tab <- data.frame(analisi = ANALISI, ott_tab[order(ott_tab$leaf_min_obs, ott_tab$mtry), ], row.names = NULL)
names(ott_tab)[names(ott_tab) == "scelto"] <- "frazione_fold_scelta"
ter_g <- data.frame(analisi = ANALISI, ter_g[order(ter_g$modello, ter_g$terzile), ], row.names = NULL)
rm(ter_p)
cat(sprintf("Validazione incrociata: %.1f minuti\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- riepilogo: media e DS tra i fold -------------------------------------------------------
nomi_m <- c("c_index", "auc", "brier", "accuratezza", "sensibilita", "specificita", "soglia")
riep <- do.call(rbind, lapply(unique(per_fold$modello), function(mod) {
  x <- per_fold[per_fold$modello == mod, nomi_m]
  data.frame(analisi = ANALISI, modello = mod, metrica = nomi_m,
             media = colMeans(x, na.rm = TRUE), ds = apply(x, 2, sd, na.rm = TRUE), row.names = NULL)
}))
sel_tab <- data.frame(analisi = ANALISI, esame = ESAMI,
                      frazione_fold = sapply(ESAMI, function(e) mean(sapply(sel_fold, function(s) e %in% s))),
                      row.names = NULL)
sel_tab <- sel_tab[order(-sel_tab$frazione_fold), ]
n_esami <- table(sapply(sel_fold, length))

# ---- modelli finali su tutta la coorte -----------------------------------------------------
d <- data.frame(tempo = tempo, evento = evento, dat[, ESAMI])
d <- imputa(d, ESAMI, mediane(d, ESAMI))
options(rf.cores = 1)   # un solo processore: importanza per permutazione riproducibile
finali <- lapply(INSIEMI[c("modello", "tutti")], function(v) rsf(d, v, arg$seme, importanza = "permute"))
# Intervallo di confidenza al 95% della VIMP: subsampling con stima jackknife "delete-d" della varianza
# (Ishwaran e Lu 2019; randomForestSRC::subsample, B_vimp sottocampioni, dimensione predefinita)
imp <- do.call(rbind, lapply(names(finali), function(k) {
  set.seed(arg$seme)
  ic <- extract.subsample(subsample(finali[[k]], B = arg$B_vimp, verbose = FALSE),
                          standardize = FALSE)$var.jk.sel.Z[INSIEMI[[k]], ]
  x <- data.frame(analisi = ANALISI, modello = paste0("rsf_", k), esame = INSIEMI[[k]],
                  vimp = unname(finali[[k]]$importance[INSIEMI[[k]]]),
                  ic_inferiore = ic$lower, ic_superiore = ic$upper, p = ic$pvalue)
  x[order(-x$vimp), ]
}))
# Stessa importanza con l'oblique RSF (aorsf), stessi insiemi e stesso metodo per l'IC
imp <- rbind(imp, do.call(rbind, lapply(c("modello", "tutti"), function(k) {
  x <- data.frame(analisi = ANALISI, modello = paste0("orsf_", k),
                  vimp_orsf(d, INSIEMI[[k]], arg$seme, arg$B_vimp, arg$core))
  x[order(-x$vimp), names(imp)]
})))
# Iperparametri dell'oblique RSF (valori predefiniti di aorsf, letti dal modello stimato su tutta la coorte)
of <- orsf_fit(d, INSIEMI$modello, arg$seme)
iper_orsf <- c(orsf_n_tree = of$n_tree, orsf_mtry = of$mtry, orsf_leaf_min_events = of$leaf_min_events,
               orsf_leaf_min_obs = of$leaf_min_obs, orsf_split_min_events = of$split_min_events,
               orsf_split_min_obs = of$split_min_obs, orsf_split_min_stat = round(of$split_min_stat, 2),
               orsf_split_rule = of$split_rule, orsf_n_split = of$n_split, orsf_n_retry = of$n_retry,
               orsf_sample_fraction = of$sample_fraction, orsf_lincomb = of$control$lincomb_type,
               orsf_lincomb_iter_max = of$control$lincomb_iter_max, orsf_lincomb_ties = of$control$lincomb_ties_method)
iper <- data.frame(analisi = ANALISI,
  parametro = c("ntree", "nodesize", "nsplit", "splitrule", paste0("mtry_", names(finali)),
                paste0("esami_", names(INSIEMI)), "pazienti", "eventi", "orizzonte_anni", "validazione",
                "B_annidata", "B_vimp", "soglia", "min_esami", "seme", "randomForestSRC", "aorsf", "errore_oob_modello"),
  valore = c(arg$ntree, arg$nodesize, arg$nsplit, "logrank", sapply(finali, `[[`, "mtry"),
             sapply(INSIEMI, paste, collapse = ","), nrow(d), sum(evento), H,
             sprintf("%d fold x %d ripetizioni, stratificati per evento", arg$fold, arg$ripetizioni),
             arg$B_annidata, arg$B_vimp, arg$soglia, arg$min_esami, arg$seme, as.character(packageVersion("randomForestSRC")),
             as.character(packageVersion("aorsf")), round(tail(finali$modello$err.rate, 1), 4)))
iper <- rbind(iper, data.frame(analisi = ANALISI, parametro = names(iper_orsf), valore = unname(iper_orsf)),
              data.frame(analisi = ANALISI, parametro = "survival", valore = as.character(packageVersion("survival"))))

write.csv(per_fold, paste0(radice, "metriche_fold.csv"), row.names = FALSE)
write.csv(riep, paste0(radice, "metriche.csv"), row.names = FALSE)
write.csv(sel_tab, paste0(radice, "selezione_annidata.csv"), row.names = FALSE)
write.csv(iper, paste0(radice, "iperparametri.csv"), row.names = FALSE)
write.csv(imp, paste0(radice, "importanza.csv"), row.names = FALSE)
for (k in names(cal)) write.csv(cal[[k]], paste0(radice, "calibrazione_", k, ".csv"), row.names = FALSE)
write.csv(ter_m, paste0(radice, "terzili_metriche.csv"), row.names = FALSE)
write.csv(ter_g, paste0(radice, "terzili_gruppi.csv"), row.names = FALSE)
write.csv(ter_km, paste0(radice, "terzili_km.csv"), row.names = FALSE)
write.csv(ter_nr, paste0(radice, "terzili_a_rischio.csv"), row.names = FALSE)
write.csv(ott_tab, paste0(radice, "orsf_ottimizzazione.csv"), row.names = FALSE)

sink(paste0(radice, "riepilogo.txt"), split = TRUE)
cat("=====================================================================\n")
cat("ANALISI:   ", ANALISI, "\n")
cat(sprintf("Coorte:     %s, %d pazienti, %d eventi, outcome %s\n", arg$coorte, nrow(dat), sum(evento),
            est$coorti[[arg$coorte]]$outcome))
cat(sprintf("Esami del modello (LASSO-Cox, almeno %d): %s; regola MB: %s; orizzonte %g anni; CV %d x %d\n",
            arg$min_esami, paste(INSIEMI$modello, collapse = ","), paste(INSIEMI$mb, collapse = ","),
            H, arg$fold, arg$ripetizioni))
cat(sprintf("Data dell'esecuzione: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
cat("=====================================================================\n\n")
x <- reshape(riep[, c("modello", "metrica", "media")], idvar = "modello", timevar = "metrica", direction = "wide")
names(x) <- sub("media\\.", "", names(x)); print(x, row.names = FALSE, digits = 3)
cat("\nCalibrazione (previsioni fuori dal fold, media sulle ripetizioni):\n")
print(reshape(cal$indici[, c("modello", "indice", "valore")], idvar = "modello", timevar = "indice",
              direction = "wide"), row.names = FALSE, digits = 3)
cat("\nTerzili di rischio (limiti dal training): sensibilita' e specificita' sul test\n")
print(reshape(ter_m[, c("modello", "regola", "metrica", "media")], idvar = c("modello", "regola"),
              timevar = "metrica", direction = "wide"), row.names = FALSE, digits = 3)
cat("\nTerzili: pazienti, eventi, rischio previsto e incidenza osservata (KM) a H, media sulle ripetizioni\n")
print(ter_g[, -1], row.names = FALSE, digits = 3)
cat("\nOblique RSF ottimizzata: Brier out-of-bag medio nel training e frazione dei fold in cui e' scelta\n")
print(ott_tab[, -1], row.names = FALSE, digits = 3)
cat("\nSelezione annidata: frazione dei fold in cui l'esame e' scelto\n")
print(head(sel_tab[sel_tab$frazione_fold > 0, c("esame", "frazione_fold")], 10), row.names = FALSE)
cat("\nNumero di esami scelti per fold:\n"); print(n_esami)
cat("\nModelli finali (tutta la coorte), importanza per permutazione:\n")
print(imp[, c("modello", "esame", "vimp", "ic_inferiore", "ic_superiore")], row.names = FALSE, digits = 3)
sink()
