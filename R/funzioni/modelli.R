# =====================================================================================
# Funzioni comuni ai modelli di sopravvivenza (RSF, Cox) e alla loro validazione.
# Si caricano con source("R/funzioni/modelli.R") dopo comuni.R, poi si chiama
# imposta_modelli(orizzonte, ntree, nodesize, nsplit).
# =====================================================================================
suppressPackageStartupMessages({library(survival); library(randomForestSRC); library(timeROC)})

MOD <- new.env()
imposta_modelli <- function(orizzonte = 4, ntree = 1000, nodesize = 15, nsplit = 10) {
  MOD$H <- orizzonte; MOD$ntree <- ntree; MOD$nodesize <- nodesize; MOD$nsplit <- nsplit
}

# ---- preprocessing stimato sul training ---------------------------------------------------
mediane <- function(d, v) sapply(v, function(x) median(d[[x]], na.rm = TRUE))
imputa  <- function(d, v, m) { for (x in v) d[[x]][is.na(d[[x]])] <- m[[x]]; d }
# Per il Cox: log degli esami con |asimmetria| > 1 nel training
trasforma_cox <- function(tr, te, v) {
  for (x in v) if (abs(asimmetria(tr[[x]])) > 1 && min(tr[[x]]) > 0) { tr[[x]] <- log(tr[[x]]); te[[x]] <- log(te[[x]]) }
  list(tr = tr, te = te)
}

# ---- modelli: restituiscono il rischio all'orizzonte per i pazienti del test -------------
# tr e te: data frame con colonne tempo, evento e gli esami
rischio_costante <- function(tr, te) {
  km <- survfit(Surv(tempo, evento) ~ 1, data = tr)
  rep(1 - summary(km, times = MOD$H, extend = TRUE)$surv, nrow(te))
}
rsf <- function(d, v, seme, importanza = "none")
  rfsrc(as.formula(paste("Surv(tempo, evento) ~", paste(v, collapse = "+"))),
        data = d[, c("tempo", "evento", v)], ntree = MOD$ntree, nodesize = MOD$nodesize,
        nsplit = MOD$nsplit, splitrule = "logrank", importance = importanza, seed = -seme)
rischio_rsf <- function(tr, te, v, seme) {
  if (!length(v)) return(rischio_costante(tr, te))
  p <- predict(rsf(tr, v, seme), te[, v, drop = FALSE])
  j <- sum(p$time.interest <= MOD$H)
  if (j == 0) rep(0, nrow(te)) else 1 - p$survival[, j]
}
# training = TRUE: aggiunge l'attributo "training" con il rischio previsto per i pazienti del training
# (per il Cox, sul training stesso; per l'oblique RSF, fuori dal campione bootstrap di ogni albero),
# usato per stimare nel solo training i terzili di rischio.
con_training <- function(r, r_tr, training) { if (training) attr(r, "training") <- r_tr; r }
rischio_cox <- function(tr, te, v, training = FALSE) {
  if (!length(v)) return(con_training(rischio_costante(tr, te), rischio_costante(tr, tr), training))
  z <- trasforma_cox(tr, te, v)
  f <- coxph(as.formula(paste("Surv(tempo, evento) ~", paste(v, collapse = "+"))), data = z$tr)
  prevedi <- function(nd) 1 - as.numeric(summary(survfit(f, newdata = nd), times = MOD$H, extend = TRUE)$surv)
  con_training(prevedi(z$te), if (training) prevedi(z$tr), training)
}
# Soglia di classificazione: incidenza cumulativa all'orizzonte (Kaplan-Meier) nel training
soglia_km <- function(tr) {
  km <- survfit(Surv(tempo, evento) ~ 1, data = tr)
  1 - summary(km, times = MOD$H, extend = TRUE)$surv
}

# ---- metriche all'orizzonte (IPCW) ----------------------------------------------------------
auc_h <- function(t, e, r)
  if (length(unique(r)) == 1) 0.5 else
    unname(timeROC(t, e, r, cause = 1, weighting = "marginal", times = MOD$H, iid = FALSE)$AUC[2])

# Pesi IPCW all'orizzonte: casi (evento entro H) e controlli (liberi da evento a H); i censurati
# prima di H hanno peso 0
pesi_ipcw <- function(t, e) {
  H <- MOD$H
  G <- survfit(Surv(t, 1 - e) ~ 1)                        # censura (Kaplan-Meier inverso)
  Gf <- function(s) summary(G, times = s, extend = TRUE)$surv
  caso <- t <= H & e == 1; contr <- t > H
  w <- numeric(length(t))
  w[caso]  <- 1 / sapply(t[caso] - 1e-8, Gf)
  w[contr] <- 1 / Gf(H)
  list(w = w, caso = caso, contr = contr)
}
# Sensibilita', specificita' e accuratezza IPCW di una classificazione (pos = positivo al test)
classifica_ipcw <- function(p, pos) with(p, c(
  sensibilita = sum(w[caso] * pos[caso]) / sum(w[caso]),
  specificita = sum(w[contr] * !pos[contr]) / sum(w[contr]),
  accuratezza = (sum(w[caso] * pos[caso]) + sum(w[contr] * !pos[contr])) / sum(w[caso | contr])))

# Brier IPCW all'orizzonte (p = pesi_ipcw(t, e))
brier_ipcw <- function(p, r) with(p, (sum(w[caso] * (1 - r[caso])^2) + sum(w[contr] * r[contr]^2)) / length(w))

metriche <- function(t, e, r, soglia) {
  p <- pesi_ipcw(t, e)
  cl <- classifica_ipcw(p, r >= soglia)
  brier <- brier_ipcw(p, r)
  cidx <- concordance(Surv(t, e) ~ r, reverse = TRUE)$concordance
  c(c_index = cidx, auc = auc_h(t, e, r), brier = brier, accuratezza = unname(cl["accuratezza"]),
    sensibilita = unname(cl["sensibilita"]), specificita = unname(cl["specificita"]), soglia = soglia)
}

# Terzili di rischio: limiti = 33° e 67° percentile del rischio previsto nel training (r_tr),
# applicati ai pazienti del test. Restituisce il terzile di ogni paziente del test (1 basso, 3 alto)
# e sensibilita'/specificita' IPCW per due regole: "alto" (positivo = terzo terzile) e
# "medio_alto" (positivo = secondo o terzo terzile).
terzili <- function(t, e, r, r_tr) {
  lim <- unname(quantile(r_tr, c(1, 2) / 3))
  g <- 1L + (r >= lim[1]) + (r >= lim[2])
  p <- pesi_ipcw(t, e)
  m <- rbind(alto = classifica_ipcw(p, g == 3), medio_alto = classifica_ipcw(p, g >= 2))
  list(terzile = g, limiti = lim,
       metriche = data.frame(regola = rownames(m), m, limite = lim[c(2, 1)], row.names = NULL))
}
# Incidenza osservata (Kaplan-Meier) all'orizzonte per terzile
incidenza_terzili <- function(t, e, g) do.call(rbind, lapply(1:3, function(k) {
  i <- g == k
  s <- summary(survfit(Surv(t[i], e[i]) ~ 1), times = MOD$H, extend = TRUE)
  data.frame(terzile = k, pazienti = sum(i), eventi = sum(e[i]), incidenza_km = 1 - s$surv)
}))

# ---- fold stratificati per evento -----------------------------------------------------------
# Lista di vettori (uno per ripetizione) con il numero di fold di ogni paziente
crea_fold <- function(evento, n_fold, n_rip, seme) {
  set.seed(seme)
  lapply(seq_len(n_rip), function(r) {
    f <- integer(length(evento))
    for (g in 0:1) { i <- which(evento == g); f[i] <- sample(rep_len(seq_len(n_fold), length(i))) }
    f
  })
}

# Sottocampioni di meta' dei pazienti (B x n/2), per la stability selection dentro un training
sottocampioni <- function(n, B, seme) {
  set.seed(seme); t(replicate(B, sort(sample(n, floor(n / 2)))))
}

# Oblique Random Survival Forest (aorsf, Jaeger et al.): parametri predefiniti tranne n_tree = MOD$ntree
orsf_fit <- function(tr, v, seme, oob = FALSE, ...) {
  tr$tempo <- pmax(tr$tempo, 1e-3)
  aorsf::orsf(tr[, c("tempo", "evento", v)], as.formula(paste("Surv(tempo, evento) ~", paste(v, collapse = "+"))),
              n_tree = MOD$ntree, tree_seeds = seme, oobag_pred_type = if (oob) "risk" else "none",
              oobag_pred_horizon = MOD$H, n_thread = 1, ...)
}
rischio_orsf <- function(tr, te, v, seme, training = FALSE, ...) {
  if (!length(v)) return(con_training(rischio_costante(tr, te), rischio_costante(tr, tr), training))
  f <- orsf_fit(tr, v, seme, oob = training, ...)
  r <- as.numeric(predict(f, new_data = te[, v, drop = FALSE], pred_type = "risk", pred_horizon = MOD$H))
  con_training(r, if (training) as.numeric(f$pred_oobag), training)
}

# Importanza per permutazione dell'oblique RSF (aorsf: calo del C-index out-of-bag) su tutti i dati,
# con IC 95% come randomForestSRC::subsample (Ishwaran e Lu 2019): B sottocampioni senza reinserimento
# di m = n * exp(-1) pazienti, stratificati per evento; varianza jackknife delete-d
# m / (n - m) * media((vimp_b - vimp)^2); IC = vimp +- 1.96 * ES.
vimp_orsf <- function(d, v, seme, B = 100, core = 1) {
  d$tempo <- pmax(d$tempo, 1e-3)
  fm <- as.formula(paste("Surv(tempo, evento) ~", paste(v, collapse = "+")))
  stima <- function(x, s) {
    f <- aorsf::orsf(x[, c("tempo", "evento", v)], fm, n_tree = MOD$ntree, tree_seeds = s,
                     importance = "permute", n_thread = 1)
    aorsf::orsf_vi(f)[v]
  }
  tutto <- stima(d, seme)
  n <- nrow(d); m <- round(n * exp(-1))
  set.seed(seme)
  idx <- lapply(seq_len(B), function(b) unlist(lapply(split(seq_len(n), d$evento), function(g)
    g[sample.int(length(g), round(length(g) * m / n))])))
  sub <- do.call(rbind, parallel::mclapply(seq_len(B), function(b) stima(d[idx[[b]], ], seme + b),
                                           mc.cores = core))
  es <- sqrt(m / (n - m) * colMeans(sweep(sub, 2, tutto)^2))
  data.frame(esame = v, vimp = unname(tutto), ic_inferiore = unname(tutto - 1.96 * es),
             ic_superiore = unname(tutto + 1.96 * es), p = unname(pnorm(-tutto / es)))
}

# Errore standard di una media su J fold di CV ripetuta (correzione di Nadeau e Bengio, 2003):
# ES = DS * sqrt(1/J + n_test/n_train), con n_test/n_train = 1/(n_fold - 1)
es_nadeau_bengio <- function(x, n_fold) sd(x) * sqrt(1 / length(x) + 1 / (n_fold - 1))

# Media per paziente delle previsioni fuori dal fold (una per ripetizione).
# prev: data frame con colonne paziente, modello, rischio
media_previsioni <- function(prev) aggregate(rischio ~ paziente + modello, data = prev, FUN = mean)

# Calibrazione all'orizzonte: restituisce solo aggregati (mai valori per paziente).
#   gruppi: quantili del rischio previsto, rischio medio previsto e incidenza osservata (KM) con IC 95%
#   curva:  incidenza osservata in funzione del rischio previsto (Cox su spline naturale del
#           cloglog del rischio, 3 gradi di liberta'; Austin, Harrell e van Klaveren, Stat Med 2020)
#   indici: O/E (osservato KM / medio previsto), pendenza di calibrazione (Cox sul cloglog), ICI, E50, E90
calibrazione <- function(t, e, r, n_gruppi = 5) {
  H <- MOD$H
  r <- pmin(pmax(r, 1e-4), 1 - 1e-4)
  km_h <- function(tt, ee) {
    s <- summary(survfit(Surv(tt, ee) ~ 1), times = H, extend = TRUE)
    c(oss = 1 - s$surv, inf = 1 - s$upper, sup = 1 - s$lower)
  }
  g <- cut(r, unique(quantile(r, seq(0, 1, length.out = n_gruppi + 1))), include.lowest = TRUE, labels = FALSE)
  gruppi <- do.call(rbind, lapply(sort(unique(g)), function(k) {
    i <- g == k
    data.frame(gruppo = k, pazienti = sum(i), eventi = sum(e[i]), previsto = mean(r[i]), t(km_h(t[i], e[i])))
  }))
  cll <- log(-log(1 - r))
  d <- data.frame(t = t, e = e, cll = cll)
  f <- coxph(Surv(t, e) ~ splines::ns(cll, df = 3), data = d, x = TRUE)
  oss_di <- function(x) 1 - as.numeric(summary(survfit(f, newdata = data.frame(cll = x)), times = H, extend = TRUE)$surv)
  oss_i <- oss_di(cll)
  griglia <- seq(quantile(r, 0.01), quantile(r, 0.99), length.out = 50)
  curva <- data.frame(previsto = griglia, osservato = oss_di(log(-log(1 - griglia))))
  pend <- unname(coef(coxph(Surv(t, e) ~ cll, data = d)))
  diff <- abs(oss_i - r)
  indici <- c(oe = unname(km_h(t, e)["oss"]) / mean(r), pendenza = pend, ici = mean(diff),
              e50 = unname(median(diff)), e90 = unname(quantile(diff, 0.9)),
              previsto_medio = mean(r), osservato_km = unname(km_h(t, e)["oss"]))
  list(gruppi = gruppi, curva = curva, indici = indici)
}

# Calibrazione di piu' modelli, in tabelle lunghe con la colonna modello
calibrazione_modelli <- function(prev_media, t, e, analisi) {
  ris <- lapply(split(prev_media, prev_media$modello), function(p) {
    p <- p[order(p$paziente), ]
    list(modello = p$modello[1], c = calibrazione(t[p$paziente], e[p$paziente], p$rischio))
  })
  list(gruppi = do.call(rbind, lapply(ris, function(x) data.frame(analisi = analisi, modello = x$modello, x$c$gruppi))),
       curva  = do.call(rbind, lapply(ris, function(x) data.frame(analisi = analisi, modello = x$modello, x$c$curva))),
       indici = do.call(rbind, lapply(ris, function(x) data.frame(analisi = analisi, modello = x$modello,
                                                                  indice = names(x$c$indici), valore = x$c$indici))))
}

# Ottimizzazione degli iperparametri dell'oblique RSF (regola fissata il 2026-12-12 09:18, vedi CLAUDE.md):
# griglia leaf_min_obs x mtry; criterio = Brier IPCW all'orizzonte sulle previsioni out-of-bag del training;
# a parita', leaf_min_obs piu' alto, poi mtry piu' basso. Restituisce la griglia con il Brier e la riga scelta.
GRIGLIA_ORSF <- expand.grid(leaf_min_obs = c(5, 10, 20, 40), mtry = 1:4)
ottimizza_orsf <- function(tr, v, seme, griglia = GRIGLIA_ORSF) {
  griglia <- griglia[griglia$mtry <= length(v), ]
  p <- pesi_ipcw(tr$tempo, tr$evento)
  griglia$brier_oob <- sapply(seq_len(nrow(griglia)), function(i) {
    f <- orsf_fit(tr, v, seme, oob = TRUE, leaf_min_obs = griglia$leaf_min_obs[i], mtry = griglia$mtry[i])
    brier_ipcw(p, as.numeric(f$pred_oobag))
  })
  o <- order(round(griglia$brier_oob, 10), -griglia$leaf_min_obs, griglia$mtry)
  list(griglia = griglia, scelta = griglia[o[1], ])
}
