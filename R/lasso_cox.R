# =====================================================================================
# LASSO-Cox con stability selection, per una qualsiasi estrazione e coorte.
#
# Uso (dalla cartella principale del repository):
#   Rscript R/lasso_cox.R 2026-11-25 coorte=coorte355 B=1000 tempo=tempo_date_anni
# In RStudio/Positron: modificare i default qui sotto e fare source("R/lasso_cox.R").
#
# Legge:   estrazioni/<estrazione>.yml
#          data/<estrazione>/<file della coorte>, data/<estrazione>/<file dei sottocampioni>
# Scrive:  results/<estrazione>/lasso/<coorte>_<tempo>_B<B>_{frequenze_25_esami.csv,
#          percorso_frequenze.csv, riepilogo.txt}
#
# I sottocampioni (meta' dei pazienti ciascuno, indici da 1) sono generati in Python con
# numpy.random.default_rng(42): leggendoli, R usa esattamente le stesse meta' di pazienti di Python.
# tempo: tempo_date_anni (da usare) oppure oss_ultima_visita / oss_prima_visita ("Anni di
# Osservazione", con tempo immortale: solo per riprodurre l'analisi preliminare).
# Richiede: survival, glmnet, yaml
# =====================================================================================

source("R/funzioni/comuni.R")

arg <- leggi_argomenti(list(estrazione = "2026-11-25", coorte = "coorte355", B = 1000,
                            tempo = "tempo_date_anni", soglia = 0.6))
NOMI_TEMPO <- c(tempo_date_anni   = "tempo dalle date (corretto)",
                oss_ultima_visita = "Anni di Osservazione, ultima visita",
                oss_prima_visita  = "Anni di Osservazione, prima visita")
SIGLA_TEMPO <- c(tempo_date_anni = "tempo-date", oss_ultima_visita = "anni-oss-ultima",
                 oss_prima_visita = "anni-oss-prima")
if (!arg$tempo %in% names(SIGLA_TEMPO)) stop("tempo non valido: ", arg$tempo)

est <- leggi_estrazione(arg$estrazione)
dat <- leggi_coorte(est, arg$coorte)
f_sub <- est$coorti[[arg$coorte]]$sottocampioni[[as.character(arg$B)]]
if (is.null(f_sub)) stop("Nessun file di sottocampioni con B = ", arg$B, " per ", arg$coorte)
f_sub <- file.path("data", est$id, f_sub)
sub <- as.matrix(read.csv(f_sub))

ANALISI  <- sprintf("%s_%s_%s_B%d", est$id, arg$coorte, SIGLA_TEMPO[arg$tempo], arg$B)
dir_out  <- cartella_risultati(est, "lasso")
radice   <- file.path(dir_out, sprintf("%s_%s_B%d", arg$coorte, SIGLA_TEMPO[arg$tempo], arg$B))
f_freq     <- paste0(radice, "_frequenze_25_esami.csv")
f_percorso <- paste0(radice, "_percorso_frequenze.csv")
f_testo    <- paste0(radice, "_riepilogo.txt")

suppressPackageStartupMessages({library(survival); library(glmnet)})
ties <- if (packageVersion("glmnet") >= "5.0") list(cox.ties = "breslow") else list()

# ---- 1-2. preprocessing --------------------------------------------------------------------
X <- matrice_standardizzata(pulisci_implausibili(dat))
SOGLIA <- arg$soglia

# ---- 3. stability selection: LASSO-Cox (alpha = 1, Breslow) su 40 penalita' --------------
y   <- Surv(pmax(dat[[arg$tempo]], 1e-3), dat$evento)
lam <- do.call(glmnet, c(list(x = X, y = y, family = "cox", alpha = 1, nlambda = 40,
                               lambda.min.ratio = 0.02, standardize = FALSE), ties))$lambda
sel <- matrix(0, ncol(X), length(lam), dimnames = list(ESAMI, NULL))
den <- numeric(length(lam))
for (b in seq_len(nrow(sub))) {
  i <- sub[b, ]
  f <- do.call(glmnet, c(list(x = X[i, ], y = y[i], family = "cox", alpha = 1, lambda = lam,
                              standardize = FALSE), ties))
  k <- match(signif(f$lambda, 10), signif(lam, 10))   # il percorso puo' fermarsi prima: conta solo le penalita' stimate
  sel[, k] <- sel[, k] + (as.matrix(f$beta) != 0)
  den[k] <- den[k] + 1
}
tieni <- den >= 0.8 * nrow(sub)                         # penalita' stimate in almeno l'80% dei sottocampioni
freq  <- sweep(sel[, tieni, drop = FALSE], 2, den[tieni], "/")
lam   <- lam[tieni]                                     # dalla penalita' piu' forte alla piu' debole
jref  <- which(colSums(freq >= SOGLIA) >= 4)[1]         # lambda di riferimento: la piu' forte con almeno 4 esami stabili
lambda_rif <- lam[jref]

# ---- 4. tabella per tutti i 25 esami -------------------------------------------------------
# frequenza_lambda_rif : frequenza di selezione alla lambda di riferimento
# lambda_stabile       : la penalita' piu' forte alla quale l'esame ha frequenza >= soglia; NA se mai
# frequenza_massima    : la frequenza piu' alta lungo tutto il percorso, con la sua lambda
lambda_stabile <- apply(freq, 1, function(r) if (any(r >= SOGLIA)) lam[which(r >= SOGLIA)[1]] else NA)
tab <- data.frame(analisi = ANALISI, esame = ESAMI,
                  frequenza_lambda_rif = round(freq[, jref], 3),
                  sopra_soglia = ifelse(freq[, jref] >= SOGLIA, "si", ""),
                  lambda_stabile = signif(lambda_stabile, 4),
                  frequenza_massima = round(apply(freq, 1, max), 3),
                  lambda_frequenza_massima = signif(lam[apply(freq, 1, which.max)], 4),
                  lambda_rif = signif(lambda_rif, 4), row.names = NULL)
tab <- tab[order(-tab$frequenza_lambda_rif, -tab$frequenza_massima), ]
tab <- cbind(posto = seq_len(nrow(tab)), tab)
write.csv(tab, f_freq, row.names = FALSE)
percorso <- data.frame(analisi = ANALISI, esame = ESAMI, round(freq, 3), row.names = NULL)
names(percorso)[-(1:2)] <- sprintf("lambda_%.5f", lam)
write.csv(percorso, f_percorso, row.names = FALSE)

# ---- 5. riepilogo a schermo e in un file di testo ------------------------------------------
cfg <- est$coorti[[arg$coorte]]
sink(f_testo, split = TRUE)
cat("=====================================================================\n")
cat("ANALISI:   ", ANALISI, "\n")
cat(sprintf("Dataset:    %s (%s)\n", est$descrizione, est$file_excel))
cat(sprintf("Coorte:     %s, %d pazienti, %d eventi, esito %s (file %s)\n",
            arg$coorte, nrow(dat), sum(dat$evento), cfg$esito, attr(dat, "file")))
cat("Tempo:     ", NOMI_TEMPO[arg$tempo], sprintf("(colonna %s)\n", arg$tempo))
cat(sprintf("Metodo:     LASSO-Cox (glmnet %s, Breslow), %d sottocampioni da %d pazienti, soglia %.1f\n",
            packageVersion("glmnet"), nrow(sub), ncol(sub), SOGLIA))
cat(sprintf("Lambda di riferimento (la piu' forte con almeno 4 esami stabili): %.4f\n", lambda_rif))
cat(sprintf("Data dell'esecuzione: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
cat("=====================================================================\n\n")
print(tab[, c("posto", "esame", "frequenza_lambda_rif", "sopra_soglia", "lambda_stabile",
              "frequenza_massima", "lambda_frequenza_massima")], row.names = FALSE)
cat("\nFile scritti:\n ", f_freq, "\n ", f_percorso, "\n ", f_testo, "\n")
sink()
