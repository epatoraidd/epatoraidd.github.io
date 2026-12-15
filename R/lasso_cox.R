# =====================================================================================
# LASSO-Cox con stability selection, per un qualsiasi dataset e coorte.
#
# Uso (dalla cartella principale del repository):
#   Rscript R/lasso_cox.R 2026-11-25 coorte=coorte355 B=1000 tempo=tempo_date_anni
# In RStudio/Positron: modificare i default qui sotto e fare source("R/lasso_cox.R").
#
# Legge:   sorgenti/<dataset>.yml
#          data/<dataset>/<file della coorte>, data/<dataset>/<file dei sottocampioni>
# Scrive:  results/<dataset>/lasso/<coorte>_<tempo>_B<B>_{frequenze_25_esami.csv,
#          percorso_frequenze.csv, riepilogo.txt}
#
# I sottocampioni (meta' dei pazienti ciascuno, indici da 1) sono generati in Python con
# numpy.random.default_rng(42): leggendoli, R usa esattamente le stesse meta' di pazienti di Python.
# tempo: tempo_date_anni (da usare) oppure oss_ultima_visita / oss_prima_visita ("Anni di
# Osservazione", con tempo immortale: solo per riprodurre l'analisi preliminare).
# Regola di selezione (vedi stability_lasso() in R/funzioni/comuni.R):
#   regola=mb        (default) Meinshausen e Buhlmann: soglia 0.6, al massimo pfer = 1 falso positivo atteso
#   regola=almeno_k  analisi preliminare del 25/11/2026: penalita' piu' forte con almeno min_esami (4) esami
#                    con frequenza >= soglia; file con il suffisso _almeno<min_esami>
# Richiede: survival, glmnet, yaml
# =====================================================================================

source("R/funzioni/comuni.R")

arg <- leggi_argomenti(list(dataset = "2026-11-25", coorte = "coorte355", B = 1000,
                            tempo = "tempo_date_anni", soglia = 0.6, pfer = 1,
                            regola = "mb", min_esami = 4, max_esami = 0))
if (!arg$regola %in% c("mb", "almeno_k")) stop("regola non valida: ", arg$regola)
SUFFISSO <- if (arg$regola == "almeno_k") sprintf("_almeno%d", arg$min_esami) else ""
# max_esami > 0: al massimo max_esami esami, i primi per frequenza (file con il suffisso _primi<max_esami>)
if (arg$regola == "almeno_k" && arg$max_esami > 0) SUFFISSO <- sprintf("%s_primi%d", SUFFISSO, arg$max_esami)
MAX_ESAMI <- if (arg$max_esami > 0) arg$max_esami else Inf
NOMI_TEMPO <- c(tempo_date_anni   = "tempo dalle date (corretto)",
                oss_ultima_visita = "Anni di Osservazione, ultima visita",
                oss_prima_visita  = "Anni di Osservazione, prima visita")
SIGLA_TEMPO <- c(tempo_date_anni = "tempo-date", oss_ultima_visita = "anni-oss-ultima",
                 oss_prima_visita = "anni-oss-prima")
if (!arg$tempo %in% names(SIGLA_TEMPO)) stop("tempo non valido: ", arg$tempo)

est <- leggi_dataset(arg$dataset)
dat <- leggi_coorte(est, arg$coorte)
f_sub <- est$coorti[[arg$coorte]]$sottocampioni[[as.character(arg$B)]]
if (is.null(f_sub)) stop("Nessun file di sottocampioni con B = ", arg$B, " per ", arg$coorte)
f_sub <- file.path("data", est$id, f_sub)
sub <- as.matrix(read.csv(f_sub))

ANALISI  <- sprintf("%s_%s_%s_B%d%s", est$id, arg$coorte, SIGLA_TEMPO[arg$tempo], arg$B, SUFFISSO)
dir_out  <- cartella_risultati(est, "lasso")
radice   <- file.path(dir_out, sprintf("%s_%s_B%d%s", arg$coorte, SIGLA_TEMPO[arg$tempo], arg$B, SUFFISSO))
f_freq     <- paste0(radice, "_frequenze_25_esami.csv")
f_percorso <- paste0(radice, "_percorso_frequenze.csv")
f_testo    <- paste0(radice, "_riepilogo.txt")

suppressPackageStartupMessages({library(survival); library(glmnet)})

# ---- 1-2. preprocessing --------------------------------------------------------------------
X <- matrice_standardizzata(pulisci_implausibili(dat))
SOGLIA <- arg$soglia

# ---- 3. stability selection: LASSO-Cox (alpha = 1, Breslow) su 40 penalita' --------------
st  <- stability_lasso(X, dat[[arg$tempo]], dat$evento, sub, soglia = SOGLIA, pfer = arg$pfer,
                       regola = arg$regola, min_esami = arg$min_esami, max_esami = MAX_ESAMI)
freq <- st$freq; lam <- st$lambda

# ---- 4. tabella per tutti i 25 esami -------------------------------------------------------
# frequenza_regione  : frequenza massima nella regione delle penalita' (al massimo pfer falsi positivi attesi)
# selezionato        : "si" se frequenza_regione >= soglia
# lambda_stabile     : la penalita' piu' forte alla quale l'esame ha frequenza >= soglia (tutto il percorso); NA se mai
# frequenza_massima  : la frequenza piu' alta lungo tutto il percorso, con la sua lambda
lambda_stabile <- apply(freq, 1, function(r) if (any(r >= SOGLIA)) lam[which(r >= SOGLIA)[1]] else NA)
tab <- data.frame(analisi = ANALISI, esame = ESAMI,
                  frequenza_regione = round(st$frequenza_regione[ESAMI], 3),
                  selezionato = ifelse(ESAMI %in% st$selezionati, "si", ""),
                  lambda_stabile = signif(lambda_stabile[ESAMI], 4),
                  frequenza_massima = round(apply(freq, 1, max)[ESAMI], 3),
                  lambda_frequenza_massima = signif(lam[apply(freq, 1, which.max)][match(ESAMI, rownames(freq))], 4),
                  lambda_confine = signif(st$lambda_confine, 4), q_max = round(st$q_max, 3),
                  pfer = arg$pfer, soglia = SOGLIA, regola = arg$regola, min_esami = arg$min_esami,
                  row.names = NULL)
tab <- tab[order(-tab$frequenza_regione, -tab$frequenza_massima), ]
tab <- cbind(posto = seq_len(nrow(tab)), tab)
write.csv(tab, f_freq, row.names = FALSE)
percorso <- data.frame(analisi = ANALISI, esame = c(ESAMI, "esami_medi"),
                       rbind(round(freq[ESAMI, ], 3), round(st$q, 3)), row.names = NULL)
names(percorso)[-(1:2)] <- sprintf("lambda_%.5f", lam)
write.csv(percorso, f_percorso, row.names = FALSE)

# ---- 5. riepilogo a schermo e in un file di testo ------------------------------------------
cfg <- est$coorti[[arg$coorte]]
sink(f_testo, split = TRUE)
cat("=====================================================================\n")
cat("ANALISI:   ", ANALISI, "\n")
cat(sprintf("Dataset:    %s (%s)\n", est$descrizione, est$file_excel))
cat(sprintf("Coorte:     %s, %d pazienti, %d eventi, outcome %s (file %s)\n",
            arg$coorte, nrow(dat), sum(dat$evento), cfg$outcome, attr(dat, "file")))
cat("Tempo:     ", NOMI_TEMPO[arg$tempo], sprintf("(colonna %s)\n", arg$tempo))
cat(sprintf("Metodo:     LASSO-Cox (glmnet %s, Breslow), %d sottocampioni da %d pazienti, soglia %.1f\n",
            packageVersion("glmnet"), nrow(sub), ncol(sub), SOGLIA))
if (arg$regola == "mb") {
  cat(sprintf("Regola: soglia %.2f, al massimo %g falsi positivi attesi -> q_max = %.2f esami medi; regione fino a lambda = %.4f\n",
              SOGLIA, arg$pfer, st$q_max, st$lambda_confine))
} else {
  cat(sprintf("Regola: penalita' piu' forte con almeno %d esami con frequenza >= %.2f -> lambda di riferimento %.4f (esami medi per sottocampione: %.2f)\n",
              arg$min_esami, SOGLIA, st$lambda_confine, st$q[which(st$lambda == st$lambda_confine)]))
}
cat("Esami selezionati:", paste(st$selezionati, collapse = ", "), "\n")
cat(sprintf("Data dell'esecuzione: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
cat("=====================================================================\n\n")
print(tab[, c("posto", "esame", "frequenza_regione", "selezionato", "lambda_stabile",
              "frequenza_massima", "lambda_frequenza_massima")], row.names = FALSE)
cat("\nFile scritti:\n ", f_freq, "\n ", f_percorso, "\n ", f_testo, "\n")
sink()
