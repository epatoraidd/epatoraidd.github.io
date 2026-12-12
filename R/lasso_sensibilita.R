# =====================================================================================
# Sensibilita' della selezione LASSO-Cox alle scelte preliminari (regola "almeno_k" dell'analisi
# del 25/11/2026). Si cambia una scelta alla volta e si guarda quali esami sono selezionati.
#
# Uso (dalla cartella principale del repository):
#   Rscript R/lasso_sensibilita.R 2026-11-25 coorte=coorte355
# Scrive (solo aggregati): results/<dataset>/lasso/<coorte>_sensibilita_almeno-k.csv
# =====================================================================================

source("R/funzioni/comuni.R")
suppressPackageStartupMessages(library(survival))

arg <- leggi_argomenti(list(dataset = "2026-11-25", coorte = "coorte355"))
est <- leggi_dataset(arg$dataset)
dat <- leggi_coorte(est, arg$coorte)
sub_file <- function(B) as.matrix(read.csv(file.path("data", est$id, est$coorti[[arg$coorte]]$sottocampioni[[as.character(B)]])))
SUB <- list(`1000` = sub_file(1000))

# Matrice con preprocessing modificabile
matrice <- function(d, log_asimm = TRUE, pulisci = TRUE) {
  if (pulisci) d <- pulisci_implausibili(d)
  sapply(ESAMI, function(v) {
    x <- d[[v]]
    if (log_asimm && abs(asimmetria(x)) > 1 && min(x, na.rm = TRUE) > 0) x <- log(x)
    x[is.na(x)] <- median(x, na.rm = TRUE)
    (x - mean(x)) / sd(x)
  })
}
esegui <- function(nome, scelta, X = matrice(dat), tempo = dat$tempo_date_anni, B = 1000,
                   soglia = 0.6, min_esami = 4, regola = "almeno_k") {
  st <- stability_lasso(X, tempo, dat$evento, SUB[[as.character(B)]], soglia = soglia,
                        regola = regola, min_esami = min_esami)
  f <- sort(st$frequenza_regione, decreasing = TRUE)
  data.frame(gruppo = nome, scelta = scelta, n_selezionati = length(st$selezionati),
             selezionati = paste(names(f)[f >= soglia], collapse = ","),
             quattro_esami = setequal(st$selezionati, c("plt", "ggt", "gb", "gammaglobuline")),
             lambda = signif(st$lambda_confine, 3),
             esami_medi = round(st$q[which(st$lambda == st$lambda_confine)], 2),
             frequenze = paste(sprintf("%s %.3f", names(f)[1:6], f[1:6]), collapse = "; "))
}

r <- list(esegui("riferimento", "analisi del 25/11/2026 (B 1000, soglia 0.6, almeno 4, log, limiti, tempo dalle date)"))
for (s in c(0.5, 0.55, 0.65, 0.7, 0.8)) r[[length(r) + 1]] <- esegui("soglia di frequenza", sprintf("soglia %.2f", s), soglia = s)
for (k in c(2, 3, 5, 6)) r[[length(r) + 1]] <- esegui("numero minimo di esami", sprintf("almeno %d esami", k), min_esami = k)
r[[length(r) + 1]] <- esegui("preprocessing", "senza logaritmo per le variabili asimmetriche", X = matrice(dat, log_asimm = FALSE))
r[[length(r) + 1]] <- esegui("preprocessing", "senza limiti di plausibilita'", X = matrice(dat, pulisci = FALSE))
r[[length(r) + 1]] <- esegui("tempo", "Anni di Osservazione, ultima visita (tempo immortale)", tempo = dat$oss_ultima_visita)
r[[length(r) + 1]] <- esegui("tempo", "Anni di Osservazione, prima visita (tempo immortale)", tempo = dat$oss_prima_visita)
r[[length(r) + 1]] <- esegui("regola", "Meinshausen-Buhlmann, al massimo 1 falso positivo", regola = "mb")
tab <- cbind(analisi = sprintf("%s_%s_sensibilita-almeno-k", est$id, arg$coorte), do.call(rbind, r))

out <- file.path(cartella_risultati(est, "lasso"), sprintf("%s_sensibilita_almeno-k.csv", arg$coorte))
write.csv(tab, out, row.names = FALSE)
options(width = 250)
print(tab[, c("gruppo", "scelta", "n_selezionati", "selezionati", "quattro_esami", "lambda", "esami_medi")], row.names = FALSE)
cat("\nFile scritto:", out, "\n")
