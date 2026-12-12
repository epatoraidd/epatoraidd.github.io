# =====================================================================================
# Descrittiva di una coorte al baseline: i 25 esami del LASSO e il follow-up, su tutta la
# coorte (validi, mancanti, media ± DS, mediana [Q1-Q3], intervallo, asimmetria) e per outcome (con evento / senza evento). Nessun p-value: tabella descrittiva.
# Valori implausibili -> mancanti (stessi limiti del LASSO). Riassunto scelto sull'intera
# coorte: media ± DS se |asimmetria| <= 1, altrimenti mediana [Q1-Q3].
#
# Uso (dalla cartella principale del repository):
#   Rscript R/descrittiva_coorte.R 2026-11-25 coorte=coorte355
# Scrive (solo risultati aggregati):
#   results/<dataset>/descrittiva/<coorte>_esami_25_per-outcome.csv
# =====================================================================================

source("R/funzioni/comuni.R")

arg <- leggi_argomenti(list(dataset = "2026-11-25", coorte = "coorte355"))
est <- leggi_dataset(arg$dataset)
dat <- pulisci_implausibili(leggi_coorte(est, arg$coorte))
ANALISI <- sprintf("%s_%s_descrittiva-baseline", est$id, arg$coorte)

UNITA <- c(plt = "x10^3/uL", gr = "x10^6/uL", gb = "x10^3/uL", neutrofili = "%", linfociti = "%",
           hb = "g/dL", mcv = "fL", proteine_totali = "g/dL", albumina = "g/dL", gammaglobuline = "g/dL",
           inr = "", pt = "%", bilirubina = "mg/dL", creatinina = "mg/dL", sodio = "mmol/L",
           potassio = "mmol/L", glicemia = "mg/dL", colesterolo_tot = "mg/dL", hdl = "mg/dL",
           ldl = "mg/dL", trigliceridi = "mg/dL", ast = "U/L", alt = "U/L", ggt = "U/L", alp = "U/L")
SCALA <- c(plt = 1e3, gr = 1e6, gb = 1e3)

asimm <- function(x) { n <- length(x); m <- mean(x); s <- sd(x)   # G1 corretto, come JASP
  n / ((n - 1) * (n - 2)) * sum(((x - m) / s)^3) }
dec <- function(x) { m <- abs(median(x, na.rm = TRUE)); if (m >= 100) 0 else if (m >= 10) 1 else 2 }
f <- function(x, k) formatC(x, format = "f", digits = k)
riassunto <- function(x, param, k) {
  x <- x[!is.na(x)]
  if (param) paste0(f(mean(x), k), " ± ", f(sd(x), k))
  else { q <- quantile(x, c(.5, .25, .75), names = FALSE); paste0(f(q[1], k), " [", f(q[2], k), "–", f(q[3], k), "]") }
}

gruppi <- list(tutti = rep(TRUE, nrow(dat)), evento = dat$evento == 1, senza_evento = dat$evento == 0)

righe <- lapply(c("tempo_date_anni", ESAMI), function(v) {
  x <- dat[[v]]
  if (v %in% names(SCALA)) x <- x / SCALA[[v]]
  xv <- x[!is.na(x)]; k <- dec(xv); sk <- asimm(xv); param <- abs(sk) <= 1
  data.frame(analisi = ANALISI, variabile = v,
             unita = if (v == "tempo_date_anni") "anni" else UNITA[[v]],
             validi = length(xv), mancanti = sum(is.na(x)), media = mean(xv), ds = sd(xv),
             mediana = median(xv), q1 = quantile(xv, .25, names = FALSE), q3 = quantile(xv, .75, names = FALSE),
             minimo = min(xv), massimo = max(xv), decimali = k, asimmetria = sk, parametrica = param,
             tutti = riassunto(x[gruppi$tutti], param, k),
             evento = riassunto(x[gruppi$evento], param, k),
             senza_evento = riassunto(x[gruppi$senza_evento], param, k),
             n_tutti = sum(gruppi$tutti), n_evento = sum(gruppi$evento),
             n_senza_evento = sum(gruppi$senza_evento), row.names = NULL)
})
tab <- do.call(rbind, righe)

cat(sprintf("\n==== Dataset %s, %s: descrittiva al baseline (%d pazienti, %d eventi) ====\n",
            est$id, arg$coorte, nrow(dat), sum(dat$evento)))
options(width = 200)
print(tab[, c("variabile", "unita", "mancanti", "tutti", "evento", "senza_evento")], row.names = FALSE)

out <- file.path(cartella_risultati(est, "descrittiva"), sprintf("%s_esami_25_per-outcome.csv", arg$coorte))
write.csv(tab, out, row.names = FALSE)
cat("\nFile scritto:", out, "\n")
