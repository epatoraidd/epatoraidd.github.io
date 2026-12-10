# =====================================================================================
# Funzioni per le pagine del sito: leggono SOLO results/ (risultati aggregati).
# =====================================================================================
suppressPackageStartupMessages({library(knitr); library(ggplot2)})

NOMI_ESAMI <- c(
  plt = "Piastrine", gr = "Globuli rossi", gb = "Globuli bianchi", neutrofili = "Neutrofili",
  linfociti = "Linfociti", hb = "Emoglobina", mcv = "MCV", proteine_totali = "Proteine totali",
  albumina = "Albumina", gammaglobuline = "Gammaglobuline", inr = "INR", pt = "PT",
  bilirubina = "Bilirubina", creatinina = "Creatinina", azotemia = "Azotemia", sodio = "Sodio", potassio = "Potassio",
  glicemia = "Glicemia", hba1c = "HbA1c", colesterolo_tot = "Colesterolo totale", hdl = "HDL", ldl = "LDL",
  trigliceridi = "Trigliceridi", ast = "AST", alt = "ALT", ggt = "GGT", alp = "ALP")
nome_esame <- function(x) unname(ifelse(x %in% names(NOMI_ESAMI), NOMI_ESAMI[x], x))

# ---- selezione LASSO ------------------------------------------------------------------
file_lasso <- function(estrazione, coorte, B, tipo, tempo = "tempo-date")
  file.path("results", estrazione, "lasso",
            sprintf("%s_%s_B%d_%s.csv", coorte, tempo, B, tipo))

leggi_lasso <- function(estrazione, coorte, B, tipo, tempo = "tempo-date")
  read.csv(file_lasso(estrazione, coorte, B, tipo, tempo), check.names = FALSE,
           stringsAsFactors = FALSE)

# Tabella di confronto delle frequenze per due valori di B (il primo e' il principale)
tabella_lasso <- function(estrazione, coorte, B = c(1000, 200), soglia = 0.6, tempo = "tempo-date") {
  f1 <- leggi_lasso(estrazione, coorte, B[1], "frequenze_25_esami", tempo)
  f2 <- leggi_lasso(estrazione, coorte, B[2], "frequenze_25_esami", tempo)
  t <- merge(f1[, c("esame", "frequenza_lambda_rif", "lambda_stabile", "frequenza_massima")],
             f2[, c("esame", "frequenza_lambda_rif")], by = "esame", suffixes = c("_1", "_2"))
  t <- t[order(-t$frequenza_lambda_rif_1, -t$frequenza_lambda_rif_2), ]
  sopra <- t$frequenza_lambda_rif_1 >= soglia
  out <- data.frame(
    Posto = seq_len(nrow(t)),
    Esame = ifelse(sopra, paste0("**", nome_esame(t$esame), "**"), nome_esame(t$esame)),
    a = sprintf("%.3f", t$frequenza_lambda_rif_1),
    b = sprintf("%.3f", t$frequenza_lambda_rif_2),
    c = signif(t$lambda_stabile, 3),
    d = sprintf("%.3f", t$frequenza_massima))
  names(out)[3:6] <- c(sprintf("Frequenza (B = %d)", B[1]), sprintf("Frequenza (B = %d)", B[2]),
                       sprintf("Lambda stabile (B = %d)", B[1]),
                       sprintf("Frequenza massima (B = %d)", B[1]))
  kable(out, row.names = FALSE, align = "rlrrrr")
}

# Percorso di stabilita': frequenza in funzione della penalita', con i primi n esami in colore
grafico_percorso <- function(estrazione, coorte, B = 1000, soglia = 0.6, n = 5, tempo = "tempo-date") {
  fr <- leggi_lasso(estrazione, coorte, B, "frequenze_25_esami", tempo)
  p  <- leggi_lasso(estrazione, coorte, B, "percorso_frequenze", tempo)
  col_l <- grep("^lambda_", names(p), value = TRUE)
  d <- data.frame(esame = rep(p$esame, times = length(col_l)),
                  lambda = rep(as.numeric(sub("^lambda_", "", col_l)), each = nrow(p)),
                  frequenza = unlist(p[, col_l], use.names = FALSE))
  primi <- head(fr$esame[order(-fr$frequenza_lambda_rif)], n)
  d$gruppo <- factor(ifelse(d$esame %in% primi, nome_esame(d$esame), "Altri esami"),
                     levels = c(nome_esame(primi), "Altri esami"))
  colori <- setNames(c(c("#1b6ca8", "#d1495b", "#2a9d8f", "#e9a03b", "#7b5ea7",
                         "#5c8001", "#b5651d")[seq_len(n)], "grey75"), levels(d$gruppo))
  ggplot(d, aes(lambda, frequenza, group = esame, colour = gruppo)) +
    geom_line(data = subset(d, gruppo == "Altri esami"), linewidth = 0.4) +
    geom_line(data = subset(d, gruppo != "Altri esami"), linewidth = 0.9) +
    geom_hline(yintercept = soglia, linetype = "dashed", colour = "grey40") +
    geom_vline(xintercept = unique(fr$lambda_rif), linetype = "dashed", colour = "grey40") +
    scale_x_continuous(trans = scales::compose_trans("log10", "reverse")) +
    scale_colour_manual(values = colori, breaks = levels(d$gruppo), name = NULL) +
    labs(x = "Penalità lambda", y = "Frequenza di selezione") +
    theme_minimal(base_size = 12)
}

# ---- descrittiva degli esami (R/descrittiva_esami.R) --------------------------------
GRUPPI_ESAMI <- list("Emocromo" = c("plt", "gr", "hb", "mcv", "gb", "neutrofili", "linfociti"),
                     "Sintesi epatica e proteine" = c("albumina", "proteine_totali", "gammaglobuline", "inr", "pt", "bilirubina"),
                     "Enzimi epatici" = c("ast", "alt", "ggt", "alp"),
                     "Funzione renale ed elettroliti" = c("creatinina", "azotemia", "sodio", "potassio"),
                     "Metabolismo" = c("glicemia", "hba1c", "colesterolo_tot", "hdl", "ldl", "trigliceridi"))

leggi_descrittiva <- function(estrazione, variante = "pulita")
  read.csv(file.path("results", estrazione, "descrittiva",
                     sprintf("esami_27_tutte-le-visite_%s.csv", variante)), stringsAsFactors = FALSE)

# Tabella come in JASP, con in grassetto il riassunto scelto (media ± DS se |asimmetria| <= 1)
tabella_descrittiva <- function(estrazione, variante = "pulita") {
  t <- leggi_descrittiva(estrazione, variante)
  f <- function(x, k) mapply(function(a, b) formatC(a, format = "f", digits = b), x, k)
  righe <- lapply(names(GRUPPI_ESAMI), function(g) {
    r <- t[match(GRUPPI_ESAMI[[g]], t$variabile), ]
    k <- r$decimali; tot <- r$validi + r$mancanti
    ms <- paste0(f(r$media, k), " ± ", f(r$ds, k))
    mq <- paste0(f(r$mediana, k), " [", f(r$q1, k), "–", f(r$q3, k), "]")
    ms <- ifelse(r$parametrica, paste0("**", ms, "**"), ms)
    mq <- ifelse(r$parametrica, mq, paste0("**", mq, "**"))
    rbind(data.frame(Esame = paste0("*", g, "*"), Unità = "", Validi = "", Mancanti = "",
                     a = "", b = "", Intervallo = "", Asimmetria = "", c = ""),
          data.frame(Esame = paste0(nome_esame(r$variabile), ifelse(r$nel_lasso, "", " †")),
                     Unità = gsub("uL", "µL", gsub("x10\\^(\\d)", "×10^\\1^", r$unita)),
                     Validi = r$validi,
                     Mancanti = sprintf("%d (%.1f%%)", r$mancanti, 100 * r$mancanti / tot),
                     a = ms, b = mq,
                     Intervallo = paste0(f(r$min, k), "–", f(r$max, k)),
                     Asimmetria = f(r$asimmetria, 2),
                     c = ifelse(r$shapiro_p < 0.001, "< 0.001", sprintf("%.3f", r$shapiro_p))))
  })
  out <- do.call(rbind, righe)
  names(out)[names(out) %in% c("a", "b", "c")] <- c("Media ± DS", "Mediana [Q1–Q3]", "Shapiro-Wilk p")
  kable(out, row.names = FALSE, align = "llrrrrrrr")
}

# La stessa tabella in un file Word (pagina orizzontale), con pandoc di Quarto.
# Si chiama da R/descrittiva_esami.R; il file va in results/ accanto al CSV.
word_descrittiva <- function(estrazione, variante = "pulita") {
  t <- leggi_descrittiva(estrazione, variante)
  radice <- file.path("results", estrazione, "descrittiva",
                      sprintf("esami_27_tutte-le-visite_%s", variante))
  md <- c(sprintf("**Esami ematochimici su tutte le visite (%d) dell'estrazione %s**", t$validi[1] + t$mancanti[1], estrazione),
          "", as.character(tabella_descrittiva(estrazione, variante)), "",
          paste0("In grassetto il riassunto da riportare: media ± DS se |asimmetria| ≤ 1, altrimenti mediana [Q1–Q3]. ",
                 if (variante == "pulita") "Valori fuori dai limiti di plausibilità trattati come mancanti. " else "",
                 "† Esame non incluso nella selezione LASSO-Cox."))
  f_md <- tempfile(fileext = ".md"); writeLines(md, f_md, useBytes = TRUE)
  esito <- system2("quarto", c("pandoc", f_md, "-o", paste0(radice, ".docx"),
                               "--reference-doc=_includes/word_orizzontale.docx"))
  if (esito != 0) stop("pandoc non e' riuscito a scrivere ", radice, ".docx")
  paste0(radice, ".docx")
}
