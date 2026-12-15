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
# suffisso: "" per la regola di Meinshausen e Buhlmann, "_almeno4" per la regola dei 4 esami
file_lasso <- function(dataset, coorte, B, tipo, tempo = "tempo-date", suffisso = "")
  file.path("results", dataset, "lasso",
            sprintf("%s_%s_B%d%s_%s.csv", coorte, tempo, B, suffisso, tipo))

leggi_lasso <- function(dataset, coorte, B, tipo, tempo = "tempo-date", suffisso = "")
  read.csv(file_lasso(dataset, coorte, B, tipo, tempo, suffisso), check.names = FALSE,
           stringsAsFactors = FALSE)

# Tabella di confronto delle frequenze per due valori di B (il primo e' il principale)
tabella_lasso <- function(dataset, coorte, B = 1000, tempo = "tempo-date", suffisso = "") {
  t <- leggi_lasso(dataset, coorte, B, "frequenze_25_esami", tempo, suffisso)
  etichetta <- if (suffisso == "") "Frequenza nella regione" else "Frequenza alla λ di riferimento"
  t <- t[order(-t$frequenza_regione, -ifelse(is.na(t$lambda_stabile), 0, t$lambda_stabile)), ]
  sopra <- t$selezionato == "si"
  out <- data.frame(
    Posto = seq_len(nrow(t)),
    Esame = ifelse(sopra, paste0("**", nome_esame(t$esame), "**"), nome_esame(t$esame)),
    a = sprintf("%.3f", t$frequenza_regione),
    b = ifelse(is.na(t$lambda_stabile), "–", as.character(signif(t$lambda_stabile, 3))))
  names(out)[3:4] <- c(etichetta, "Lambda stabile")
  out
}

# Parametri della regola di selezione (dal file delle frequenze)
regola_lasso <- function(dataset, coorte, B = 1000, tempo = "tempo-date", suffisso = "") {
  f <- leggi_lasso(dataset, coorte, B, "frequenze_25_esami", tempo, suffisso)
  list(soglia = f$soglia[1], pfer = f$pfer[1], q_max = f$q_max[1], lambda_confine = f$lambda_confine[1],
       selezionati = f$esame[f$selezionato == "si"])
}

# Percorso di stabilita': frequenza in funzione della penalita', con i primi n esami in colore
# area = TRUE: colora la regione delle penalita' (regola MB); con la regola dei 4 esami solo la linea
# verticale alla lambda di riferimento
grafico_percorso <- function(dataset, coorte, B = 1000, soglia = 0.6, n = 5, tempo = "tempo-date",
                             suffisso = "", area = suffisso == "") {
  fr <- leggi_lasso(dataset, coorte, B, "frequenze_25_esami", tempo, suffisso)
  p  <- leggi_lasso(dataset, coorte, B, "percorso_frequenze", tempo, suffisso)
  p  <- p[p$esame != "esami_medi", ]
  col_l <- grep("^lambda_", names(p), value = TRUE)
  d <- data.frame(esame = rep(p$esame, times = length(col_l)),
                  lambda = rep(as.numeric(sub("^lambda_", "", col_l)), each = nrow(p)),
                  frequenza = unlist(p[, col_l], use.names = FALSE))
  primi <- head(fr$esame[order(-fr$frequenza_regione, -fr$frequenza_massima)], n)
  d$gruppo <- factor(ifelse(d$esame %in% primi, nome_esame(d$esame), "Altri esami"),
                     levels = c(nome_esame(primi), "Altri esami"))
  colori <- setNames(c(c("#1b6ca8", "#d1495b", "#2a9d8f", "#e9a03b", "#7b5ea7",
                         "#5c8001", "#b5651d")[seq_len(n)], "grey75"), levels(d$gruppo))
  ggplot(d, aes(lambda, frequenza, group = esame, colour = gruppo)) +
    geom_line(data = subset(d, gruppo == "Altri esami"), linewidth = 0.4) +
    geom_line(data = subset(d, gruppo != "Altri esami"), linewidth = 0.9) +
    geom_hline(yintercept = soglia, linetype = "dashed", colour = "grey40") +
    (if (area) annotate("rect", xmin = unique(fr$lambda_confine), xmax = Inf, ymin = -Inf, ymax = Inf,
                        fill = "#6A1424", alpha = 0.07)) +
    geom_vline(xintercept = unique(fr$lambda_confine), linetype = "dashed", colour = "grey40") +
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

leggi_descrittiva <- function(dataset, variante = "pulita")
  read.csv(file.path("results", dataset, "descrittiva",
                     sprintf("esami_27_tutte-le-visite_%s.csv", variante)), stringsAsFactors = FALSE)

# Tabella come in JASP, con in grassetto il riassunto scelto (media ± DS se |asimmetria| <= 1)
tabella_descrittiva <- function(dataset, variante = "pulita") {
  t <- leggi_descrittiva(dataset, variante)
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
  out
}

# La stessa tabella in un file Word (pagina orizzontale), con pandoc di Quarto.
# Si chiama da R/descrittiva_esami.R; il file va in results/ accanto al CSV.
word_descrittiva <- function(dataset, variante = "pulita") {
  t <- leggi_descrittiva(dataset, variante)
  radice <- file.path("results", dataset, "descrittiva",
                      sprintf("esami_27_tutte-le-visite_%s", variante))
  md <- c(sprintf("**Esami ematochimici su tutte le visite (%d) del dataset %s**", t$validi[1] + t$mancanti[1], dataset),
          "", as.character(kable(tabella_descrittiva(dataset, variante), row.names = FALSE, align = "llrrrrrrr")), "",
          paste0("In grassetto il riassunto da riportare: media ± DS se |asimmetria| ≤ 1, altrimenti mediana [Q1–Q3]. ",
                 if (variante == "pulita") "Valori fuori dai limiti di plausibilità trattati come mancanti. " else "",
                 "† Esame non incluso nella selezione LASSO-Cox."))
  f_md <- tempfile(fileext = ".md"); writeLines(md, f_md, useBytes = TRUE)
  codice <- system2("quarto", c("pandoc", f_md, "-o", paste0(radice, ".docx"),
                               "--reference-doc=_includes/word_orizzontale.docx"))
  if (codice != 0) stop("pandoc non e' riuscito a scrivere ", radice, ".docx")
  paste0(radice, ".docx")
}

# =====================================================================================
# Tabelle con link per scaricarle in Word e LaTeX
# =====================================================================================
# tabella(df, file, didascalia): mostra la tabella nella pagina e, sotto, i link "Word" e "LaTeX".
#   file: percorso senza estensione, sotto results/ (es. results/2026-11-25/tabelle/coorte355-varici_lasso).
#   scrivi = FALSE: non riscrive i file (per tabelle gia' prodotte dagli script, es. la versione per il paper).
# Le celle possono usare il markdown del sito: **grassetto**, *corsivo*, apice ^3^.
# Riga di gruppo: solo la prima cella piena (diventa \multicolumn in LaTeX).
# I link sono relativi a pagine che stanno a un livello di profondita' (sorgenti/, elaborazioni/).
tabella <- function(df, file, didascalia, align = NULL, scrivi = TRUE, nota = NULL, livello = "../") {
  if (is.null(align)) align <- paste0("l", strrep("r", ncol(df) - 1))
  md <- as.character(kable(df, row.names = FALSE, align = strsplit(align, "")[[1]]))
  if (scrivi) {
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    scrivi_word(md, paste0(file, ".docx"), didascalia, nota)
    writeLines(tabella_latex(df, align, didascalia, nota), paste0(file, ".tex"), useBytes = TRUE)
  }
  link <- sprintf(paste0('<div class="scarica">Scarica la tabella: ',
                         '<a href="%1$s%2$s.docx" download>Word</a> · ',
                         '<a href="%1$s%2$s.tex" download>LaTeX</a></div>'), livello, file)
  knitr::asis_output(paste(c("", sprintf("**%s**", didascalia), "", md, "",
                             if (!is.null(nota)) c(sprintf('<div class="nota-tabella">%s</div>', nota), ""),
                             link, ""), collapse = "\n"))
}

scrivi_word <- function(md, out, didascalia, nota = NULL) {
  f_md <- tempfile(fileext = ".md")
  writeLines(c(sprintf("**%s**", didascalia), "", md, "", if (!is.null(nota)) nota), f_md, useBytes = TRUE)
  codice <- system2("quarto", c("pandoc", f_md, "-o", out, "--reference-doc=_includes/word_orizzontale.docx"))
  if (codice != 0) stop("pandoc non e' riuscito a scrivere ", out)
}

# Markdown del sito -> LaTeX (una cella)
md_latex <- function(x) {
  x <- as.character(x); x[is.na(x)] <- ""
  x <- gsub("\\[([^]]*)\\]\\([^)]*\\)", "\\1", x)              # link: resta il testo
  x <- gsub("\\^([^^ ]+)\\^", "@@SUP{\\1}@@", x)                  # apici: ^3^
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  x <- gsub("([&%$#_{}])", "\\\\\\1", x)
  x <- gsub("@@SUP\\\\\\{([^}]*)\\\\\\}@@", "$^{\\1}$", x)
  x <- gsub("\\*\\*([^*]+)\\*\\*", "\\\\textbf{\\1}", x)
  x <- gsub("\\*([^*]+)\\*", "\\\\textit{\\1}", x)
  sost <- c("±" = "$\\pm$", "–" = "--", "≤" = "$\\leq$", "≥" = "$\\geq$", "µ" = "\\textmu{}",
            "×" = "$\\times$", "†" = "\\dag{}", "<" = "$<$", ">" = "$>$", "→" = "$\\rightarrow$")
  for (k in names(sost)) x <- gsub(k, sost[[k]], x, fixed = TRUE)
  x
}

tabella_latex <- function(df, align, didascalia, nota = NULL) {
  n <- ncol(df)
  righe <- apply(df, 1, function(r) {
    r <- md_latex(r)
    if (n > 1 && r[1] != "" && all(r[-1] == "")) sprintf("\\addlinespace[3pt]\n\\multicolumn{%d}{l}{%s} \\\\", n, r[1])
    else paste0(paste(r, collapse = " & "), " \\\\")
  })
  c("% Richiede \\usepackage{booktabs}", "\\begin{table}[htbp]", "\\centering", "\\small",
    sprintf("\\caption{%s}", md_latex(didascalia)),
    sprintf("\\begin{tabular}{%s}", align), "\\toprule",
    paste0(paste(md_latex(names(df)), collapse = " & "), " \\\\"), "\\midrule",
    righe, "\\bottomrule", "\\end{tabular}",
    if (!is.null(nota)) c("\\par\\smallskip", sprintf("\\parbox{\\linewidth}{\\footnotesize %s}", md_latex(nota))),
    "\\end{table}")
}

# =====================================================================================
# Pagine delle elaborazioni
# =====================================================================================
# Striscia della pipeline in cima alla pagina: ogni passaggio porta alla sua sezione
pipeline <- function(passi = c("Dataset" = "#descrizione", "Selezione della coorte" = "#selezione",
                               "Descrittiva della coorte" = "#descrittiva",
                               "Selezione delle feature" = "#feature", "Modello" = "#modello",
                               "Risultati" = "#risultati"), fatti = rep(TRUE, length(passi))) {
  el <- sprintf('<a class="passo%s" href="%s"><span class="num">%d</span>%s</a>',
                ifelse(fatti, "", " da-fare"), passi, seq_along(passi), names(passi))
  knitr::asis_output(paste0('<div class="pipeline">', paste(el, collapse = '<span class="freccia">→</span>'), '</div>'))
}

# Passaggi di selezione della coorte, da sorgenti/<id>.yml (coorti -> <coorte> -> selezione)
passi_selezione <- function(dataset, coorte) {
  est <- yaml::read_yaml(file.path("sorgenti", paste0(dataset, ".yml")))
  c <- est$coorti[[coorte]]
  if (is.null(c$selezione)) stop("Manca 'selezione' per ", coorte, " in sorgenti/", dataset, ".yml")
  esclusi <- sapply(c$selezione, `[[`, "esclusi")
  restano <- est$pazienti - cumsum(esclusi)
  if (tail(restano, 1) != c$pazienti) stop("I passaggi di selezione non portano a ", c$pazienti, " pazienti")
  list(est = est, coorte = c, motivi = sapply(c$selezione, `[[`, "motivo"), esclusi = esclusi, restano = restano)
}

# Diagramma di flusso (HTML) della selezione
diagramma_selezione <- function(dataset, coorte) {
  s <- passi_selezione(dataset, coorte)
  box <- function(testo, cl = "box") sprintf('<div class="%s">%s</div>', cl, testo)
  html <- box(sprintf("<b>Database</b><br>%d pazienti, %d visite", s$est$pazienti, s$est$visite))
  for (i in seq_along(s$motivi))
    html <- c(html, sprintf('<div class="riga"><div class="giu">↓</div>%s</div>',
                            box(sprintf("Esclusi: %s (%d)", s$motivi[i], s$esclusi[i]), "box escl")),
              box(sprintf("%d pazienti", s$restano[i]), if (i == length(s$motivi)) "box finale" else "box"))
  html[length(html)] <- sub("pazienti</div>$", sprintf("pazienti, %d eventi<br><b>Coorte %s</b></div>",
                                                    s$coorte$eventi, coorte), html[length(html)])
  knitr::asis_output(paste0('<div class="flusso">', paste(html, collapse = ""), '</div>'))
}

tabella_selezione <- function(dataset, coorte) {
  s <- passi_selezione(dataset, coorte)
  data.frame(Passaggio = c("Database", paste("Esclusi:", s$motivi)),
             Esclusi = c("", s$esclusi),
             Restano = c(s$est$pazienti, s$restano), check.names = FALSE)
}

# Descrittiva al baseline per outcome (R/descrittiva_coorte.R)
tabella_descrittiva_coorte <- function(dataset, coorte) {
  t <- read.csv(file.path("results", dataset, "descrittiva", sprintf("%s_esami_25_per-outcome.csv", coorte)),
                stringsAsFactors = FALSE, encoding = "UTF-8")
  nomi <- c(tempo_date_anni = "Follow-up", NOMI_ESAMI)
  unita <- gsub("uL", "µL", gsub("x10\\^(\\d)", "×10^\\1^", t$unita))
  righe <- lapply(names(GRUPPI_ESAMI), function(g) {
    r <- t[t$variabile %in% GRUPPI_ESAMI[[g]], ]
    r <- r[order(match(r$variabile, GRUPPI_ESAMI[[g]])), ]
    if (!nrow(r)) return(NULL)
    rbind(data.frame(V = paste0("*", g, "*"), U = "", M = "", A = "", E = "", S = ""),
          data.frame(V = unname(nomi[r$variabile]), U = unita[match(r$variabile, t$variabile)],
                     M = r$mancanti, A = r$tutti, E = r$evento, S = r$senza_evento))
  })
  f <- t[t$variabile == "tempo_date_anni", ]
  out <- rbind(data.frame(V = "Follow-up", U = "anni", M = f$mancanti, A = f$tutti, E = f$evento, S = f$senza_evento),
               do.call(rbind, righe))
  names(out) <- c("Variabile", "Unità", "Mancanti",
                  sprintf("Tutti (n = %d)", t$n_tutti[1]), sprintf("Con evento (n = %d)", t$n_evento[1]),
                  sprintf("Senza evento (n = %d)", t$n_senza_evento[1]))
  out
}

# Descrittiva al baseline su tutta la coorte: validi, mancanti, media ± DS, mediana [Q1-Q3], intervallo, asimmetria
tabella_descrittiva_coorte_completa <- function(dataset, coorte) {
  t <- read.csv(file.path("results", dataset, "descrittiva", sprintf("%s_esami_25_per-outcome.csv", coorte)),
                stringsAsFactors = FALSE, encoding = "UTF-8")
  t$unita <- gsub("uL", "µL", gsub("x10\\^(\\d)", "×10^\\1^", t$unita))
  f <- function(x, k) formatC(x, format = "f", digits = k)
  g <- function(x, si) if (si) paste0("**", x, "**") else x   # grassetto sul riassunto scelto dalla skewness
  riga <- function(r, nome) data.frame(V = nome, U = r$unita, N = r$validi, M = r$mancanti,
    MD = g(paste0(f(r$media, r$decimali), " ± ", f(r$ds, r$decimali)), r$parametrica),
    MQ = g(paste0(f(r$mediana, r$decimali), " [", f(r$q1, r$decimali), "–", f(r$q3, r$decimali), "]"), !r$parametrica),
    I = paste0(f(r$minimo, r$decimali), "–", f(r$massimo, r$decimali)),
    A = sprintf("%.2f", r$asimmetria))
  vuota <- function(g) data.frame(V = paste0("*", g, "*"), U = "", N = "", M = "", MD = "", MQ = "", I = "", A = "")
  righe <- lapply(names(GRUPPI_ESAMI), function(g) {
    r <- t[t$variabile %in% GRUPPI_ESAMI[[g]], ]
    r <- r[order(match(r$variabile, GRUPPI_ESAMI[[g]])), ]
    if (!nrow(r)) return(NULL)
    rbind(vuota(g), do.call(rbind, lapply(seq_len(nrow(r)), function(i) riga(r[i, ], NOMI_ESAMI[[r$variabile[i]]]))))
  })
  fu <- t[t$variabile == "tempo_date_anni", ]; fu$unita <- "anni"
  out <- rbind(riga(fu, "Follow-up"), do.call(rbind, righe))
  names(out) <- c("Variabile", "Unità", "Validi", "Mancanti", "Media ± DS", "Mediana [Q1–Q3]", "Intervallo", "Skewness")
  out
}

# ---- RSF e Cox in validazione incrociata (R/rsf.R) --------------------------------------
# Righe della tabella delle prestazioni (in quest'ordine)
NOMI_MODELLI <- c(rsf_modello = "RSF, 4 esami",
                  rsf_annidata = "RSF, LASSO-Cox rifatto in ogni fold (stima onesta)",
                  rsf_mb = "RSF, solo piastrine (regola di Meinshausen e Bühlmann)",
                  rsf_tutti = "RSF, tutti i 25 esami",
                  orsf_modello = "RSF (variante oblique), 4 esami",
                  orsf_annidata = "RSF (variante oblique), LASSO-Cox rifatto in ogni fold (stima onesta)",
                  orsf_mb = "RSF (variante oblique), solo piastrine",
                  orsf_tutti = "RSF (variante oblique), tutti i 25 esami",
                  orsf_ottimizzata = "RSF (variante oblique) ottimizzata, 4 esami",
                  cox_modello = "Cox, 4 esami",
                  cox_annidata = "Cox, LASSO-Cox rifatto in ogni fold (stima onesta)",
                  cox_mb = "Cox, solo piastrine")
# Modelli mostrati nella pagina (decisione dell'utente, 2026-12-12): RSF (variante oblique) e Cox alla
# pari, solo con i 4 esami; stima onesta e versione ottimizzata citate nel testo
MODELLI_PAGINA <- c("orsf_modello", "cox_modello")

# Variante dei file di R/rsf.R letti dalle pagine; un'elaborazione con un'altra regola la cambia dopo
# source() (es. elaborazione 03: "tempo-date_h4_cv5x10_almeno5_primi5")
VARIANTE_RSF <- "tempo-date_h4_cv5x10"
leggi_rsf <- function(dataset, coorte, tipo, variante = VARIANTE_RSF)
  read.csv(file.path("results", dataset, "rsf", sprintf("%s_%s_%s.csv", coorte, variante, tipo)),
           stringsAsFactors = FALSE)

leggi_metriche <- function(dataset, coorte, ...) leggi_rsf(dataset, coorte, "metriche", ...)

tabella_metriche <- function(dataset, coorte, modelli = MODELLI_PAGINA, ...) {
  m <- leggi_metriche(dataset, coorte, ...)
  cella <- function(mod, met) { r <- m[m$modello == mod & m$metrica == met, ]; sprintf("%.3f ± %.3f", r$media, r$ds) }
  mod <- intersect(modelli, unique(m$modello))
  out <- data.frame(Modello = unname(NOMI_MODELLI[mod]),
                    a = sapply(mod, cella, "accuratezza"), b = sapply(mod, cella, "sensibilita"),
                    c = sapply(mod, cella, "specificita"), d = sapply(mod, cella, "auc"),
                    e = sapply(mod, cella, "c_index"), f = sapply(mod, cella, "brier"), row.names = NULL)
  names(out)[-1] <- c("Accuratezza", "Sensibilità", "Specificità", "AUC a 4 anni", "C-index", "Brier a 4 anni")
  out
}

iperparametri_rsf <- function(dataset, coorte, ...) {
  p <- leggi_rsf(dataset, coorte, "iperparametri", ...); setNames(p$valore, p$parametro)
}

# Iperparametri dei due modelli della pagina (oblique RSF e Cox), una colonna per modello
tabella_iperparametri <- function(dataset, coorte, ...) {
  v <- iperparametri_rsf(dataset, coorte, ...)
  esami <- paste(nome_esame(strsplit(v[["esami_modello"]], ",")[[1]]), collapse = ", ")
  no <- "—"
  data.frame(
    Parametro = c("Esami", "Alberi", "Esami provati a ogni divisione (mtry)", "Divisione dei nodi",
                  "Scelta del punto di divisione", "Dimensione dei nodi", "Campionamento per albero",
                  "Trasformazioni", "Legami tra tempi di evento", "Penalizzazione", "Mancanti",
                  "Pazienti / eventi", "Tempo", "Pacchetto R"),
    `RSF (variante oblique)` = c(esami, v[["orsf_n_tree"]], v[["orsf_mtry"]],
                      sprintf("combinazione lineare degli esami, coefficienti da regressione di Cox (%s iterazione di Newton-Raphson)",
                              v[["orsf_lincomb_iter_max"]]),
                      sprintf("log-rank su %s punti a caso; fino a %s tentativi; statistica minima %s",
                              v[["orsf_n_split"]], v[["orsf_n_retry"]], v[["orsf_split_min_stat"]]),
                      sprintf("per dividere: almeno %s pazienti e %s eventi; nodo terminale: almeno %s pazienti e %s evento",
                              v[["orsf_split_min_obs"]], v[["orsf_split_min_events"]], v[["orsf_leaf_min_obs"]],
                              v[["orsf_leaf_min_events"]]),
                      sprintf("bootstrap, frazione %s", v[["orsf_sample_fraction"]]),
                      "nessuna", v[["orsf_lincomb_ties"]], "nessuna", "mediana del training", paste(v[["pazienti"]], "/", v[["eventi"]]),
                      "anni dalla prima visita (dalle date)", paste("aorsf", v[["aorsf"]])),
    Cox = c(esami, no, no, no, no, no, no, "log degli esami con |asimmetria| > 1 nel training", "efron",
            "nessuna (massima verosimiglianza)", "mediana del training", paste(v[["pazienti"]], "/", v[["eventi"]]),
            "anni dalla prima visita (dalle date)", paste("survival", v[["survival"]])),
    check.names = FALSE, row.names = NULL)
}

tabella_importanza <- function(dataset, coorte, modello = "rsf_tutti", ...) {
  i <- leggi_rsf(dataset, coorte, "importanza", ...)
  i <- i[i$modello == modello, ]
  sopra <- i$ic_inferiore > 0
  data.frame(Posto = seq_len(nrow(i)),
             Esame = ifelse(sopra, paste0("**", nome_esame(i$esame), "**"), nome_esame(i$esame)),
             `Importanza (VIMP)` = sprintf("%.4f", i$vimp),
             `IC 95%` = sprintf("%.4f – %.4f", i$ic_inferiore, i$ic_superiore), check.names = FALSE)
}

tabella_selezione_annidata <- function(dataset, coorte, ...) {
  s <- leggi_rsf(dataset, coorte, "selezione_annidata", ...)
  s <- s[s$frazione_fold > 0, ]
  data.frame(Esame = nome_esame(s$esame), `Fold in cui è scelto` = sprintf("%.0f%%", 100 * s$frazione_fold),
             check.names = FALSE)
}

valore_rsf <- function(dataset, coorte, mod, met, ...) {
  m <- leggi_metriche(dataset, coorte, ...)
  sprintf("%.3f", m$media[m$modello == mod & m$metrica == met])
}

# ---- numero di esami scelto per previsione (R/selezione_predittiva.R) ---------------------
leggi_selezione <- function(dataset, coorte, tipo, variante = "tempo-date_h4")
  read.csv(file.path("results", dataset, "selezione", sprintf("%s_%s_%s.csv", coorte, variante, tipo)),
           stringsAsFactors = FALSE)

# ---- AUC al crescere del numero di esami (R/curva_esami.R: oblique RSF e Cox) -------------
NOMI_CURVA <- c(orsf = "RSF (variante oblique)", cox = "Cox")
leggi_curva <- function(dataset, coorte, variante = "tempo-date_h4_cv5x10") {
  a <- read.csv(file.path("results", dataset, "curva", sprintf("%s_%s_curva.csv", coorte, variante)),
                stringsAsFactors = FALSE)
  a$nome <- factor(NOMI_CURVA[a$modello], levels = NOMI_CURVA)
  a
}

# modelli: "orsf", "cox" o entrambi
tabella_curva <- function(dataset, coorte, modelli = names(NOMI_CURVA)) {
  a <- leggi_curva(dataset, coorte)
  k <- sort(unique(a$k))
  esame <- sapply(k, function(i) a$esame_aggiunto[a$k == i][1])
  out <- data.frame(k, nome_esame(esame))
  for (m in modelli) {
    x <- a[a$modello == m, ]; x <- x[order(x$k), ]
    out[[paste("AUC", NOMI_CURVA[[m]])]] <- sprintf("%.3f ± %.3f", x$auc_media, x$ds)
  }
  names(out)[1:2] <- c("Numero di esami", "Esame aggiunto")
  if (length(modelli) == 1) names(out)[3] <- "AUC a 4 anni"
  out
}

grafico_curva <- function(dataset, coorte, modelli = names(NOMI_CURVA)) {
  a <- leggi_curva(dataset, coorte)
  a <- a[a$modello %in% modelli, ]
  et <- unique(a[order(a$k), c("k", "esame_aggiunto")])
  pd <- position_dodge(width = if (length(modelli) > 1) 0.3 else 0)
  ggplot(a, aes(k, auc_media, colour = nome)) +
    geom_errorbar(aes(ymin = auc_media - es, ymax = auc_media + es), width = 0.2, position = pd) +
    geom_line(position = pd) + geom_point(size = 2.6, position = pd) +
    scale_colour_manual(values = setNames(c("#6A1424", "grey35"), NOMI_CURVA), name = NULL) +
    scale_x_continuous(breaks = et$k, labels = paste0(et$k, "\n+ ", gsub(" ", "\n", nome_esame(et$esame_aggiunto)))) +
    labs(x = "Numero di esami (esame aggiunto)", y = "AUC a 4 anni (media ± ES)") +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(), legend.position = if (length(modelli) > 1) "top" else "none")
}

tabella_k_annidata <- function(dataset, coorte) {
  f <- leggi_selezione(dataset, coorte, "annidata_fold")
  t <- sort(table(sapply(strsplit(f$esami, ","), function(e) paste(nome_esame(sort(e)), collapse = ", "))),
            decreasing = TRUE)
  data.frame(`Esami scelti` = names(t), `Numero di esami` = sapply(strsplit(names(t), ", "), length),
             Fold = as.integer(t), check.names = FALSE, row.names = NULL)
}

# Elenco di esami nel testo: minuscolo, tranne le sigle (GGT, PT, HDL, ...)
elenco_esami <- function(x) {
  n <- nome_esame(x)
  paste(ifelse(n == toupper(n), n, tolower(n)), collapse = ", ")
}

# ---- calibrazione a 4 anni ----------------------------------------------------------------
NOMI_CALIBRAZIONE <- c(orsf_modello = "RSF (variante oblique), 4 esami",
                       cox_modello = "Cox, 4 esami",
                       orsf_annidata = "RSF (variante oblique), stima onesta",
                       cox_annidata = "Cox, stima onesta",
                       orsf_ottimizzata = "RSF (variante oblique) ottimizzata, 4 esami")

leggi_calibrazione <- function(dataset, coorte, tipo, modelli = names(NOMI_CALIBRAZIONE)) {
  x <- leggi_rsf(dataset, coorte, paste0("calibrazione_", tipo))
  x <- x[x$modello %in% modelli, ]
  x$nome <- factor(NOMI_CALIBRAZIONE[x$modello], levels = NOMI_CALIBRAZIONE[modelli])
  x
}

tabella_calibrazione <- function(dataset, coorte) {
  i <- leggi_calibrazione(dataset, coorte, "indici")
  v <- function(m, k) i$valore[i$modello == m & i$indice == k]
  mod <- MODELLI_PAGINA
  data.frame(Modello = unname(NOMI_CALIBRAZIONE[mod]),
             `Rischio medio previsto` = sapply(mod, function(m) sprintf("%.1f%%", 100 * v(m, "previsto_medio"))),
             `Incidenza osservata` = sapply(mod, function(m) sprintf("%.1f%%", 100 * v(m, "osservato_km"))),
             `O/E` = sapply(mod, function(m) sprintf("%.2f", v(m, "oe"))),
             Pendenza = sapply(mod, function(m) sprintf("%.2f", v(m, "pendenza"))),
             ICI = sapply(mod, function(m) sprintf("%.3f", v(m, "ici"))),
             E90 = sapply(mod, function(m) sprintf("%.3f", v(m, "e90"))),
             check.names = FALSE, row.names = NULL)
}

grafico_calibrazione <- function(dataset, coorte) {
  g <- leggi_calibrazione(dataset, coorte, "gruppi", MODELLI_PAGINA)
  cu <- leggi_calibrazione(dataset, coorte, "curva", MODELLI_PAGINA)
  lim <- c(0, max(c(g$sup, g$previsto, cu$osservato), na.rm = TRUE) * 1.05)
  ggplot() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_line(data = cu, aes(previsto, osservato), colour = "#6A1424", linewidth = 0.9) +
    geom_errorbar(data = g, aes(previsto, ymin = inf, ymax = sup), width = 0, colour = "grey40") +
    geom_point(data = g, aes(previsto, oss), size = 2.3) +
    facet_wrap(~ nome, nrow = 1) +
    coord_equal(xlim = lim, ylim = lim) +
    scale_x_continuous(labels = scales::percent) + scale_y_continuous(labels = scales::percent) +
    labs(x = "Rischio previsto a 4 anni", y = "Incidenza osservata a 4 anni") +
    theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())
}

# ---- terzili di rischio a 4 anni (R/rsf.R) ------------------------------------------------
tabella_terzili <- function(dataset, coorte, modelli = MODELLI_PAGINA) {
  m <- leggi_rsf(dataset, coorte, "terzili_metriche")
  cella <- function(mod, reg, met) { r <- m[m$modello == mod & m$regola == reg & m$metrica == met, ]
                                     sprintf("%.3f ± %.3f", r$media, r$ds) }
  out <- data.frame(unname(NOMI_MODELLI[modelli]),
                    sapply(modelli, cella, "alto", "sensibilita"), sapply(modelli, cella, "alto", "specificita"),
                    sapply(modelli, cella, "medio_alto", "sensibilita"), sapply(modelli, cella, "medio_alto", "specificita"),
                    row.names = NULL)
  names(out) <- c("Modello", "Alto: sensibilità", "Alto: specificità",
                  "Medio o alto: sensibilità", "Medio o alto: specificità")
  out
}

tabella_terzili_gruppi <- function(dataset, coorte, modelli = MODELLI_PAGINA) {
  g <- leggi_rsf(dataset, coorte, "terzili_gruppi"); m <- leggi_rsf(dataset, coorte, "terzili_metriche")
  lim <- function(mod, reg) 100 * m$media[m$modello == mod & m$regola == reg & m$metrica == "limite"]
  do.call(rbind, lapply(modelli, function(mod) {
    x <- g[g$modello == mod, ]; x <- x[order(x$terzile), ]
    l1 <- lim(mod, "medio_alto"); l2 <- lim(mod, "alto")
    data.frame(Modello = c(NOMI_MODELLI[[mod]], "", ""),
               Terzile = c(sprintf("basso (< %.1f%%)", l1), sprintf("medio (%.1f–%.1f%%)", l1, l2),
                           sprintf("alto (≥ %.1f%%)", l2)),
               Pazienti = sprintf("%.0f", x$pazienti), Eventi = sprintf("%.0f", x$eventi),
               `Rischio medio previsto` = sprintf("%.1f%%", 100 * x$rischio_previsto),
               `Incidenza osservata (KM)` = sprintf("%.1f%%", 100 * x$incidenza_km),
               check.names = FALSE, row.names = NULL)
  }))
}

# Curve di incidenza cumulativa (1 - Kaplan-Meier) per terzile di rischio, con pazienti a rischio sotto
# il grafico (media sulle 10 ripetizioni)
COLORI_TERZILI <- c("basso" = "#2E8B57", "medio" = "#E0A800", "alto" = "#C0392B")
grafico_km_terzili <- function(dataset, coorte, modelli = MODELLI_PAGINA, orizzonte = 4) {
  km <- leggi_rsf(dataset, coorte, "terzili_km"); nr <- leggi_rsf(dataset, coorte, "terzili_a_rischio")
  top <- max(km$superiore[km$modello %in% modelli], na.rm = TRUE)
  gruppo <- function(t) factor(names(COLORI_TERZILI)[t], levels = names(COLORI_TERZILI))
  uno <- function(mod) {
    k <- km[km$modello == mod, ]; n <- nr[nr$modello == mod, ]
    k$gruppo <- gruppo(k$terzile); n$gruppo <- gruppo(n$terzile)
    n$y <- -top * (0.11 + 0.065 * (n$terzile - 1))
    # incidenza a 4 anni per terzile, scritta in alto a sinistra
    h <- k[abs(k$tempo - orizzonte) < 1e-8, ]; h <- h[order(-h$terzile), ]
    h$y <- top * (0.97 - 0.07 * seq_len(nrow(h)))
    h$testo <- sprintf("%s: %.0f%%", h$gruppo, 100 * h$incidenza)
    ggplot(k, aes(tempo, incidenza, colour = gruppo, fill = gruppo)) +
      annotate("segment", x = orizzonte, xend = orizzonte, y = 0, yend = top, linetype = "dashed", colour = "grey60") +
      geom_hline(yintercept = 0, colour = "grey80") +
      geom_ribbon(aes(ymin = inferiore, ymax = superiore), alpha = 0.12, colour = NA) +
      geom_step(linewidth = 0.9) +
      annotate("text", x = 0, y = top * 0.97, label = sprintf("Incidenza a %g anni", orizzonte), hjust = 0,
               size = 3.2, colour = "grey20", fontface = "bold") +
      geom_text(data = h, aes(0, y, label = testo), hjust = 0, size = 3.2, show.legend = FALSE) +
      geom_text(data = n, aes(tempo, y, label = round(a_rischio)), size = 3, show.legend = FALSE) +
      annotate("text", x = -0.3, y = -top * 0.05, label = "Pazienti a rischio", hjust = 0, size = 2.8, colour = "grey30") +
      scale_colour_manual(values = COLORI_TERZILI, name = "Rischio previsto") +
      scale_fill_manual(values = COLORI_TERZILI, name = "Rischio previsto") +
      scale_x_continuous(breaks = seq(0, 10, 1)) +
      scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.1)) +
      coord_cartesian(xlim = c(-0.3, 10.3), ylim = c(-top * 0.26, top)) +
      labs(title = NOMI_MODELLI[[mod]], x = "Anni dalla prima visita",
           y = "Prima complicanza: incidenza cumulativa\n(1 − Kaplan-Meier)") +
      theme_minimal(base_size = 11) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), legend.position = "top",
            plot.title = element_text(size = 12, hjust = 0.5))
  }
  gridExtra::grid.arrange(grobs = lapply(modelli, uno), nrow = 1)
}

# RSF (variante oblique) ottimizzata: griglia, Brier out-of-bag medio nel training e frazione dei fold in cui e' scelta
tabella_ottimizzazione <- function(dataset, coorte) {
  o <- leggi_rsf(dataset, coorte, "orsf_ottimizzazione")
  o <- o[order(-o$frazione_fold_scelta, o$brier_oob), ]
  data.frame(`Pazienti minimi nel nodo terminale` = o$leaf_min_obs, `Esami provati (mtry)` = o$mtry,
             `Brier out-of-bag (training)` = sprintf("%.4f", o$brier_oob),
             `Fold in cui è scelta` = sprintf("%.0f%%", 100 * o$frazione_fold_scelta),
             check.names = FALSE, row.names = NULL)
}

# ---- sensibilita' della selezione alle scelte preliminari (R/lasso_sensibilita.R) ---------
tabella_sensibilita_lasso <- function(dataset, coorte) {
  t <- read.csv(file.path("results", dataset, "lasso", sprintf("%s_sensibilita_almeno-k.csv", coorte)),
                stringsAsFactors = FALSE)
  scelta <- c("analisi del 25/11/2026 (B 1000, soglia 0.6, almeno 4, log, limiti, tempo dalle date)" = "**Analisi principale**",
              "senza limiti di plausibilita'" = "senza limiti di plausibilità",
              "Meinshausen-Buhlmann, al massimo 1 falso positivo" = "Meinshausen e Bühlmann, al massimo 1 falso positivo atteso")
  testo <- ifelse(t$scelta %in% names(scelta), scelta[t$scelta], t$scelta)
  gruppo <- c(riferimento = "", "soglia di frequenza" = "Soglia di frequenza",
              "numero minimo di esami" = "Numero minimo di esami", sottocampioni = "Sottocampioni",
              preprocessing = "Preprocessing", tempo = "Tempo", regola = "Regola di selezione")[t$gruppo]
  data.frame(`Scelta cambiata` = gruppo, Variante = testo,
             `Esami selezionati` = sapply(strsplit(t$selezionati, ","), elenco_esami),
             `Stessi 4 esami` = ifelse(t$quattro_esami, "sì", "no"), check.names = FALSE)
}
