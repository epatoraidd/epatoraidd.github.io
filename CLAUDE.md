# epatoraidd — contesto del repository

Repository unico dei modelli predittivi epatologici del gruppo ML4H (Joint Group), Università di Messina.
Pubblica un solo sito Quarto (https://epatoraidd.github.io) con un menù a sinistra: una sezione per
modello/analisi, una pagina per estrazione del database. Lingua di lavoro: italiano; testi per il paper in inglese.
Le note interne (decisioni aperte, discussioni con la clinica, storia) sono in `CLAUDE.local.md`, che non va su git.

## Domanda

Quali esami di laboratorio di routine, misurati alla prima visita, predicono la **prima complicanza epatica**
in pazienti con epatopatia cronica compensata (coorte mista, prevalentemente HCV; circa 30% cirrotici).

## Struttura

```
_quarto.yml               sito; menù a sinistra (sidebar) con una sezione per modello
index.qmd                 panoramica
estrazioni/<id>.yml       una configurazione per estrazione: file Excel, pazienti, coorti
                          (file, pazienti ed eventi attesi, esito, file dei sottocampioni)
R/funzioni/comuni.R       esami, limiti di plausibilità, lettura configurazione e coorte, preprocessing
R/funzioni/pagine.R       funzioni per le pagine (tabelle e grafici), leggono solo results/
R/<analisi>.R             script parametrici: Rscript R/lasso_cox.R 2026-11-25 coorte=coorte355 B=1000
python/                   costruzione coorti, validazione incrociata (da importare, vedi sotto)
data/raw/<id>/            file Excel originali (contengono nomi e cognomi)       -- mai su git
data/<id>/                coorti e sottocampioni per paziente                      -- mai su git
results/<id>/<area>/      risultati aggregati (area: lasso, cox, rsf, cv, ...)
modelli/estrazioni.qmd    tabella delle estrazioni/coorti, letta da estrazioni/*.yml
modelli/<area>/<id>.qmd   una pagina per analisi e estrazione
_freeze/                  output congelati di Quarto: si committa
```

- Identificativo dell'estrazione: data ISO (`2026-11-25`); per luglio 2026 usare la data esatta se nota.
- Nomi dei file di risultato: `results/<id>/<area>/<coorte>_<variante>_...` (es. `coorte355_tempo-date_B1000_frequenze_25_esami.csv`).
  Ogni CSV ha una colonna `analisi` = `<id>_<coorte>_<variante>`.
- Gli script si lanciano sempre dalla cartella principale; i default per RStudio/Positron sono in cima allo script.
- Gli script controllano pazienti ed eventi attesi leggendoli da `estrazioni/<id>.yml`.

## Aggiungere un'estrazione o un modello

1. Nuova estrazione: Excel in `data/raw/<id>/`, configurazione `estrazioni/<id>.yml`, coorti in `data/<id>/`.
2. Lanciare gli script con l'id: i risultati vanno in `results/<id>/<area>/`.
3. Pagina: copiare `modelli/<area>/<id precedente>.qmd` in `modelli/<area>/<id>.qmd` e cambiare `ESTRAZIONE`
   (e i commenti, che vanno riscritti sui nuovi numeri).
   Aggiungere la pagina nella sezione della sidebar in `_quarto.yml` (elenco esplicito: i glob di Quarto
   in una sezione con `href` creano sottomenu per cartella).
4. Nuovo modello: nuova cartella `modelli/<area>/` e nuova `section` nella sidebar di `_quarto.yml`
   (le sezioni commentate sono già predisposte). Funzioni di tabella/grafico in `R/funzioni/pagine.R`.
5. `quarto render`, controllare, committare anche `_freeze/`. Aggiornare questo file.

## Dati: regole

- `data/` e qualsiasi Excel: **mai su git, mai sul sito**. Prima di ogni commit verificare con `git status`
  che nessun file di `data/` sia tracciato.
- Le pagine leggono solo `results/` e `estrazioni/`; nessun dato per paziente nelle pagine o in `_freeze/`.
- I codici paziente (E1, E2, ...) **cambiano tra le estrazioni**: lo stesso codice può indicare persone diverse.
  Non collegare estrazioni tramite il codice; ogni estrazione si analizza separatamente.

## Coorte 355 (estrazione 2026-11-25)

- 451 pazienti, 1508 visite nel database. Baseline NOCB (primo valore non vuoto di ogni campo).
- Esclusi al baseline: ascite, encefalopatia, sanguinamento GI o HCC (47); varici (43); scompenso in atto (4);
  una sola visita (2). Restano 355 pazienti, 92 eventi.
- Esito: prima visita di follow-up con ascite, encefalopatia, sanguinamento GI, HCC **o varici**.
- Tempo `tempo_date_anni` (da usare): anni tra la prima visita e l'evento o l'ultima visita. "Anni di Osservazione"
  (`oss_*`) contiene tempo immortale: solo per riprodurre l'analisi preliminare.
- Coorte senza varici (405 pazienti; 376 con le 4 feature complete, 77 eventi): costruita dallo script Python
  non ancora importato.

## Descrittiva degli esami (R/descrittiva_esami.R)

27 esami ematochimici numerici (i 25 del LASSO + azotemia e HbA1c) su tutte le visite dell'Excel
(`data/raw/database_25-11-26.xlsx`), senza selezione di pazienti. Statistiche come in JASP e come in
`../ERRE/scripts/descrittiva.R` (asimmetria G1, Shapiro-Wilk; media ± DS se |asimmetria| <= 1, altrimenti
mediana [Q1-Q3]). `pulisci=1` (default): limiti di plausibilità del LASSO; `pulisci=0`: valori grezzi.
Output: `results/<id>/descrittiva/esami_27_tutte-le-visite_<pulita|grezza>.{csv,tex}`; pagina `modelli/descrittiva/`.

## Metodo LASSO (R/lasso_cox.R)

Valori implausibili -> mancanti (limiti fissi); log se |asimmetria| > 1; mediana per i mancanti; standardizzazione.
glmnet, family "cox", alpha = 1, Breslow, 40 penalità, lambda.min.ratio 0.02, standardize = FALSE. Sottocampioni di
metà pazienti letti da file (generati in Python con `numpy.random.default_rng(42)`). Si tengono le penalità stimate
in almeno l'80% dei sottocampioni. Lambda di riferimento: la più forte con almeno 4 esami con frequenza >= 0.6.
Verificato il 2026-12-10: lo script parametrico riproduce esattamente i risultati della cartella
`../lasso_cox_25novembre2026` (B200 e B1000).

## Regole metodologiche

- Selezione, Cox e RSF sempre sulla stessa coorte e con lo stesso esito.
- Non eliminare variabili per p-value del multivariato; non cercare specificazioni che diano p-value favorevoli.
  Le analisi di sensibilità (spline, termini tempo-dipendenti) si decidono prima e si riportano comunque.
- I p-value del Cox rifatto sulle feature selezionate non sono confermativi: dichiararlo.
- Non presentare la RSF come migliore del Cox se la differenza sta nella variabilità della validazione.
- Reporting: TRIPOD+AI (Collins et al., BMJ 2024, doi 10.1136/bmj-2023-078378).

## Da importare

Dallo zip `lasso_cox_25novembre2026.zip` (claude.ai), da rendere parametrici sull'estrazione:
- `python/costruisci_coorti_novembre25_2026.py` -> `python/costruisci_coorti.py <id>`
- `R/cox_uni_multi_novembre25_2026_coorte355.R`, `R/cox_spline_novembre25_2026_coorte355.R`
- `python/cv_rsf_cox_globuli_bianchi_novembre25_2026.py`, `python/figura_spline_novembre25_2026.py`
Possibile anche l'analisi di luglio 2026 in `../lasso_cox_luglio2026`.

## Pubblicazione

- Repository pubblico `epatoraidd/epatoraidd.github.io` (creato il 2026-12-10), sito https://epatoraidd.github.io.
  Pubblico anche il codice e i risultati aggregati; i dati per paziente restano fuori (`.gitignore`).
- GitHub Pages legge il ramo `gh-pages` (root). Il workflow `.github/workflows/publish.yml` ripubblica il sito a
  ogni push su `main` senza rieseguire R: dopo ogni analisi fare `quarto render` in locale e committare `_freeze/`.
- Pubblicate: descrittiva degli esami e selezione LASSO-Cox (estrazione 2026-11-25). Cox, RSF e validazione incrociata
  non sono ancora pubblicati.
- Chiedere conferma prima di ogni push che aggiunge analisi o risultati nuovi.

## Convenzioni

- Commenti e output in italiano. Ogni output dice estrazione, coorte e analisi.
- Dopo ogni nuova analisi: aggiornare questo file e aggiungere la pagina al sito.
