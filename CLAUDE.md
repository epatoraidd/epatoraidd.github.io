# epatoraidd — contesto del repository

Repository unico del sito "Modelli predittivi per l'epatologia": DIMED (Hepatology Unit) e MIFT (FCRLab),
Università degli Studi di Messina. Footer con i due dipartimenti e "Copyleft Roberto Marino".
Pubblica un solo sito Quarto (https://epatoraidd.github.io) con un menù a sinistra in due sezioni:
**Dataset** (una pagina per dataset) ed **Elaborazioni** (una pagina per elaborazione, col nome scelto
dall'utente). Ogni elaborazione è una pipeline completa, sempre con le stesse sei parti. Lingua di lavoro: italiano; testi per il paper in inglese.
Le note interne (decisioni aperte, discussioni con la clinica, storia) sono in `CLAUDE.local.md`, che non va su git.

## Domanda

Quali esami di laboratorio di routine, misurati alla prima visita, predicono la **prima complicanza epatica**
in pazienti con epatopatia cronica compensata (coorte mista, prevalentemente HCV; circa 30% cirrotici).

## Termini

- **Dataset** (cartella `sorgenti/`): un file ricevuto dalla clinica, indicato dalla data (es. 2026-11-25).
  Non usare la parola "estrazione".
- **Elaborazione** (cartella `elaborazioni/`): una pipeline completa su un dataset.
- **Outcome** (non "esito") nei testi del sito e nelle schede.
- `data/`: solo i file privati per paziente, mai online. Non è un concetto del progetto.

## Struttura

```
_quarto.yml               sito; sidebar con le sezioni "Dataset" ed "Elaborazioni" (elenco esplicito)
index.qmd                 panoramica
sorgenti/<id>.yml         scheda del dataset: file Excel, pazienti, coorti (file, pazienti ed eventi
                          attesi, outcome, passaggi di selezione, file dei sottocampioni)
bibliografia.bib          riferimenti bibliografici delle pagine (DOI verificati); sezione "Bibliografia" in fondo
sorgenti/<id>.qmd         pagina del dataset: file, coorti, descrittiva degli esami su tutte le visite
sorgenti/index.qmd        elenco dei dataset e delle coorti, con link alle elaborazioni
R/funzioni/comuni.R       esami, limiti di plausibilità, lettura configurazione e coorte, preprocessing
R/funzioni/pagine.R       funzioni per le pagine (tabelle, grafici, pipeline, diagramma di selezione)
R/<analisi>.R             script parametrici: Rscript R/lasso_cox.R 2026-11-25 coorte=coorte355 B=1000
python/                   costruzione coorti, validazione incrociata (da importare, vedi sotto)
data/raw/<id>/            file Excel originali (contengono nomi e cognomi)       -- mai su git
data/<id>/                coorti e sottocampioni per paziente                      -- mai su git
results/<id>/<area>/      risultati aggregati degli script (area: descrittiva, lasso, cox, rsf, cv, ...)
results/<id>/tabelle/     Word e LaTeX delle tabelle delle pagine (scritti da tabella() al render)
elaborazioni/index.qmd    elenco delle elaborazioni (dal front matter delle pagine)
elaborazioni/NN-<nome>.qmd una pagina per elaborazione (NN = numero progressivo)
_freeze/                  output congelati di Quarto: si committa
```

- Identificativo del dataset: data ISO (`2026-11-25`); per luglio 2026 usare la data esatta se nota.
- Nomi dei file di risultato: `results/<id>/<area>/<coorte>_<variante>_...` (es. `coorte355_tempo-date_B1000_frequenze_25_esami.csv`).
  Ogni CSV ha una colonna `analisi` = `<id>_<coorte>_<variante>`.
- Gli script si lanciano sempre dalla cartella principale; i default per RStudio/Positron sono in cima allo script.
- Gli script controllano pazienti ed eventi attesi leggendoli da `sorgenti/<id>.yml`.

### Pagina di un'elaborazione

- Il `title` è il nome nel menù (lo decide l'utente). Nel front matter: `dataset`, `coorte`, `sorgente`,
  `outcome`, `modello`, `feature`, `n_feature` (numero di esami del modello, colonna dell'elenco), `stato` (compaiono nell'elenco e nella sezione 1).
- In cima la sezione "Domanda di ricerca" (`#domanda`, non numerata, testo in un blocco `.domanda`).
- Sezioni fisse, con ancore: 1 Descrizione `#descrizione`, 2 Selezione della coorte `#selezione`,
  3 Descrittiva della coorte `#descrittiva`, 4 Selezione delle feature `#feature`, 5 Modello e iperparametri
  `#modello`, 6 Risultati `#risultati` (accuratezza, sensibilità, specificità; più discriminazione e calibrazione).
  Tutto ciò che riguarda la selezione delle feature (anche la stabilità nei fold) va nella sezione 4; la 6 contiene
  solo le prestazioni predittive del modello. Sul sito solo risultati, niente piani.
  In cima `pipeline(fatti = ...)`: i passaggi non ancora fatti sono tratteggiati.
- **Ogni tabella** si mostra con `tabella(df, file, didascalia, align, nota)`: scrive `file.docx` e `file.tex`
  e mette sotto la tabella i link "Word · LaTeX". `scrivi = FALSE` per tabelle già scritte da uno script
  (es. la descrittiva in inglese per il paper). Le funzioni di tabella restituiscono data frame, non kable.
- La selezione della coorte (diagramma e tabella) si legge da `coorti -> <coorte> -> selezione` in
  `sorgenti/<id>.yml`.
- Il render va fatto con locale UTF-8 (`LC_ALL=C.UTF-8 quarto render`) se il terminale è in locale C.

## Aggiungere un dataset o un'elaborazione

1. Nuovo dataset: Excel in `data/raw/<id>/`, scheda `sorgenti/<id>.yml`, coorti in `data/<id>/`;
   pagina `sorgenti/<id>.qmd` (copiare la precedente) e riga in `_quarto.yml` sotto "Dataset".
2. Lanciare gli script con l'id: i risultati vanno in `results/<id>/<area>/`.
3. Nuova elaborazione: copiare una pagina di `elaborazioni/`, cambiare front matter, `DATASET`, `COORTE`,
   `ELAB` (= nome del file senza .qmd, prefisso dei file delle tabelle) e riscrivere i commenti sui nuovi numeri. Aggiungere la riga
   in `_quarto.yml` sotto "Elaborazioni".
4. `quarto render`, controllare, committare anche `_freeze/` e `results/*/tabelle/`. Aggiornare questo file.

## Dati: regole

- `data/` e qualsiasi Excel: **mai su git, mai sul sito**. Prima di ogni commit verificare con `git status`
  che nessun file di `data/` sia tracciato.
- Le pagine leggono solo `results/` e `sorgenti/`; nessun dato per paziente nelle pagine o in `_freeze/`.
- I codici paziente (E1, E2, ...) **cambiano tra i dataset**: lo stesso codice può indicare persone diverse.
  Non collegare dataset tramite il codice; ogni dataset si analizza separatamente.

## Coorte 355 (dataset 2026-11-25)

- 451 pazienti, 1508 visite nel database. Baseline NOCB (primo valore non vuoto di ogni campo).
- Esclusi al baseline: ascite, encefalopatia, sanguinamento GI o HCC (47); varici (43); scompenso in atto (4);
  una sola visita (2). Restano 355 pazienti, 92 eventi.
- Outcome: prima visita di follow-up con ascite, encefalopatia, sanguinamento GI, HCC **o varici**.
- Tempo `tempo_date_anni` (da usare): anni tra la prima visita e l'evento o l'ultima visita. "Anni di Osservazione"
  (`oss_*`) contiene tempo immortale: solo per riprodurre l'analisi preliminare.
- Coorte senza varici (405 pazienti; 376 con le 4 feature complete, 77 eventi): costruita dallo script Python
  non ancora importato.

## Descrittiva degli esami (R/descrittiva_esami.R)

27 esami ematochimici numerici (i 25 del LASSO + azotemia e HbA1c) su tutte le visite dell'Excel
(`data/raw/database_25-11-26.xlsx`), senza selezione di pazienti. Statistiche come in JASP e come in
`../ERRE/scripts/descrittiva.R` (asimmetria G1, Shapiro-Wilk; media ± DS se |asimmetria| <= 1, altrimenti
mediana [Q1-Q3]). `pulisci=1` (default): limiti di plausibilità del LASSO; `pulisci=0`: valori grezzi.
Output: `results/<id>/descrittiva/esami_27_tutte-le-visite_<pulita|grezza>.{csv,tex,docx}`; pagina `sorgenti/<id>.qmd`.

## Descrittiva della coorte (R/descrittiva_coorte.R)

`Rscript R/descrittiva_coorte.R 2026-11-25 coorte=coorte355`: 25 esami al baseline e follow-up, su tutta la coorte
e per outcome, senza p-value. Output `results/<id>/descrittiva/<coorte>_esami_25_per-outcome.csv`. Età e sesso
mancano nel file della coorte (da aggiungere con lo script Python delle coorti).
Il CSV contiene anche validi, media, DS, mediana, Q1, Q3, minimo, massimo (sull'intera coorte). Nella sezione 3 della
pagina (decisione dell'utente, 2026-12-12) prima la tabella completa (validi, mancanti, media ± DS, mediana [Q1–Q3],
intervallo, asimmetria; `tabella_descrittiva_coorte_completa()`); tolta dalla pagina la tabella per outcome (resta nel CSV).
Sezione 4: descritto il tipo di metodo (stability selection con LASSO-Cox: embedded, multivariato, supervisionato).

## Metodo LASSO (R/lasso_cox.R)

Valori implausibili -> mancanti (limiti fissi); log se |asimmetria| > 1; mediana per i mancanti; standardizzazione.
glmnet, family "cox", alpha = 1, Breslow, 40 penalità, lambda.min.ratio 0.02, standardize = FALSE. Sottocampioni di
metà pazienti letti da file (generati in Python con `numpy.random.default_rng(42)`). Si tengono le penalità stimate
in almeno l'80% dei sottocampioni. Funzione `stability_lasso()` in comuni.R.
**Analisi principale (decisione dell'utente, 2026-12-11): regola dei 4 esami** (`regola=almeno_k min_esami=4`), con il
numero 4 dichiarato come scelta a priori (semplicità clinica; abstract già inviato). Nel testo: EPV 92/4 = 23 per esame del
modello, 92/25 = 3.7 per esame candidato. La regola MB resta come analisi di sensibilità.
Regola MB (`regola=mb`, default dello script): Meinshausen-Bühlmann, soglia 0.6, al massimo `pfer = 1` falso positivo atteso:
regione delle penalità dalla più forte finché gli esami medi per sottocampione <= sqrt(pfer*(2*soglia-1)*p) = 2.24;
selezionato l'esame con frequenza >= 0.6 in almeno una penalità della regione. Risultato coorte 355: solo piastrine
(B1000 0.943, B200 0.970). La vecchia regola ("lambda più forte con almeno 4 esami stabili") è stata eliminata
su decisione dell'utente: forzava il numero di esami.
Vecchia regola ancora disponibile: `regola=almeno_k min_esami=4` (file con suffisso `_almeno4`). Verificato il 2026-12-11:
riproduce esattamente `../lasso_cox_25novembre2026/results` (B1000 e B200: frequenze, lambda stabili, lambda rif 0.0706).
`R/lasso_sensibilita.R`: una scelta alla volta (soglia, numero minimo, B, log, limiti, tempo, regola) ->
`results/<id>/lasso/<coorte>_sensibilita_almeno-k.csv`. I 4 esami restano con soglia 0.50-0.65 e con il tempo "Anni di
Osservazione"; cambiano con almeno 3 o 5 esami, senza log, senza limiti, soglia >= 0.70, regola MB.
B = 200 tolto da pagina e sensibilità (decisione dell'utente, 2026-12-11): si usa solo B = 1000. Tolta dalla pagina anche la colonna
"frequenza massima sul percorso" (non informativa: tutti i 25 esami superano 0.6 con la penalità più debole).
Tolte dalla pagina anche la tabella di sensibilità e la selezione nei 50 fold (decisione dell'utente, 2026-12-11): nella sezione 4
restano EPV, LASSO principale, curva AUC per numero di esami e importanza con 25 esami. I CSV restano in results/.
VIMP con IC 95% (2026-12-11): randomForestSRC::subsample, B_vimp = 100, varianza jackknife delete-d (Ishwaran e Lu 2019).
Solo PLT ha IC sopra zero (modello 4 esami: plt 0.095 [0.044-0.146]; ggt, gb, gamma IC che includono 0).
VIMP oblique RSF (aggiunta dopo aver visto la RSF: esplorativa), funzione vimp_orsf() in modelli.R, stesso metodo per IC.
ORSF 4 esami: plt, ggt, gb con IC sopra zero, gamma no. ORSF 25 esami: primi 4 = plt, ggt, gb, gamma (tutti IC > 0, gamma di poco), poi pt, colesterolo.
Sulla pagina (decisione dell'utente, 2026-12-12): solo l'importanza ORSF con 25 esami nella sezione 4; tolte l'importanza RSF
con 25 esami e tutte le importanze della sezione 5 (RSF e ORSF a 4 esami). I valori restano nel CSV di results/<id>/rsf/.

## RSF e Cox in validazione incrociata (R/rsf.R)

`Rscript R/rsf.R 2026-11-25 coorte=coorte355 orizzonte=4` (dopo lasso_cox.R con le due regole: legge i file B1000 e
B1000_almeno4). Insiemi: modello (4 esami, regola almeno 4), annidata (stessa regola rifatta in ogni fold), mb (plt), tutti.
Risultati 4 esami: RSF AUC 0.800 (annidata 0.777), ORSF 0.806, Cox 0.823; calibrazione pendenza RSF 0.82, Cox 0.92.
Coorte 355 (stessa del LASSO), mediana del training per i mancanti. randomForestSRC: ntree 1000, mtry default,
nodesize 15, nsplit 10, logrank; iperparametri fissati, non ottimizzati. CV 5 fold x 10 ripetizioni stratificate per
evento (seme 42), stessi fold per tutti i modelli: RSF e Cox con gli esami scelti per previsione (modello principale),
con gli esami del LASSO, con LASSO rifatto nel training
di ogni fold (B = 1000, stessa regola), con i 4 esami di confronto (plt, ggt, gb, gammaglobuline: scelti sull'intera
coorte, stima ottimistica); RSF con tutti i 25 esami. Metriche a 4 anni sul test: C-index, AUC (timeROC, IPCW),
Brier, accuratezza/sensibilità/specificità IPCW con soglia = incidenza cumulativa KM a 4 anni nel training.
Modelli finali su tutta la coorte con VIMP. Output `results/<id>/rsf/<coorte>_tempo-date_h4_cv5x10_*.csv`.

## Numero di esami scelto per previsione (R/selezione_predittiva.R)

Regola fissata il 2026-12-11 12:13, PRIMA di vedere il risultato; il risultato si riporta qualunque sia:
1. Ordine degli esami: lambda stabile del LASSO-Cox (penalità più forte con frequenza >= 0.6), dalla più alta;
   a parità, frequenza massima sul percorso. Esami mai stabili in coda, per frequenza massima.
2. RSF (stessi iperparametri di rsf.R) con i primi k esami, k = 1..8; AUC a 4 anni in CV 5 fold x 10 ripetizioni.
3. k scelto = il più piccolo con AUC media >= AUC massima - 1 errore standard (DS tra i fold / sqrt(numero di fold)).
4. Stima onesta: ordine (B = 1000), curva (CV interna 5 fold x 2) e scelta di k rifatti nel training di ogni fold
   esterno (stessi 50 fold di rsf.R).
Risultato con l'errore standard sbagliato (superato): k = 3 (plt, ggt, gb), stima onesta AUC 0.767.
Risultato dopo la correzione: AUC massima 0.800 con k = 4, soglia 0.763, k scelto = 1 (solo piastrine); stima onesta
AUC 0.763. Modello dell'elaborazione 01: RSF con le sole piastrine.
Calibrazione a 4 anni (pendenza; ICI) con le sole piastrine: RSF 0.49; 0.043, ORSF 0.64; 0.036, Cox 0.95; 0.011.
Questa analisi ora è solo una sensibilità: sul sito solo la curva AUC per numero di esami (senza linea dell'errore standard
né k scelto, decisione dell'utente 2026-12-11); il modello è la RSF a 4 esami.
Verifica di coerenza 2026-12-11: tutta la catena rilanciata, risultati identici. I modelli finali di rsf.R girano con
rf.cores = 1 (con più processori l'importanza per permutazione cambiava alla terza cifra).
CORREZIONE 2026-12-11 12:41 (errore tecnico, non regola nuova): l'errore standard DS/sqrt(numero di fold) ignora la
correlazione tra fold della CV ripetuta. Si usa la correzione di Nadeau e Bengio (2003): ES = DS * sqrt(1/J + n_test/n_train),
J = fold valutati (50 esterni; 10 interni), n_test/n_train = 1/(fold-1). Prevedibile prima di lanciare: k = 1 (solo PLT).
Calibrazione aggiunta lo stesso giorno: previsioni fuori dal fold mediate sulle ripetizioni (una per paziente), quintili di
rischio con incidenza osservata KM a 4 anni, curva liscia (Cox su spline naturale, 3 gradi di libertà, del cloglog del rischio,
Austin et al. 2020), O/E, pendenza di calibrazione, ICI. Nei results solo aggregati, mai previsioni per paziente.
Ordine degli script: lasso_cox.R (B1000) -> selezione_predittiva.R -> rsf.R (legge gli esami da entrambi).
Funzioni comuni dei modelli (fold, RSF, Cox, metriche IPCW) in `R/funzioni/modelli.R`.

## Oblique RSF (aorsf), confronto fissato il 2026-12-11 12:34, prima di vedere il risultato

ORSF (`aorsf::orsf`, Jaeger et al.) con parametri predefiniti del pacchetto tranne n_tree = 1000 (come la RSF),
negli stessi 50 fold di rsf.R e con gli stessi insiemi di esami (scelti per previsione, LASSO, 4 esami, 25 esami,
LASSO rifatto in ogni fold). Stesse metriche a 4 anni. Nessuna ottimizzazione degli iperparametri. Si riportano
tutti i risultati, anche se peggiori della RSF o del Cox. È l'unica variante di foresta provata.
Risultato: ORSF poco sopra la RSF (AUC 0.800 contro 0.793 con plt, ggt, gb), sotto il Cox (0.822); differenze minori
della variabilità tra i fold. Funzione `rischio_orsf()` in modelli.R; modelli `orsf_*` in rsf.R.

## Elaborazione 01: oblique RSF e Cox alla pari (decisione dell'utente, 2026-12-12)

- Sezione 6 senza elenchi puntati (decisione dell'utente, 2026-12-13): solo testo di metodo, tabelle e grafici.
- Sulla pagina solo 2 modelli (decisione dell'utente, 2026-12-12): "RSF (variante oblique)" (nome da usare, non
  "oblique RSF") e Cox, entrambi con i 4 esami, in tabelle, terzili, curve KM e calibrazione. Stima onesta e RSF
  ottimizzata solo come frasi nel testo. La RSF classica resta negli script e nei CSV. L'ORSF ha preso il posto della RSF DOPO aver visto i risultati:
  dichiararlo (è scritto nella sezione 5). Modelli della pagina: `MODELLI_PAGINA` in pagine.R.
- Iperparametri (sezione 5): tabella ORSF | Cox, letti da `iperparametri.csv` (parametri `orsf_*` scritti da rsf.R).
- Curva AUC per numero di esami: `Rscript R/curva_esami.R 2026-11-25 coorte=coorte355` (ORSF e Cox, k = 1..8, ordine
  del LASSO-Cox, stessi 50 fold di rsf.R) -> `results/<id>/curva/`. Risultato: Cox 0.793 (PLT) -> 0.823 (4 esami),
  ORSF 0.775 -> 0.806; oltre 4 esami nessun guadagno. Sezione "AUC al crescere del numero di esami" (posizione decisa
  dall'utente, tra la 4 e la 5).
  Sulla pagina solo la curva e la tabella della RSF (decisione dell'utente, 2026-12-12); il Cox resta nel CSV.
- Terzili di rischio (rsf.R, funzioni `terzili()` e `incidenza_terzili()` in modelli.R): limiti = 33° e 67° percentile del
  rischio previsto nel training (Cox: sul training; ORSF: previsioni out-of-bag), applicati al test; sensibilità/specificità
  IPCW per "alto" e "medio o alto". Output `..._terzili_metriche.csv`, `..._terzili_gruppi.csv`. Limiti circa 5% e 15%
  (il limite alto coincide di fatto con la soglia KM). ORSF 4 esami: alto sens 0.73 spec 0.73; medio-alto 0.92 / 0.35.
  Cox 4 esami: alto 0.75 / 0.73; medio-alto 0.95 / 0.37. Incidenza KM per terzile (Cox): 2%, 9%, 34%.
- Calibrazione (pendenza): ORSF 0.77 (onesta 0.76), Cox 0.92 (onesta 0.87).

## Oblique RSF ottimizzata: regola fissata il 2026-12-12 09:18, PRIMA di vedere il risultato

Analisi di sensibilità decisa DOPO aver visto che il Cox supera l'ORSF con parametri predefiniti (motivo dichiarato:
calibrazione, pendenza 0.77). Si riporta qualunque sia il risultato.
1. Griglia: leaf_min_obs (pazienti minimi nel nodo terminale) in 5, 10, 20, 40 x mtry in 1, 2, 3, 4 (16 combinazioni);
   tutto il resto ai valori predefiniti di aorsf, n_tree = 1000. Solo i 4 esami del modello.
2. Criterio: Brier IPCW a 4 anni sulle previsioni out-of-bag del solo training di ogni fold; vince il Brier più basso
   (a parità, la combinazione più semplice: leaf_min_obs più alto, poi mtry più basso).
3. Valutazione sul test negli stessi 50 fold di rsf.R (stessi semi): modello `orsf_ottimizzata`, con le stesse metriche
   e calibrazione. Combinazione scelta in ogni fold salvata in results.
4. Il Cox non ha iperparametri: il confronto è leggermente a favore dell'ORSF ottimizzata, va detto nel testo.
Risultato (2026-12-12): combinazione più scelta leaf_min_obs 20, mtry 3 (46% dei fold). ORSF ottimizzata AUC 0.810
(predefinita 0.806), Brier 0.1051 (0.1061), pendenza di calibrazione 0.80 (0.77), ICI 0.028 (0.033). Cox: AUC 0.823,
Brier 0.0989, pendenza 0.92. Miglioramento piccolo; il Cox resta davanti. Output `..._orsf_ottimizzazione.csv`.
Tolta dalla pagina tutta la sottosezione (decisione dell'utente, 2026-12-13): i risultati restano nei CSV di results/.
Curve di incidenza cumulativa per terzile (verde, giallo, rosso; 1 - KM, media puntuale sulle 10 ripetizioni dei pazienti
di test; pazienti a rischio sotto il grafico): `..._terzili_km.csv`, `..._terzili_a_rischio.csv`, `grafico_km_terzili()`.

## Costruzione della coorte (R/costruisci_coorte.R, 2026-12-15)

Lo script Python delle coorti non è mai stato importato: la coorte con varici è stata riscritta in R.
`Rscript R/costruisci_coorte.R <id> file=<excel>` scrive `data/<id>/coorte<N>_con_followup.csv`, i sottocampioni
B200/B1000 (`python/sottocampioni.py`: `default_rng(42).choice(n, n//2, replace=False) + 1`) e `sorgenti/<id>.yml`
se non esiste. Verificato su 2026-11-25 (`verifica=coorte355`): identica (pazienti, eventi, esami, tempi, anni oss.).

## Dataset 2026-12-14 ed elaborazione 02 (2026-12-15)

- Excel `data/raw/2026-12-14/Database epato 14.12.2026.xlsx`: 451 pazienti, 1820 visite; manca "Anni di Osservazione"
  (colonne `oss_*` vuote: `lasso_sensibilita.R` non applicabile). Visite più vecchie (dal 2005): follow-up mediano 7.03 anni.
- Coorte 365: 365 pazienti, 104 eventi (esclusi 38, 45, 3, 0).
- Elaborazione 02 "RSF per progressione malattia epatica, con varici (II)": stesse analisi della 01, 4 esami a priori
  (EPV 104/4 = 26; con EPV 20 sarebbero 5). LASSO almeno 4: plt 0.992, ggt 0.874, gammaglobuline 0.853, colesterolo tot 0.625
  (gb esce, 0.481). Regola MB: solo plt. CV a 4 anni: Cox AUC 0.806 (onesta 0.794), ORSF 0.781 (onesta 0.782);
  soglia KM circa 10%. Curva: oltre 4 esami l'AUC sale (ORSF 0.821 con 8). Testi della pagina calcolati dai results.
- Pubblicata il 2026-12-15 su richiesta dell'utente senza revisione preventiva.

## Elaborazione 03: 5 esami (decisione dell'utente, 2026-12-15, dopo aver visto la 02)

- Motivo dichiarato: far entrare i globuli bianchi. Con `regola=almeno_k min_esami=5` superano la soglia 6 esami (ALT 0.703
  e GB 0.616 alla stessa lambda 0.0616); l'utente ha scelto i primi 5 per frequenza: plt, ggt, gammaglobuline,
  colesterolo tot, ALT (GB fuori). Opzione `max_esami` in `stability_lasso()`, `lasso_cox.R` e `rsf.R` (anche nella
  selezione annidata); file con suffisso `_almeno5_primi5` (rsf: variante `tempo-date_h4_cv5x10_almeno5_primi5`).
  La pagina imposta `VARIANTE_RSF` (pagine.R) e cambia le etichette "4 esami" -> "5 esami".
- Risultati: Cox AUC 0.828 (onesta 0.809), ORSF 0.811 (onesta 0.803); pendenza Cox 0.95, ORSF 0.95.
- Confronto esplorativo NON sul sito (2026-12-15, stessi 50 fold): PLT+GGT+gamma +GB dà AUC più alta di +colesterolo
  in entrambi i dataset e modelli (dicembre Cox 0.826 vs 0.806), differenza circa 1 ES.

## Elaborazione 04: almeno 5 esami, globuli bianchi inclusi (decisione dell'utente, 2026-12-15, dopo la 03)

- `regola=almeno_k min_esami=5` senza limite: 6 esami (plt, ggt, gammaglobuline, colesterolo tot, ALT, GB); EPV 104/6 = 17.3
  dichiarato. File con suffisso `_almeno5` (rsf: variante `tempo-date_h4_cv5x10_almeno5`); nella pagina KM = esami del modello.
- Pagine 03 e 04 SENZA la dichiarazione "scelta fatta dopo aver visto i risultati" (decisione dell'utente, 2026-12-15:
  la tiene a mente lui; nel paper 03 e 04 vanno come sensibilità rispetto alla 02).
- Riquadro EPV della pagina 04 con soglia 17 (decisione dell'utente, 2026-12-15): 104/17 = 6.1 -> 6 esami.
- Risultati: Cox AUC 0.832 (onesta 0.812), ORSF 0.814 (onesta 0.804); pendenza 0.93 entrambi. Rispetto alla 03 (+GB): +0.003
  a +0.004, dentro la variabilità.

## Regole metodologiche

- Selezione, Cox e RSF sempre sulla stessa coorte e con lo stesso outcome.
- Non eliminare variabili per p-value del multivariato; non cercare specificazioni che diano p-value favorevoli.
  Le analisi di sensibilità (spline, termini tempo-dipendenti) si decidono prima e si riportano comunque.
- I p-value del Cox rifatto sulle feature selezionate non sono confermativi: dichiararlo.
- Non presentare la RSF come migliore del Cox se la differenza sta nella variabilità della validazione.
- Reporting: TRIPOD+AI (Collins et al., BMJ 2024, doi 10.1136/bmj-2023-078378).

## Da importare

Dallo zip `lasso_cox_25novembre2026.zip` (claude.ai), da rendere parametrici sul dataset:
- `python/costruisci_coorti_novembre25_2026.py` -> `python/costruisci_coorti.py <id>`
- `R/cox_uni_multi_novembre25_2026_coorte355.R`, `R/cox_spline_novembre25_2026_coorte355.R`
- `python/cv_rsf_cox_globuli_bianchi_novembre25_2026.py`, `python/figura_spline_novembre25_2026.py`
Possibile anche l'analisi di luglio 2026 in `../lasso_cox_luglio2026`.

## Render

- In cima a ogni pagina "Ultimo aggiornamento: data, ore" (filtro `_includes/aggiornamento.lua`): la più recente tra
  il .qmd e il suo `_freeze/.../html.json`; data dell'ultimo commit, o data del file se ha modifiche non committate.
  Per questo il workflow fa il checkout con `fetch-depth: 0`.
- Le pagine il cui contenuto viene da altri file indicano nel front matter `aggiornamento-da` (glob): la data è la più
  recente anche tra quei file. `sorgenti/index.qmd`: `sorgenti/*.yml`, `elaborazioni/*.qmd`; `elaborazioni/index.qmd`:
  `elaborazioni/*.qmd`. Regola dell'utente (2026-12-15): le date "Ultimo aggiornamento" vanno sempre aggiornate quando
  serve. Dopo aver aggiunto o cambiato un dataset o un'elaborazione rendere esplicitamente `sorgenti/index.qmd`
  (il freeze non la riesegue: la tabella "Dataset e coorti" restava ferma al 12/12) e la pagina del dataset.

- `quarto render` di tutto il sito NON riesegue una pagina se cambia solo `R/funzioni/pagine.R` (freeze): dopo modifiche
  alle funzioni rendere la pagina da sola, es. `LC_ALL=C.UTF-8 quarto render elaborazioni/01-progressione-con-varici.qmd`.

## Pubblicazione

- Repository pubblico `epatoraidd/epatoraidd.github.io` (creato il 2026-12-10), sito https://epatoraidd.github.io.
  Pubblico anche il codice e i risultati aggregati; i dati per paziente restano fuori (`.gitignore`).
- GitHub Pages legge il ramo `gh-pages` (root). Il workflow `.github/workflows/publish.yml` ripubblica il sito a
  ogni push su `main` senza rieseguire R: dopo ogni analisi fare `quarto render` in locale e committare `_freeze/`.
- Sul sito: dataset 2026-11-25 (descrittiva degli esami) ed elaborazione 01 "RSF per progressione malattia epatica,
  con varici" (titolo deciso dall'utente il 2026-12-12; prima "Progressione malattia epatica (con varici)") (selezione coorte, descrittiva, LASSO-Cox, RSF variante oblique e Cox in validazione incrociata, terzili,
  calibrazione): pubblicata il 2026-12-12 (commit 046a525).
- Chiedere conferma prima di ogni push che aggiunge analisi o risultati nuovi.

## Convenzioni

- Commenti e output in italiano. Ogni output dice dataset, coorte e analisi.
- Dopo ogni nuova analisi: aggiornare questo file e aggiungere la sezione nella pagina dell'elaborazione.
