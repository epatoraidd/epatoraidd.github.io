"""Sottocampioni per la stability selection del LASSO-Cox.

Ogni riga e' un sottocampione di meta' dei pazienti (indici da 1, nell'ordine del file della coorte),
generato con numpy.random.default_rng(42).choice(n, n // 2, replace=False) + 1, come nei file originali
del dataset 2026-11-25 (verificato: B = 200 e B = 1000 identici).

Uso (dalla cartella principale): python3 python/sottocampioni.py <n_pazienti> <B> <file_csv>
Lo chiama R/costruisci_coorte.R.
"""
import csv
import sys

import numpy as np

n, B, uscita = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rng = np.random.default_rng(42)
with open(uscita, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow([f"p{i + 1}" for i in range(n // 2)])
    for _ in range(B):
        w.writerow(rng.choice(n, n // 2, replace=False) + 1)
print(f"{B} sottocampioni di {n // 2} pazienti su {n} -> {uscita}")
