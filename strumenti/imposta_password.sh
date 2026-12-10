#!/usr/bin/env bash
# Genera _includes/password.html dalla password scritta in .password_sito (prima riga; file NON su git).
# Nel repository finisce solo l'impronta SHA-256 della password, non la password.
# Uso (dalla cartella principale):  bash strumenti/imposta_password.sh  &&  quarto render
set -euo pipefail
cd "$(dirname "$0")/.."
[ -s .password_sito ] || { echo "Manca .password_sito (una riga con la password)"; exit 1; }
PW=$(head -n1 .password_sito | tr -d '\r\n')
[ ${#PW} -ge 8 ] || { echo "Password troppo corta (minimo 8 caratteri)"; exit 1; }
HASH=$(printf '%s' "$PW" | sha256sum | cut -d' ' -f1)
LOGO=""
for f in immagini/logo.svg immagini/logo.png immagini/logo.jpg; do [ -f "$f" ] && { LOGO="$f"; break; }; done
sed -e "s|@@HASH@@|$HASH|" -e "s|@@LOGO@@|$LOGO|" _includes/password.template.html > _includes/password.html
echo "Scritto _includes/password.html (logo: ${LOGO:-nessuno}). Ora: quarto render"
