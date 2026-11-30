#!/usr/bin/env bash
# Sauvegarde quotidienne des données de YARGLA-eHT (comptes, réglages, fichiers et calculs des utilisateurs).
# crontab -e de l'utilisateur de service :
#   30 2 * * *  /home/yargla/YARGLA-eHT/deploy/sauvegarde.sh
# Garde 14 archives dans ~/sauvegardes ; copiez-les aussi ailleurs (service de sauvegarde de la DSI, rsync…).
set -euo pipefail
SRC="${SRC:-$HOME/donnees}"
DEST="${DEST:-$HOME/sauvegardes}"
GARDER="${GARDER:-14}"
mkdir -p "$DEST"; chmod 700 "$DEST"
f="$DEST/yargla-eht_$(date +%Y%m%d_%H%M).tar.gz"
tar -czf "$f" -C "$(dirname "$SRC")" "$(basename "$SRC")"
chmod 600 "$f"
tar -tzf "$f" >/dev/null                       # archive lisible
ls -1t "$DEST"/yargla-eht_*.tar.gz | tail -n +$((GARDER + 1)) | xargs -r rm -f
echo "sauvegarde : $f ($(du -h "$f" | cut -f1))"
