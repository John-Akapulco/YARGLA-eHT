#!/usr/bin/env bash
# Mise à jour de YARGLA-eHT sur le serveur (utilisateur de service), puis redémarrage (en root ou avec sudo).
#   ~/YARGLA-eHT/deploy/mise_a_jour.sh && sudo systemctl restart yargla-eht
# Le redémarrage déconnecte les utilisateurs (sessions en mémoire) : le faire en dehors des séances.
set -euo pipefail
cd ~/YARGLA-eHT
avant=$(git rev-parse --short HEAD)
git pull --ff-only
make
~/venv/bin/pip install -q -r scripts/requirements.txt pymatgen "spglib>=2.6,<2.7"
echo "mis à jour : $avant -> $(git rev-parse --short HEAD) ; redémarrez : sudo systemctl restart yargla-eht"
