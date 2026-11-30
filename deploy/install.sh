#!/usr/bin/env bash
# Installation de YARGLA-eHT sur un serveur Linux (Debian 12 / Ubuntu 22.04 ou plus récent).
# À lancer SOUS L'UTILISATEUR DE SERVICE (ex. « yargla »), pas en root. Ce script ne touche qu'à son HOME :
#   ~/codes/yaehmop        YAeHMOP (bind), compilé
#   ~/YARGLA-eHT           ce dépôt, yargla-eht compilé
#   ~/venv                 Python avec ASE, pymatgen, spglib 2.6
#   ~/donnees/{calculs,utilisateurs}   données (à sauvegarder)
# Paquets système requis (une fois, par un administrateur) :
#   sudo apt install build-essential gfortran cmake git python3-venv
# Relançable : les étapes déjà faites sont sautées. Variables : ADMIN (login administrateur, défaut gfrapper),
# DEPOT (adresse du dépôt), BRANCHE (défaut main).
set -euo pipefail
ADMIN="${ADMIN:-gfrapper}"
DEPOT="${DEPOT:-https://github.com/John-Akapulco/YARGLA-eHT.git}"
BRANCHE="${BRANCHE:-main}"
YAEHMOP_COMMIT=4ded45bb                       # version testée
say() { printf '\n== %s\n' "$*"; }

[[ $(id -u) -ne 0 ]] || { echo "ne pas lancer en root : utilisez l'utilisateur de service" >&2; exit 1; }
for c in gcc gfortran cmake make git python3; do
  command -v "$c" >/dev/null || { echo "manque « $c » : sudo apt install build-essential gfortran cmake git python3-venv" >&2; exit 1; }
done

say "1/5 YAeHMOP (bind)"
if [[ ! -x ~/codes/yaehmop/tightbind/build/bind ]]; then
  mkdir -p ~/codes
  [[ -d ~/codes/yaehmop ]] || git clone https://github.com/greglandrum/yaehmop ~/codes/yaehmop
  git -C ~/codes/yaehmop checkout -q "$YAEHMOP_COMMIT"
  cmake -S ~/codes/yaehmop/tightbind -B ~/codes/yaehmop/tightbind/build -DCMAKE_BUILD_TYPE=Release
  cmake --build ~/codes/yaehmop/tightbind/build -j"$(nproc)"
fi
~/codes/yaehmop/tightbind/build/bind --help 2>&1 | head -1 || true

say "2/5 dépôt YARGLA-eHT"
[[ -d ~/YARGLA-eHT/.git ]] || git clone -b "$BRANCHE" "$DEPOT" ~/YARGLA-eHT
make -C ~/YARGLA-eHT

say "3/5 Python (ASE, pymatgen, spglib 2.6 : jamais 2.7, résultats faux)"
[[ -x ~/venv/bin/python ]] || python3 -m venv ~/venv
~/venv/bin/pip install -q --upgrade pip
~/venv/bin/pip install -q -r ~/YARGLA-eHT/scripts/requirements.txt pymatgen "spglib>=2.6,<2.7"
~/venv/bin/python -c "import ase, spglib, pymatgen; print('ASE', ase.__version__, '| spglib', spglib.__version__)"

say "4/5 dossiers de données"
mkdir -p ~/donnees/calculs ~/donnees/utilisateurs ~/sauvegardes
chmod 700 ~/donnees/utilisateurs ~/sauvegardes
grep -qx "$ADMIN" ~/donnees/utilisateurs/admins.txt 2>/dev/null || echo "$ADMIN" >> ~/donnees/utilisateurs/admins.txt

say "5/5 essai : un calcul de la chaîne H"
T=$(mktemp -d); cp ~/YARGLA-eHT/examples/01_chaine_H/H_chaine_2A.xyz "$T/"
( cd "$T" && EHT_PYTHON=~/venv/bin/python EHT_BIND=~/codes/yaehmop/tightbind/build/bind \
    ~/YARGLA-eHT/scripts/eht-run --no-open H_chaine_2A.xyz --format xyz >/dev/null ) && echo "calcul d'essai : conforme"
rm -rf "$T"

cat <<FIN

Installation terminée. Il reste (en root, voir deploy/README.md) :
  1. /etc/yargla-eht.env  (copier deploy/yargla-eht.env.example et le remplir)
  2. /etc/systemd/system/yargla-eht.service  (deploy/yargla-eht.service), puis
       systemctl daemon-reload && systemctl enable --now yargla-eht
  3. le proxy HTTPS (deploy/nginx-yargla-eht.conf ou deploy/apache-yargla-eht.conf)
  4. la sauvegarde quotidienne : crontab -e, ligne donnée dans deploy/sauvegarde.sh
Le premier compte créé avec le login « $ADMIN » sera administrateur.
FIN
