#!/usr/bin/env bash
# Installation automatique de YARGLA-eHT (macOS ou Linux Debian/Ubuntu/Fedora).
#
#   git clone https://github.com/John-Akapulco/YARGLA-eHT.git
#   cd YARGLA-eHT && ./install.sh
#
# Ce que fait le script :
#   1. installe les outils de compilation (gfortran, cmake, compilateur C, python3, git) s'il en manque ;
#   2. clone et compile YAeHMOP  (-> bind)           dans  $YAEHMOP_DIR   [~/codes/yaehmop]
#   3. compile yargla-eht (Fortran)                   dans  ./bin/yargla-eht
#   4. crée un environnement Python ./.venv (ASE, numpy, matplotlib, spglib)
#   5. écrit ./eht-env.sh : à « sourcer » pour utiliser eht-run et eht-gui
#
# Variables : YAEHMOP_DIR (dossier de YAeHMOP), ASSUME_YES=1 (pas de question).
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
YAEHMOP_DIR="${YAEHMOP_DIR:-$HOME/codes/yaehmop}"
step() { printf '\n\033[1m== %s ==\033[0m\n' "$*"; }
die()  { printf '\033[31mErreur : %s\033[0m\n' "$*" >&2; exit 1; }

ask() {
  [[ "${ASSUME_YES:-0}" == 1 ]] && return 0
  read -r -p "$1 [O/n] " a; [[ -z "$a" || "$a" =~ ^[OoYy] ]]
}

# ---- 1. outils système ----------------------------------------------------
step "1/5  outils système"
need=()
for c in git cmake make cc gfortran python3; do command -v "$c" >/dev/null 2>&1 || need+=("$c"); done
if ((${#need[@]})); then
  echo "Manque : ${need[*]}"
  case "$(uname -s)" in
    Darwin)
      command -v brew >/dev/null 2>&1 || die "Homebrew absent. Installez-le (https://brew.sh) puis relancez ./install.sh"
      ask "Installer avec Homebrew (git cmake gcc python) ?" || die "installation annulée"
      brew install git cmake gcc python ;;   # gcc fournit gfortran
    Linux)
      ask "Installer avec le gestionnaire de paquets (sudo requis) ?" || die "installation annulée"
      if   command -v apt-get >/dev/null 2>&1; then sudo apt-get update && sudo apt-get install -y build-essential gfortran cmake git python3 python3-venv python3-pip
      elif command -v dnf     >/dev/null 2>&1; then sudo dnf install -y gcc gcc-gfortran make cmake git python3
      else die "gestionnaire de paquets non reconnu : installez git cmake make gcc gfortran python3 à la main"; fi ;;
    *) die "système non géré : installez git cmake make gcc gfortran python3 à la main" ;;
  esac
else
  echo "tout est déjà installé"
fi
for c in git cmake make cc gfortran python3; do command -v "$c" >/dev/null 2>&1 || die "$c reste introuvable"; done

# ---- 2. YAeHMOP (bind) ----------------------------------------------------
step "2/5  YAeHMOP (bind)"
if [[ ! -d "$YAEHMOP_DIR/.git" ]]; then
  mkdir -p "$(dirname "$YAEHMOP_DIR")"
  git clone https://github.com/greglandrum/yaehmop "$YAEHMOP_DIR"
fi
mkdir -p "$YAEHMOP_DIR/tightbind/build"
( cd "$YAEHMOP_DIR/tightbind/build" && cmake .. -DCMAKE_BUILD_TYPE=Release && make -j4 )
BIND="$YAEHMOP_DIR/tightbind/build/bind"
[[ -x "$BIND" ]] || die "bind n'a pas été compilé"
PARMS="$YAEHMOP_DIR/tightbind/eht_parms.dat"
[[ -f "$PARMS" ]] || die "eht_parms.dat introuvable"

# ---- 3. yargla-eht ----------------------------------------------------------
step "3/5  yargla-eht (Fortran)"
make -C "$here"
[[ -x "$here/bin/yargla-eht" ]] || die "yargla-eht n'a pas été compilé"

# ---- 4. Python ----------------------------------------------------------------
step "4/5  environnement Python (.venv)"
python3 -m venv "$here/.venv"
"$here/.venv/bin/python" -m pip install --upgrade pip
"$here/.venv/bin/python" -m pip install -r "$here/scripts/requirements.txt"
"$here/.venv/bin/python" -c "import ase, numpy, matplotlib, spglib; print('modules Python : ok')"

# ---- 5. environnement -----------------------------------------------------------
step "5/5  eht-env.sh"
cat > "$here/eht-env.sh" <<EOF
# Généré par install.sh : à utiliser avec   source $here/eht-env.sh
export EHT_BIND="$BIND"
export YAEHMOP_PARMS="$PARMS"
export EHT_PYTHON="$here/.venv/bin/python"
export PATH="$here/scripts:\$PATH"
EOF

cat <<EOF

Installation terminée.

Pour l'utiliser dans un terminal :
    source "$here/eht-env.sh"
    eht-gui                          # interface dans le navigateur (http://127.0.0.1:8765)
    eht-run examples/03_diamant/diamant.POSCAR

Pour que ce soit automatique à chaque terminal :
    echo 'source "$here/eht-env.sh"' >> ~/.zshrc      # ou ~/.bashrc
EOF
