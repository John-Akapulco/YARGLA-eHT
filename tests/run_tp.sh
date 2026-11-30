#!/usr/bin/env bash
# Test de non-régression des fiches TP (examples/*/TP.md).
#
# Lance les commandes de chaque fiche sur une copie des exemples (rien n'est écrit dans le dépôt),
# puis compare les résultats aux valeurs des corrigés « Pour l'enseignant » (tests/check_tp.py).
#
#   tests/run_tp.sh [DOSSIER]        DOSSIER : dossier de travail (défaut : dossier temporaire)
#
# Variables : EHT_PYTHON (Python avec ASE et numpy), EHT_BIND (exécutable bind), comme pour eht-run.
# Durée : environ 1 minute. Code de sortie 0 si toutes les valeurs sont conformes.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="${1:-$(mktemp -d "${TMPDIR:-/tmp}/eht_tp.XXXXXX")}"
mkdir -p "$work"
work="$(cd "$work" && pwd)"
PY="${EHT_PYTHON:-python3}"
if [[ -n "${EHT_BIND:-}" ]]; then BIND="$EHT_BIND"
elif type -P bind >/dev/null; then BIND="$(type -P bind)"
else BIND="$HOME/codes/yaehmop/tightbind/build/bind"; fi
export EHT_PYTHON="$PY" EHT_BIND="$BIND"
[[ -x "$BIND" ]] || { echo "bind introuvable ($BIND) : export EHT_BIND=..." >&2; exit 2; }
[[ -x "$root/bin/yargla-eht" ]] || { echo "yargla-eht non compilé : make" >&2; exit 2; }

# copie des seules entrées des fiches (pas de résultats d'anciens calculs)
rm -rf "$work/examples"
(cd "$root" && find examples -type f \( -name '*.POSCAR' -o -name '*.parms' -o -name '*.bind' -o -name '*.md' \) \
   -not -path '*_eht/*') | while read -r f; do mkdir -p "$work/$(dirname "$f")"; cp "$root/$f" "$work/$f"; done
ln -sfn "$root/bin" "$work/bin"
ln -sfn "$root/scripts" "$work/scripts"
echo "Dossier de travail : $work"

R=(../../scripts/eht-run --no-open --csv)
run() {   # run ÉTIQUETTE commande... : journal dans ÉTIQUETTE.log
  local tag="$1"; shift
  if "$@" > "$tag.log" 2>&1; then echo "  $tag : ok"
  else echo "  $tag : ÉCHEC (voir $PWD/$tag.log)"; tail -5 "$tag.log"; exit 1; fi
}

echo "Calculs des fiches :"
cd "$work/examples/01_chaine_H"
run TP1_1A  bash -c "'$BIND' H_chaine.bind && ../../bin/yargla-eht H_chaine.bind -smear gauss -sigma 0.1"
run TP1_2A  bash -c "'$BIND' H_chaine_2A.bind && ../../bin/yargla-eht H_chaine_2A.bind -smear gauss -sigma 0.3"
cd "$work/examples/02_fluor_cubique"
run TP2     "${R[@]}" -v "-smear gauss -sigma 0.3 -fatorb" F_cubique.POSCAR --kmesh 25 25 25 --pdos orbital --rcut 2.1 --cohp
cd "$work/examples/03_diamant"
run TP3     "${R[@]}" -v "-smear gauss -sigma 0.3" diamant.POSCAR --kmesh 20 20 20 --cohp
cd "$work/examples/04_sodium"
run TP4     "${R[@]}" -v "-smear gauss -sigma 0.3" Na_cc.POSCAR --kmesh 20 20 20 --params Na_PBE.parms --cohp
run TP4_std "${R[@]}" -n Na_std -v "-smear gauss -sigma 0.3" Na_cc.POSCAR --kmesh 20 20 20 --cohp
cd "$work/examples/05_silicium"
run TP5     "${R[@]}" -n Si -v "-smear gauss -sigma 0.3" Si.POSCAR --kmesh 20 20 20 --params Si_HSE06.parms --cohp
run TP5_std "${R[@]}" -n Si_std -v "-smear gauss -sigma 0.3" Si.POSCAR --kmesh 20 20 20 --cohp
cd "$work/examples/06_graphite"
run TP6     "${R[@]}" -v "-smear gauss -sigma 0.3 -fatorb" graphite.POSCAR --kmesh 25 25 25 --params C_graphite_PBE.parms --pdos orbital --cohp
run TP6_std "${R[@]}" -n graphite_std -v "-smear gauss -sigma 0.3 -fatorb" graphite.POSCAR --kmesh 25 25 25 --pdos orbital --cohp

echo
echo "Comparaison aux corrigés :"
"$PY" "$root/tests/check_tp.py" "$work/examples"
