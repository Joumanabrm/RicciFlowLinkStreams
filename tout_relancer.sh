#!/usr/bin/env bash
# Relance toutes les experiences sur une seule machine, puis chronometre un
# echantillon une methode a la fois.
#
#   phase 1 : tout, reparti sur N calculs en parallele (resultats complets,
#             durees indicatives car les calculs se partagent la machine) ;
#   phase 2 : un echantillon lance un par un (durees comparables entre methodes).
#
# Usage (dans tmux, depuis la racine du depot, .venv actif) :
#   bash tout_relancer.sh
# Variables facultatives :
#   MOSAIC=~/martin/datasets/MOSAIC  dossier des instances de Martin
#   N=8                              nombre de calculs en parallele en phase 1
#   SORTIE=sorties/complet           dossier de sortie
#   DRY=1                            affiche les calculs prevus sans les lancer
#
# Chaque calcul ecrit dans son propre dossier et son propre journal. Les scripts
# de la piste B, de la grille de Martin et de LAGO reprennent la ou ils se sont
# arretes : relancer la commande apres une coupure ne refait que ce qui manque.

set -u
cd "$(dirname "$0")"
MOSAIC="${MOSAIC:-$HOME/martin/datasets/MOSAIC}"
N="${N:-8}"
SORTIE="${SORTIE:-sorties/complet}"
P1="$SORTIE/phase1"
P2="$SORTIE/phase2_chrono"
mkdir -p "$P1/logs" "$P2/logs"

python -c "import lago" 2>/dev/null || { echo "dcd-lago manquant : pip install dcd-lago"; exit 1; }
[ -d "$MOSAIC" ] || { echo "dossier des instances de Martin introuvable : $MOSAIC"; exit 1; }

X=experiences
J="$P1/jobs.txt"
: > "$J"
job() {   # job <nom> <commande...>
    local nom="$1"; shift
    echo "$* --sortie $P1/$nom > $P1/logs/$nom.txt 2>&1" >> "$J"
}

# les plus longs d'abord, pour que la fin de la phase 1 ne depende pas d'un seul calcul
job reels_HSD13      python $X/sociopatterns_reels.py --jeux HSD13 --processus 1 --figures $P1/fig_HSD13
for g in 0 1 2 3 4; do
    job nos_B_chev_g$g   python $X/piste_b_complement.py --piste-b --scenarios chevauchement --graines $g
    job nos_A_chev_g$g   python $X/mosaic_piste_a.py --scenarios chevauchement --graines $g --processus 1 --figures $P1/fig_nos_chev_g$g
done
job reels_HSD12      python $X/sociopatterns_reels.py --jeux HSD12 --processus 1 --figures $P1/fig_HSD12
job reels_InVS15     python $X/sociopatterns_reels.py --jeux InVS15 --processus 1 --figures $P1/fig_InVS15
job reels_HSD11      python $X/sociopatterns_reels.py --jeux HSD11 --processus 1 --figures $P1/fig_HSD11
job reels_InVS13     python $X/sociopatterns_reels.py --jeux InVS13 --processus 1 --figures $P1/fig_InVS13
for w in 3 15 45 180; do
    job lago_reels_w$w python $X/lago_comparaison.py --banc lycees --jeux HSD11 HSD12 HSD13 InVS13 InVS15 --omega $w
done
for g in 0 1 2 3 4; do
    job nos_A_part_g$g   python $X/mosaic_piste_a.py --scenarios partition --graines $g --processus 1 --figures $P1/fig_nos_part_g$g
    job nos_B_part_g$g   python $X/piste_b_complement.py --piste-b --scenarios partition --graines $g
done
job variantes_nos    python $X/piste_b_variantes.py --banc nos
job variantes_chev   python $X/piste_b_variantes.py --banc nos_chevauchement --variantes coupe_courbure coupe_courbure_normalisee coupe_courbure_k2 coupe_courbure_k10
job variantes_martin python $X/piste_b_variantes.py --banc martin --donnees $MOSAIC
for phis in "0p1" "0p2 0p3" "0p4 0p5 0p6" "0p7 0p8 0p9"; do
    job martin_$(echo $phis | tr ' ' _) python $X/mosaic_martin.py --donnees $MOSAIC --phis $phis --methodes piste_A piste_B louvain lscpm
done
job indicateur       python $X/piste_b_indicateur.py --donnees $MOSAIC
job auto_reels       python $X/piste_b_auto_reels.py
for w in 2 10 50 200; do
    job lago_martin_w$w python $X/lago_comparaison.py --banc martin --donnees $MOSAIC --omega $w
    job lago_nos_w$w    python $X/lago_comparaison.py --banc nos --omega $w
done

[ "${DRY:-0}" = 1 ] && { cat "$J"; exit 0; }
echo "== phase 1 : $(wc -l < "$J") calculs, $N en parallele ($(date '+%d/%m %H:%M'))"
xargs -P "$N" -d '\n' -I CMD bash -c CMD < "$J"
echo "== phase 1 terminee ($(date '+%d/%m %H:%M'))"

# ------------------------------------------------------------------ phase 2
# un calcul a la fois : memes conditions pour toutes les methodes
chrono() {   # chrono <nom> <commande...>
    local nom="$1"; shift
    local t0=$(date +%s)
    "$@" --sortie "$P2/$nom" > "$P2/logs/$nom.txt" 2>&1
    echo "$nom,$(( $(date +%s) - t0 ))" >> "$P2/durees_totales.csv"
    echo "   $nom : $(( $(date +%s) - t0 )) s"
}
echo "calcul,duree_totale_s" > "$P2/durees_totales.csv"
echo "== phase 2 : chronometrage un par un ($(date '+%d/%m %H:%M'))"
chrono martin_echantillon python $X/mosaic_martin.py --donnees $MOSAIC --phis 0p2 0p6 --runs 1 2 --methodes piste_A piste_B louvain lscpm
chrono lago_nos_echantillon python $X/lago_comparaison.py --banc nos --omega 10
chrono nos_A_et_references python $X/mosaic_piste_a.py --scenarios partition --graines 0 --processus 1 --figures $P2/fig_nos
chrono nos_B python $X/piste_b_complement.py --piste-b --scenarios partition --graines 0
chrono nos_B_coupe_directe python $X/piste_b_variantes.py --banc nos --variantes coupe_courbure coupe_courbure_k2
chrono HSD11_toutes_methodes python $X/sociopatterns_reels.py --jeux HSD11 --processus 1 --figures $P2/fig_HSD11
chrono HSD11_lago python $X/lago_comparaison.py --banc lycees --jeux HSD11 --omega 3
echo "== tout est termine ($(date '+%d/%m %H:%M')) : resultats dans $SORTIE"
grep -l -i "traceback\|error\|killed" "$P1"/logs/*.txt "$P2"/logs/*.txt 2>/dev/null \
    | sed 's/^/   journal avec erreur : /' || true
