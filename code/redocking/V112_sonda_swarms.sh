#!/usr/bin/env bash
# V112 - sonda quais parametros do LightDock controlam o numero de swarms
#        no braco montado.  (versao 2)
#
# Correcoes sobre a v1: cada teste roda num subdiretorio proprio, entao nao
# ha limpeza por glob que possa derrubar o diretorio de trabalho; e o numero
# de swarms e contado pelos diretorios swarm_* criados, porque a linha
# "Number of calculated swarms" so aparece quando ha restraints.
#
# So roda lightdock3_setup.py. NAO roda docking.
#
# Uso:
#   bash V112_sonda_swarms.sh /home/juan/redocking_2026

set -uo pipefail

BASE="${1:?uso: bash V112_sonda_swarms.sh <dir_do_V109>}"
SONDA="$BASE/sonda_swarms"
ALVO=20
SEED=324324

[[ -d "$BASE/entradas" ]] || { echo "ERRO: $BASE/entradas ausente."; exit 1; }
command -v lightdock3_setup.py >/dev/null || { echo "ERRO: ative o conda ppdock."; exit 1; }

rm -rf "$SONDA"; mkdir -p "$SONDA"

echo "=============================================================================="
echo "V112 - sonda de swarms (so setup, sem docking)"
echo "=============================================================================="
echo "receptor  : $(grep -c '^ATOM' "$BASE/entradas/vp1_montado.pdb") atomos"
echo "restraints: $(wc -l < "$BASE/entradas/rst_vp1_ref.list") residuos de receptor"
echo "alvo      : $ALVO swarms  (densidade igual a do braco isolado)"
echo

N=0
testa() {
  local rotulo="$1"; shift
  N=$((N + 1))
  local D="$SONDA/t$(printf '%02d' $N)"
  mkdir -p "$D"
  cp "$BASE/entradas/vp1_montado.pdb"  "$D/receptor.pdb"
  cp "$BASE/entradas/dat.pdb"          "$D/ligand.pdb"
  cp "$BASE/entradas/rst_vp1_ref.list" "$D/restraints.list"

  local ok=0
  ( cd "$D" && lightdock3_setup.py receptor.pdb ligand.pdb \
        --noxt --noh --now --seed_points "$SEED" "$@" > setup.log 2>&1 ) && ok=1

  # contar pelos diretorios criados: a linha do log so sai com restraints
  local n_dir n_log
  n_dir=$(find "$D" -maxdepth 1 -type d -name 'swarm_*' 2>/dev/null | wc -l)
  n_log=$(grep -oP 'Number of calculated swarms is \K[0-9]+' "$D/setup.log" 2>/dev/null | tail -1)

  if [[ "$ok" -eq 1 && "$n_dir" -gt 0 ]]; then
    printf "  %-44s %6s swarms  (log: %s)\n" "$rotulo" "$n_dir" "${n_log:--}"
  elif [[ "$ok" -eq 1 ]]; then
    printf "  %-44s %6s  (setup ok, sem swarm_*)\n" "$rotulo" "0"
  else
    printf "  %-44s %6s\n" "$rotulo" "FALHOU"
    tail -4 "$D/setup.log" 2>/dev/null | sed 's/^/        /'
  fi
}

echo "--- A. sem restraints de receptor ---"
testa "--swarms $ALVO"   --swarms "$ALVO"
testa "--swarms 50"      --swarms 50
testa "automatico"

echo
echo "--- B. com os 272 restraints de receptor ---"
testa "--swarms $ALVO + rst"  --swarms "$ALVO" -rst restraints.list
for spr in 1 2 5; do
  testa "-spr $spr + rst"     -spr "$spr"      -rst restraints.list
done

echo
echo "--- C. combinacoes ---"
testa "--swarms $ALVO -spr 1 + rst" --swarms "$ALVO" -spr 1 -rst restraints.list

echo
echo "=============================================================================="
echo "Procuro a configuracao perto de $ALVO swarms SEM cortar a lista de 272"
echo "restraints - cortar seria escolher em que parte da cadeia A o docking"
echo "pode pousar, que e o vies que o braco montado existe para nao ter."
echo "Nenhum docking executado. Resultados em: $SONDA"
echo "=============================================================================="
