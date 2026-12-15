#!/usr/bin/env bash
# V113 - gera as poses das corridas JA CONCLUIDAS, sem refazer docking.  (v2)
#
# Correcao sobre a v1: lgd_top.py prefixa "lightdock_" ao nome que recebe,
# entao o argumento certo e receptor.pdb, nao lightdock_receptor.pdb.
# Como ferramentas diferentes do pacote divergem nisso, aqui as duas formas
# sao tentadas e o script diz qual funcionou, em vez de eu supor.
#
# NAO roda docking. NAO apaga gso_*.out. NAO toca em done.ok.
#
# Uso:
#   bash V113_gera_poses.sh /home/juan/redocking_2026 [N]

set -uo pipefail

BASE="${1:?uso: bash V113_gera_poses.sh <dir_do_V109> [N]}"
TOP="${2:-100}"

cd "$BASE" || exit 1
command -v lgd_top.py >/dev/null || { echo "ERRO: lgd_top.py nao esta no PATH. Ative o ppdock."; exit 1; }

echo "=============================================================================="
echo "V113 - geracao de poses (v2)"
echo "=============================================================================="
echo "base: $BASE    top-N: $TOP"
echo

TOTAL_OK=0; TOTAL_FALHA=0
for DIR in runs/*/; do
  RUN="$(basename "$DIR")"
  [[ -f "$DIR/done.ok" ]] || { echo "[pula] $RUN (sem done.ok)"; continue; }

  N_JA=$(find "$DIR" -maxdepth 1 -name 'top_*.pdb' 2>/dev/null | wc -l)
  if [[ "$N_JA" -ge "$TOP" ]]; then
    echo "[pula] $RUN ($N_JA poses ja presentes)"
    TOTAL_OK=$((TOTAL_OK + 1))
    continue
  fi

  echo "[gera] $RUN"
  FORMA=""
  (
    cd "$DIR" || exit 1
    [[ -f rank_by_scoring.list ]] || exit 1
    # forma 1: nomes originais (lgd_top.py prefixa sozinho)
    if lgd_top.py receptor.pdb ligand.pdb rank_by_scoring.list "$TOP" > top.log 2>&1; then
      echo "sem_prefixo" > .forma
    # forma 2: nomes ja processados
    elif lgd_top.py lightdock_receptor.pdb lightdock_ligand.pdb \
                    rank_by_scoring.list "$TOP" >> top.log 2>&1; then
      echo "com_prefixo" > .forma
    else
      echo "falhou" > .forma
    fi
  )
  FORMA="$(cat "$DIR/.forma" 2>/dev/null || echo falhou)"
  rm -f "$DIR/.forma"

  N=$(find "$DIR" -maxdepth 1 -name 'top_*.pdb' 2>/dev/null | wc -l)
  if [[ "$N" -gt 0 ]]; then
    EX="$DIR/top_1.pdb"
    CAD="$(grep '^ATOM' "$EX" 2>/dev/null | cut -c22 | sort -u | tr -d '\n ')"
    NAT="$(grep -c '^ATOM' "$EX" 2>/dev/null)"
    printf "       ok: %d poses (forma: %s) | top_1: %s atomos, cadeias '%s'\n" \
           "$N" "$FORMA" "$NAT" "$CAD"
    if [[ "$CAD" != *A* || "$CAD" != *0* ]]; then
      echo "       AVISO: esperava as cadeias 'A' e '0'. O V111 vai abortar."
    fi
    TOTAL_OK=$((TOTAL_OK + 1))
  else
    echo "       NENHUMA pose gerada (forma: $FORMA)"
    tail -6 "$DIR/top.log" 2>/dev/null | sed 's/^/         /'
    TOTAL_FALHA=$((TOTAL_FALHA + 1))
  fi
done

echo
echo "=============================================================================="
echo "corridas com poses: $TOTAL_OK    falhas: $TOTAL_FALHA"
echo "Nenhum gso_*.out foi tocado; nenhum docking foi reexecutado."
[[ "$TOTAL_OK" -gt 0 ]] && echo "Proximo: python3 V111_analisa_redocking.py $BASE"
echo "=============================================================================="
