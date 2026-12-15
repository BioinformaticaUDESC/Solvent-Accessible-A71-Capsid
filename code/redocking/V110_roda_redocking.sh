#!/usr/bin/env bash
# V110 - executa as 12 corridas do re-docking VP1-DAT.
#
# Nao sobrescreve run concluido (marcador done.ok + validacao de completude).
# Aborta antes de produzir qualquer pose se a CLI do LightDock instalado nao
# expuser os flags de que o pre-registro depende.
#
# Uso:
#   bash V110_roda_redocking.sh /home/juan/redocking_2026 [CORES]

set -euo pipefail

BASE="${1:?uso: bash V110_roda_redocking.sh <dir_do_V109> [cores]}"
CORES="${2:-$(nproc)}"
PASSOS=50
TOP_POSES=100     # fixado no pre-registro

cd "$BASE"
[[ -f plano_runs.tsv ]] || { echo "ERRO: plano_runs.tsv ausente. Rode o V109 antes."; exit 1; }
[[ -f MANIFESTO.tsv  ]] || { echo "ERRO: MANIFESTO.tsv ausente. Rode o V109 antes."; exit 1; }

echo "=============================================================================="
echo "V110 - re-docking VP1-DAT"
echo "=============================================================================="
echo "base  : $BASE"
echo "cores : $CORES"
echo "passos: $PASSOS"

# ---------------------------------------------------------------------------
# PREFLIGHT - descobrir a CLI em vez de supor
# ---------------------------------------------------------------------------
echo
echo "--- preflight: versoes ---"
python3 -c "import lightdock, sys; print('lightdock', getattr(lightdock,'__version__','?'))" 2>/dev/null \
  || echo "lightdock: versao nao exposta pelo pacote"
for exe in lightdock3_setup.py lightdock3.py lgd_rank.py lgd_generate_conformations.py; do
  command -v "$exe" >/dev/null || { echo "ERRO: $exe nao esta no PATH. Ative o conda ppdock."; exit 1; }
  echo "  ok  $exe  -> $(command -v "$exe")"
done
pip freeze > ambiente_pip.txt 2>/dev/null || true
conda env export > ambiente_conda.yml 2>/dev/null || true
echo "  ambiente registrado em ambiente_pip.txt / ambiente_conda.yml"

AJUDA_SETUP="$(lightdock3_setup.py --help 2>&1 || true)"
AJUDA_RUN="$(lightdock3.py --help 2>&1 || true)"

# flag de semente do SETUP (posicionamento de swarms/glowworms)
FLAG_SEED_SETUP=""
for f in --seed_points --seed -sp; do
  grep -qe "[[:space:]]$f[[:space:],=]" <<<"$AJUDA_SETUP" && { FLAG_SEED_SETUP="$f"; break; }
done
# flag de semente da OTIMIZACAO
FLAG_SEED_RUN=""
for f in --seed --seed_glowworm -s; do
  grep -qe "[[:space:]]$f[[:space:],=]" <<<"$AJUDA_RUN" && { FLAG_SEED_RUN="$f"; break; }
done
# flag de numero de swarms
FLAG_SWARMS=""
for f in --swarms -s; do
  grep -qe "[[:space:]]$f[[:space:],=]" <<<"$AJUDA_SETUP" && { FLAG_SWARMS="$f"; break; }
done
# flag de restraints
FLAG_RST=""
for f in --restraints -rst; do
  grep -qe "[[:space:]]$f[[:space:],=]" <<<"$AJUDA_SETUP" && { FLAG_RST="$f"; break; }
done

echo
echo "--- preflight: flags detectados ---"
printf "  semente (setup)  : %s\n" "${FLAG_SEED_SETUP:-NAO ENCONTRADO}"
printf "  semente (run)    : %s\n" "${FLAG_SEED_RUN:-NAO ENCONTRADO}"
printf "  swarms           : %s\n" "${FLAG_SWARMS:-NAO ENCONTRADO}"
printf "  restraints       : %s\n" "${FLAG_RST:-NAO ENCONTRADO}"

if [[ -z "$FLAG_SEED_SETUP" || -z "$FLAG_SEED_RUN" ]]; then
  cat <<'EOF'

ABORTADO. Nao achei o flag de semente em pelo menos um dos executaveis.

Isto nao e um detalhe: sem controle de semente as tres corridas de cada
condicao sao a mesma corrida, e a analise de recorrencia entre sementes -
que e o criterio central do pre-registro - nao mede nada.

Rode e me mande a saida:
    lightdock3_setup.py --help
    lightdock3.py --help
EOF
  exit 1
fi
if [[ -z "$FLAG_SWARMS" || -z "$FLAG_RST" ]]; then
  echo
  echo "ABORTADO: flag de swarms ou de restraints nao encontrado. Mesma coisa:"
  echo "me mande a saida de lightdock3_setup.py --help"
  exit 1
fi

echo
read -r -p "Os flags acima estao corretos para a sua versao? [s/N] " RESP
[[ "$RESP" == "s" || "$RESP" == "S" ]] || { echo "Abortado pelo operador."; exit 1; }

# ---------------------------------------------------------------------------
# EXECUCAO
# ---------------------------------------------------------------------------
mkdir -p runs
INICIO=$(date -Is)
echo
echo "--- execucao iniciada $INICIO ---"

tail -n +2 plano_runs.tsv | while IFS=$'\t' read -r RUN CTX BRACO SEED RECEPTOR LIGANTE SWARMS RST; do
  DIR="runs/$RUN"
  if [[ -f "$DIR/done.ok" ]]; then
    echo "[pula] $RUN  (done.ok presente)"
    continue
  fi
  echo
  echo "[roda] $RUN   contexto=$CTX braco=$BRACO seed=$SEED swarms=$SWARMS"
  rm -rf "$DIR"; mkdir -p "$DIR"
  cp "$RECEPTOR" "$DIR/receptor.pdb"
  cp "$LIGANTE"  "$DIR/ligand.pdb"
  [[ -n "$RST" ]] && cp "$RST" "$DIR/restraints.list"

  (
    cd "$DIR"
    ARGS=()
    if [[ "$CTX" == "montado" ]]; then
      # Sondado no V112: com restraints de receptor o LightDock IGNORA
      # --swarms e deriva o numero por -spr x n_restraints. Com os 272
      # restraints da cadeia A, -spr 1 da o piso de 272 swarms; --swarms 20
      # produzia 517 e estourava a memoria. Ver emenda 6e.
      ARGS+=(-spr 1)
    else
      ARGS+=("$FLAG_SWARMS" "$SWARMS")
    fi
    [[ -n "$RST" ]] && ARGS+=("$FLAG_RST" restraints.list)

    lightdock3_setup.py receptor.pdb ligand.pdb \
        --noxt --noh --now \
        "$FLAG_SEED_SETUP" "$SEED" \
        "${ARGS[@]}" > setup.log 2>&1

    lightdock3.py setup.json "$PASSOS" -c "$CORES" \
        "$FLAG_SEED_RUN" "$SEED" > run.log 2>&1

    # o numero real de swarms e o que o setup criou, nao o que foi pedido
    N_SW=$(find . -maxdepth 1 -type d -name 'swarm_*' | wc -l)
    lgd_rank.py "$N_SW" "$PASSOS" > rank.log 2>&1

    # lgd_top.py prefixa "lightdock_" sozinho: passar receptor.pdb, nao
    # lightdock_receptor.pdb (erro corrigido no V113)
    lgd_top.py receptor.pdb ligand.pdb rank_by_scoring.list "$TOP_POSES" \
        > top.log 2>&1 || echo "       AVISO: lgd_top.py falhou; ver top.log"
  )

  # validacao de completude ANTES do marcador: compara os gso_*.out com os
  # swarms que o setup realmente criou, que no braco montado nao e o numero
  # pedido na linha de comando
  N_SW=$(find "$DIR" -maxdepth 1 -type d -name 'swarm_*' 2>/dev/null | wc -l)
  N_GSO=$(find "$DIR" -name "gso_${PASSOS}.out" 2>/dev/null | wc -l)
  N_TOP=$(find "$DIR" -maxdepth 1 -name 'top_*.pdb' 2>/dev/null | wc -l)
  if [[ -s "$DIR/rank_by_scoring.list" && "$N_SW" -gt 0 && "$N_GSO" -eq "$N_SW" ]]; then
    {
      echo "run=$RUN"; echo "seed=$SEED"; echo "swarms_pedidos=$SWARMS"
      echo "swarms_reais=$N_SW"; echo "passos=$PASSOS"; echo "gso_out=$N_GSO"
      echo "poses=$N_TOP"; echo "concluido=$(date -Is)"
    } > "$DIR/done.ok"
    echo "       ok: $N_GSO/$N_SW swarms (pedidos: $SWARMS), $N_TOP poses"
  else
    echo "       INCOMPLETO: $N_GSO/$N_SW swarms. Sem done.ok - sera refeito."
  fi
done

echo
echo "=============================================================================="
echo "concluidos: $(find runs -name done.ok | wc -l) de $(($(wc -l < plano_runs.tsv) - 1))"
echo "inicio $INICIO   fim $(date -Is)"
echo "Proximo: python3 V111_analisa_redocking.py $BASE"
echo "=============================================================================="
