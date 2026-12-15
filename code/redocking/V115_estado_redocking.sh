#!/usr/bin/env bash
# V115 - estado do re-docking. SOMENTE LEITURA.
#
# Nao apaga, nao roda docking, nao escreve nada no diretorio de producao.
#
# Uso:
#   bash V115_estado_redocking.sh /home/juan/redocking_2026

set -uo pipefail
BASE="${1:-/home/juan/redocking_2026}"
cd "$BASE/runs" 2>/dev/null || { echo "ERRO: $BASE/runs nao existe."; exit 1; }

echo "=============================================================================="
echo "V115 - estado do re-docking   ($(date -Is))"
echo "=============================================================================="
printf "\n%-30s %7s %8s %7s %9s\n" "corrida" "done.ok" "swarms" "poses" "estado"
echo "------------------------------------------------------------------------------"

for d in */; do
  r="${d%/}"
  ok=$([[ -f "$d/done.ok" ]] && echo sim || echo nao)
  tot=$(ls -d "$d"swarm_* 2>/dev/null | wc -l)
  fei=$(ls "$d"swarm_*/gso_50.out 2>/dev/null | wc -l)
  pos=$(ls "$d"top_*.pdb 2>/dev/null | wc -l)
  if   [[ "$ok" == "sim" ]];                      then est="completa"
  elif [[ "$tot" -eq 0 ]];                        then est="nao iniciada"
  elif [[ "$fei" -eq "$tot" ]];                   then est="swarms ok, falta rank/poses"
  elif [[ "$fei" -gt 0 ]];                        then est="PARCIAL"
  else                                                 est="so setup"
  fi
  printf "%-30s %7s %8s %7s %9s\n" "$r" "$ok" "$fei/$tot" "$pos" "$est"
done

echo
echo "--- ritmo e projecao ---"
for d in */; do
  r="${d%/}"
  fei=$(ls "$d"swarm_*/gso_50.out 2>/dev/null | wc -l)
  tot=$(ls -d "$d"swarm_* 2>/dev/null | wc -l)
  [[ "$fei" -gt 1 ]] || continue
  t0=$(stat -c '%Y' $(ls -t "$d"swarm_*/gso_50.out | tail -1))
  t1=$(stat -c '%Y' $(ls -t "$d"swarm_*/gso_50.out | head -1))
  dt=$(( t1 - t0 ))
  [[ "$dt" -gt 0 ]] || { echo "  $r: intervalo nulo"; continue; }
  seg=$(( dt / (fei > 1 ? fei - 1 : 1) ))
  falta=$(( (tot - fei) * seg ))
  echo "  $r"
  echo "    primeiro swarm : $(date -d @$t0 '+%F %H:%M')"
  echo "    ultimo swarm   : $(date -d @$t1 '+%F %H:%M')"
  echo "    $fei swarms em $(printf '%dh%02dm' $((dt/3600)) $(((dt%3600)/60)))  ->  $(printf '%dm%02ds' $((seg/60)) $((seg%60))) por swarm"
  echo "    faltam $((tot - fei)) swarms  ~$(printf '%dh%02dm' $((falta/3600)) $(((falta%3600)/60)))"
  echo "    uma corrida inteira de $tot swarms: ~$(printf '%dh' $(( tot * seg / 3600 )) )"
  echo "    as 6 montadas do zero: ~$(printf '%dh' $(( 6 * tot * seg / 3600 )) )"
done

echo
echo "--- processos de docking ativos ---"
if pgrep -af 'lightdock3' >/dev/null 2>&1; then
  pgrep -af 'lightdock3' | head
else
  echo "  nenhum"
fi

echo
echo "--- memoria ---"
free -h | sed -n '1,2p'

echo
echo "=============================================================================="
echo "SOMENTE LEITURA: nada foi alterado."
echo
echo "Proximo passo, se houver corrida PARCIAL: testar se o LightDock retoma"
echo "em vez de refazer. Nao rode o V110 antes disso - ele apaga diretorio"
echo "sem done.ok e os swarms ja prontos seriam perdidos."
echo "=============================================================================="
