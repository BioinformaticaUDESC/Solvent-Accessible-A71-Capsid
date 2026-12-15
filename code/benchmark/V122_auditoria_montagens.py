#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V122 - auditoria de sobreposicao em TODAS as montagens.

SOMENTE LEITURA.

O V121 achou operadores de simetria sobrepostos no 8B8R (minimo interatomico
0,11 A) e no 7XXA (0,20 A), contra 1,21 A do 6I2K, que e o controle verificado
atomo a atomo contra a RCSB. Os dois sao exatamente os dois complexos com
residuos acima do teto fisico do cone.

Aqui a varredura cobre os 26, cruza com o registro de inclusao e diz quais
entram na Tabela 4 (22) e quais so na robustez (26).

Uso:
  python3 V122_auditoria_montagens.py /home/juan/V78_montagens \\
         /home/juan/repo_a71_limpo/data/benchmark/results
"""

import sys, os, glob, csv
import numpy as np
from scipy.spatial import cKDTree

LIM_SAO = 1.0        # abaixo disso nao existe par nao-ligado numa estrutura sa

DIR_MONT = sys.argv[1] if len(sys.argv) > 1 else "/home/juan/V78_montagens"
DIR_RES = sys.argv[2] if len(sys.argv) > 2 else \
    "/home/juan/repo_a71_limpo/data/benchmark/results"

print("=" * 78)
print("V122 - auditoria de sobreposicao nas montagens")
print("=" * 78)


def txt(x):
    if isinstance(x, bytes):
        return x.decode("ascii", "ignore").strip()
    return str(x).strip()


# ---------------------------------------------------------------------------
# registro de inclusao: cabecalho real antes de usar
# ---------------------------------------------------------------------------
inc_path = os.path.join(DIR_RES, "V94_inclusao.tsv")
incluidos, registro = set(), {}
if os.path.exists(inc_path):
    with open(inc_path, newline="") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
    print("\ncabecalho real de V94_inclusao.tsv (%d colunas):" % len(cab))
    for i, c in enumerate(cab):
        print("  [%d] %r" % (i, c))
    if len(cab) < 6:
        print("  AVISO: menos colunas do que os nomes sugerem - parece faltar")
        print("  um separador entre 'dif_maxima' e 'trocas_limiar' no arquivo.")
    with open(inc_path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pdb = (r.get("complexo") or "").strip().upper()
            if not pdb:
                continue
            ver = (r.get("veredito") or "").strip().lower()
            registro[pdb] = r
            if ver.startswith("inclu"):
                incluidos.add(pdb)
    print("\n  complexos no registro: %d | com veredito 'incluido': %d"
          % (len(registro), len(incluidos)))
else:
    print("\nAVISO: %s ausente; sem cruzamento com o registro." % inc_path)

# conjunto dos 26, pelo arquivo da robustez
set26 = set()
p26 = os.path.join(DIR_RES, "V98_tabela4_26.tsv")
if os.path.exists(p26):
    with open(p26, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for k in ("complexo", "pdb", "PDB"):
                if k in r and r[k]:
                    set26.add(r[k].strip().upper())

# ---------------------------------------------------------------------------
# varredura
# ---------------------------------------------------------------------------
arqs = sorted(glob.glob(os.path.join(DIR_MONT, "*.npz")))
if not arqs:
    sys.exit("ERRO: nenhum .npz em %s" % DIR_MONT)
print("\nmontagens encontradas: %d" % len(arqs))

linhas = []
for a in arqs:
    pdb = os.path.basename(a).split("_")[0].upper()
    try:
        mt = np.load(a, allow_pickle=True)
        xyz = mt["xyz"]
    except Exception as e:
        print("  %-6s ERRO ao abrir: %s" % (pdb, e))
        continue
    d, j = cKDTree(xyz).query(xyz, k=2)
    dnn = d[:, 1]
    n05 = int((dnn < 0.5).sum())
    n10 = int((dnn < 1.0).sum())
    op = mt["op"] if "op" in mt else None
    coin = np.flatnonzero(dnn < 0.5)
    frac_op = (sum(1 for i in coin if op[i] != op[j[i, 1]]) / len(coin)
               if (len(coin) and op is not None) else float("nan"))

    def campo(k):
        if k not in mt:
            return None
        v = mt[k]
        try:
            v = v.item()
        except Exception:
            pass
        return v

    linhas.append(dict(pdb=pdb, n=len(xyz), dmin=float(dnn.min()),
                       n05=n05, n10=n10, frac_op=frac_op,
                       exatos=campo("verif_exatos"), de=campo("verif_de"),
                       dmax=campo("verif_max"), trocas=campo("verif_trocas"),
                       tol=campo("dentro_tolerancia")))

linhas.sort(key=lambda r: r["dmin"])

print("\n%-6s %9s %8s %8s %8s %7s %-9s %s"
      % ("PDB", "atomos", "d_min", "<0,5A", "<1,0A", "%op", "tolerancia", "conjunto"))
print("-" * 78)
for r in linhas:
    onde = []
    if r["pdb"] in incluidos:
        onde.append("22")
    if r["pdb"] in set26 or not set26:
        onde.append("26")
    tol = ("-" if r["tol"] is None else ("OK" if bool(r["tol"]) else "FORA"))
    marca = "  <-- SOBREPOSTO" if r["dmin"] < LIM_SAO else ""
    print("%-6s %9d %8.4f %8d %8d %6s %-9s %-8s%s"
          % (r["pdb"], r["n"], r["dmin"], r["n05"], r["n10"],
             "-" if r["frac_op"] != r["frac_op"] else "%.0f" % (100 * r["frac_op"]),
             tol, "/".join(onde) if onde else "?", marca))

maus = [r for r in linhas if r["dmin"] < LIM_SAO]
print("\n" + "=" * 78)
print("montagens com operadores sobrepostos: %d de %d" % (len(maus), len(linhas)))
if maus:
    na22 = [r["pdb"] for r in maus if r["pdb"] in incluidos]
    print("  afetados: %s" % ", ".join(r["pdb"] for r in maus))
    print("  destes, na Tabela 4 (22 complexos): %s"
          % (", ".join(na22) if na22 else "NENHUM"))
    if not na22:
        print("\n  -> a Tabela 4 esta limpa. Refazer so a analise de robustez")
        print("     com 26 e a grade que usar o conjunto ampliado.")
    else:
        print("\n  -> a Tabela 4 precisa ser refeita sem %s." % ", ".join(na22))

semverif = [r["pdb"] for r in linhas if r["exatos"] is None]
if semverif:
    print("\nmontagens SEM campos de verificacao: %d" % len(semverif))
    print("  %s" % ", ".join(semverif))
fora = [r["pdb"] for r in linhas if r["tol"] is not None and not bool(r["tol"])]
if fora:
    print("\nmontagens marcadas FORA de tolerancia pela propria reconstrucao:")
    print("  %s" % ", ".join(fora))
    print("  (o campo estava gravado no npz desde a reconstrucao)")

print("\nSOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
