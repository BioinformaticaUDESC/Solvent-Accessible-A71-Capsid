#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V120 - de onde vem contagem acima do teto fisico do cone.

SOMENTE LEITURA.

O V119 devolveu Nmax (p99,5) = 1025 atomos e maximo 1767 para o cone de
45 graus / 30 A, cujo volume e 16.563 A^3. A densidade implicada pelo maximo
e 0,107 atomos/A^3, quase o dobro da proteina empacotada (0,0576). Ou o teto
esta subestimado, ou alguma estrutura entrou com atomos que nao deveriam
estar la.

Faz, nesta ordem:
  1) acha nas tabelas publicadas todos os residuos acima do teto
  2) abre a montagem do complexo campeao e RECONTA o cone direto das
     coordenadas, sem usar a tabela
  3) mostra a composicao elementar dos atomos dentro do cone (hidrogenio
     apareceria aqui) e a densidade implicada
  4) repete para um residuo tipico, como controle

Uso:
  python3 V120_anomalia_contagem.py /home/juan/repo_a71_limpo/data/benchmark/per_residue \\
                                    /home/juan/V78_montagens
"""

import sys, os, glob, csv, math
import numpy as np
from scipy.spatial import cKDTree

RAIO, COS_CONE = 30.0, 0.7071
VOL = (2.0 / 3.0) * math.pi * RAIO ** 3 * (1 - COS_CONE)
DENS_PROT = 0.0576          # atomos pesados por A^3, proteina empacotada
TETO = VOL * DENS_PROT

DIR_TAB = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
DIR_MONT = sys.argv[2] if len(sys.argv) > 2 else "/home/juan/V78_montagens"

print("=" * 78)
print("V120 - contagem acima do teto fisico")
print("=" * 78)
print("volume do cone 45/30      %.1f A^3" % VOL)
print("teto a densidade padrao   %.0f atomos  (%.4f atomos/A^3)"
      % (TETO, DENS_PROT))

# ---------------------------------------------------------------------------
# 1. quem passa do teto
# ---------------------------------------------------------------------------
arqs = sorted(glob.glob(os.path.join(DIR_TAB, "*_descritores.tsv")))
if not arqs:
    sys.exit("ERRO: nenhum *_descritores.tsv em %s" % DIR_TAB)

acima, todos = [], []
for a in arqs:
    pdb = os.path.basename(a).split("_")[0]
    with open(a, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                v = float(r["cone_45_30"]); n = int(r["residuo"])
            except (KeyError, ValueError):
                continue
            todos.append(v)
            if v > TETO:
                acima.append((v, pdb, n, r.get("shell_pct", "?"),
                              r.get("contato", "?")))
todos = np.array(todos)
acima.sort(reverse=True)

print("\n[1] residuos acima do teto")
print("  total de residuos: %d" % len(todos))
print("  acima de %.0f: %d (%.2f%%)" % (TETO, len(acima), 100 * len(acima) / len(todos)))
if not acima:
    print("  nada acima do teto - a anomalia nao esta nas tabelas publicadas.")
    sys.exit(0)

from collections import Counter
cnt = Counter(p for _, p, _, _, _ in acima)
print("\n  por complexo:")
for pdb, k in cnt.most_common():
    pico = max(v for v, p, _, _, _ in acima if p == pdb)
    print("    %-6s %4d residuos, maximo %.0f (%.2fx o teto)"
          % (pdb, k, pico, pico / TETO))

print("\n  os 10 maiores:")
print("  %-6s %8s %10s %10s %8s" % ("PDB", "residuo", "cone_45_30", "shell_pct", "contato"))
for v, pdb, n, sp, ct in acima[:10]:
    print("  %-6s %8d %10.0f %10s %8s" % (pdb, n, v, sp, ct))

ALVO_PDB, ALVO_RES = acima[0][1], acima[0][2]

# ---------------------------------------------------------------------------
# 2. recontar direto das coordenadas
# ---------------------------------------------------------------------------
print("\n[2] recontagem direta: %s residuo %d" % (ALVO_PDB, ALVO_RES))
cand = sorted(glob.glob(os.path.join(DIR_MONT, "*%s*" % ALVO_PDB)))
if not cand:
    print("  montagem de %s nao encontrada em %s" % (ALVO_PDB, DIR_MONT))
    print("  conteudo:", sorted(os.listdir(DIR_MONT))[:10] if os.path.isdir(DIR_MONT) else "(dir ausente)")
    sys.exit("\nSem a montagem nao da para recontar. Passe o diretorio correto.")

npz = cand[0]
print("  arquivo: %s" % npz)
mt = np.load(npz, allow_pickle=True)
print("  chaves: %s" % list(mt.keys()))

def pega(*nomes):
    for n in nomes:
        if n in mt:
            return mt[n]
    return None

xyz = pega("xyz", "coords", "pos")
elem = pega("elem", "element", "elements")
seq = pega("seq", "resseq", "residuo")
cad = pega("cad", "chain", "cadeia")
nome_at = pega("atomo", "atom_name", "nome")
if xyz is None or seq is None:
    sys.exit("ERRO: nao achei coordenadas/numeracao no npz. Chaves: %s" % list(mt.keys()))

print("  atomos na montagem: %d" % len(xyz))
if elem is not None:
    ce = Counter([str(e) for e in elem])
    print("  composicao elementar: %s" % dict(ce.most_common(8)))
    nH = sum(v for k, v in ce.items() if k.strip().upper() in ("H", "D"))
    print("  hidrogenios: %d  %s" % (nH, "<-- NAO deveriam estar aqui" if nH else "(ok)"))

cent = xyz.mean(axis=0)
arv = cKDTree(xyz)

cad_ref = pega("cad_ref")
masc_ref = (cad == cad_ref) if (cad is not None and cad_ref is not None) else np.ones(len(xyz), bool)
idx_res = np.flatnonzero(masc_ref & (seq.astype(int) == ALVO_RES))
if len(idx_res) == 0:
    idx_res = np.flatnonzero(seq.astype(int) == ALVO_RES)
if len(idx_res) == 0:
    sys.exit("ERRO: residuo %d nao encontrado na montagem." % ALVO_RES)

ca = None
if nome_at is not None:
    for i in idx_res:
        if str(nome_at[i]).strip() == "CA":
            ca = i; break
if ca is None:
    ca = idx_res[0]
    print("  AVISO: CA nao identificado; usando o primeiro atomo do residuo")

def conta(i_vertice):
    v = xyz[i_vertice]
    eixo = v - cent; eixo = eixo / np.linalg.norm(eixo)
    idx = arv.query_ball_point(v, RAIO)
    d = xyz[idx] - v
    n = np.linalg.norm(d, axis=1)
    m = n > 1e-6
    dentro = np.array(idx)[m][((d[m] @ eixo) / n[m]) >= COS_CONE]
    return dentro

dentro = conta(ca)
print("\n  recontagem: %d atomos  (tabela: %.0f)" % (len(dentro), acima[0][0]))
print("  densidade implicada: %.4f atomos/A^3  (%.2fx a proteina empacotada)"
      % (len(dentro) / VOL, (len(dentro) / VOL) / DENS_PROT))
if elem is not None:
    cd = Counter([str(elem[i]).strip().upper() for i in dentro])
    print("  composicao dentro do cone: %s" % dict(cd.most_common(8)))
if cad is not None:
    cc = Counter([str(cad[i]) for i in dentro])
    print("  cadeias dentro do cone: %d distintas" % len(cc))

# ---------------------------------------------------------------------------
# 3. controle: um residuo tipico
# ---------------------------------------------------------------------------
print("\n[3] controle - residuo na mediana do mesmo complexo")
with open(os.path.join(DIR_TAB, "%s_descritores.tsv" % ALVO_PDB), newline="") as fh:
    linhas = [(int(r["residuo"]), float(r["cone_45_30"]))
              for r in csv.DictReader(fh, delimiter="\t")]
linhas.sort(key=lambda t: t[1])
res_med, val_med = linhas[len(linhas) // 2]
idx_m = np.flatnonzero(masc_ref & (seq.astype(int) == res_med))
if len(idx_m):
    cam = idx_m[0]
    if nome_at is not None:
        for i in idx_m:
            if str(nome_at[i]).strip() == "CA":
                cam = i; break
    dm = conta(cam)
    print("  residuo %d: recontagem %d (tabela %.0f), densidade %.4f (%.2fx)"
          % (res_med, len(dm), val_med, len(dm) / VOL, (len(dm) / VOL) / DENS_PROT))

print("\n" + "=" * 78)
print("Se a recontagem bater com a tabela e nao houver hidrogenio, o teto de")
print("%.0f e que esta subestimado para esta geometria, e a conta da banca" % TETO)
print("precisa ser refeita com a densidade local real em vez da media.")
print("SOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
