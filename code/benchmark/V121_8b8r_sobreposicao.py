#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V121 - a montagem do 8B8R tem cadeias sobrepostas?

SOMENTE LEITURA.

O V120 mostrou densidade 1,87x o esperado no cone do 8B8R, com apenas duas
cadeias dentro dele e nenhum hidrogenio. Quase o dobro, com duas cadeias, e o
padrao de copias superpostas: dois operadores de simetria colocando a mesma
cadeia no mesmo volume.

Corrige tambem dois erros do V120: os campos do npz sao bytes, entao o CA
nunca era identificado (o vertice do cone saia no atomo errado) e a
composicao aparecia como b'C'.

Faz:
  1) le os campos de verificacao gravados no proprio npz
  2) procura atomos coincidentes (vizinho mais proximo abaixo de 0,5 A)
  3) compara com um complexo de controle verificado atomo a atomo
  4) reconta o cone com o CA correto

Uso:
  python3 V121_8b8r_sobreposicao.py /home/juan/V78_montagens \\
         /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv, math
import numpy as np
from scipy.spatial import cKDTree

RAIO, COS_CONE = 30.0, 0.7071
VOL = (2.0 / 3.0) * math.pi * RAIO ** 3 * (1 - COS_CONE)
DENS_PROT = 0.0576
ALVOS = ["8B8R", "7XXA", "6I2K"]      # suspeito, marginal, controle verificado

DIR_MONT = sys.argv[1] if len(sys.argv) > 1 else "/home/juan/V78_montagens"
DIR_TAB = sys.argv[2] if len(sys.argv) > 2 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"

print("=" * 78)
print("V121 - sobreposicao de cadeias na montagem")
print("=" * 78)


def txt(x):
    """os campos do npz sao bytes; isto foi o que quebrou o V120."""
    if isinstance(x, bytes):
        return x.decode("ascii", "ignore").strip()
    return str(x).strip()


for pdb in ALVOS:
    cand = sorted(glob.glob(os.path.join(DIR_MONT, "*%s*" % pdb)))
    if not cand:
        print("\n### %s: montagem nao encontrada" % pdb)
        continue
    print("\n" + "#" * 78)
    print("### %s   %s" % (pdb, os.path.basename(cand[0])))
    mt = np.load(cand[0], allow_pickle=True)

    # 1. verificacao gravada na propria montagem
    print("\n[1] campos de verificacao do npz")
    for k in ("regra", "composicao", "fonte", "n_op", "verif_exatos",
              "verif_de", "verif_max", "verif_trocas", "dentro_tolerancia"):
        if k in mt:
            v = mt[k]
            try:
                v = v.item()
            except Exception:
                pass
            print("    %-20s %s" % (k, txt(v) if isinstance(v, bytes) else v))

    xyz = mt["xyz"]
    elem = np.array([txt(e) for e in mt["elem"]]) if "elem" in mt else None
    nome = np.array([txt(n) for n in mt["nome"]]) if "nome" in mt else None
    cad = np.array([txt(c) for c in mt["cad"]]) if "cad" in mt else None
    op = mt["op"] if "op" in mt else None
    seq = mt["seq"].astype(int) if "seq" in mt else None
    cad_ref = txt(mt["cad_ref"]) if "cad_ref" in mt else None
    print("\n    atomos: %d | cadeias distintas: %s | operadores: %s"
          % (len(xyz), len(set(cad)) if cad is not None else "?",
             len(set(op.tolist())) if op is not None else "?"))
    if elem is not None:
        from collections import Counter
        print("    elementos: %s" % dict(Counter(elem).most_common(6)))

    # 2. atomos coincidentes
    print("\n[2] atomos coincidentes (vizinho mais proximo < 0,5 A)")
    arv = cKDTree(xyz)
    d, j = arv.query(xyz, k=2)          # k=1 e o proprio atomo
    dnn = d[:, 1]
    for lim in (0.1, 0.5, 1.0):
        print("    pares a menos de %.1f A: %d atomos (%.2f%%)"
              % (lim, int((dnn < lim).sum()), 100 * (dnn < lim).mean()))
    print("    menor distancia interatomica: %.4f A" % dnn.min())
    print("    (numa estrutura sa o minimo fica por volta de 1,2 A, que e"
          " ligacao covalente)")
    coin = np.flatnonzero(dnn < 0.5)
    if len(coin):
        if op is not None:
            difop = sum(1 for i in coin if op[i] != op[j[i, 1]])
            print("    desses, %d tem o parceiro em OUTRO operador (%.1f%%)"
                  % (difop, 100 * difop / len(coin)))
        if cad is not None:
            difcad = sum(1 for i in coin if cad[i] != cad[j[i, 1]])
            print("    e %d tem o parceiro em outra cadeia" % difcad)
        print("    -> cadeias superpostas duplicam a contagem do cone")
    else:
        print("    nenhum atomo coincidente: a montagem nao esta duplicada")

    # 3. recontagem com o CA correto
    tab = os.path.join(DIR_TAB, "%s_descritores.tsv" % pdb)
    if not (os.path.exists(tab) and seq is not None and nome is not None):
        continue
    with open(tab, newline="") as fh:
        linhas = [(int(r["residuo"]), float(r["cone_45_30"]))
                  for r in csv.DictReader(fh, delimiter="\t")]
    linhas.sort(key=lambda t: -t[1])
    cent = xyz.mean(axis=0)
    masc = (cad == cad_ref) if (cad is not None and cad_ref) else np.ones(len(xyz), bool)

    print("\n[3] recontagem do cone com o CA correto")
    print("    %8s %10s %10s %12s" % ("residuo", "tabela", "recontado", "densidade"))
    for res, val in [linhas[0], linhas[len(linhas) // 2]]:
        idx = np.flatnonzero(masc & (seq == res) & (nome == "CA"))
        if not len(idx):
            print("    %8d  CA nao encontrado" % res)
            continue
        v = xyz[idx[0]]
        eixo = v - cent; eixo /= np.linalg.norm(eixo)
        viz = arv.query_ball_point(v, RAIO)
        dd = xyz[viz] - v
        nn = np.linalg.norm(dd, axis=1); m = nn > 1e-6
        n_cone = int((((dd[m] @ eixo) / nn[m]) >= COS_CONE).sum())
        print("    %8d %10.0f %10d %11.4f  (%.2fx)"
              % (res, val, n_cone, n_cone / VOL, (n_cone / VOL) / DENS_PROT))

print("\n" + "=" * 78)
print("Leitura: se o 8B8R tiver atomos coincidentes entre operadores e o")
print("controle 6I2K nao tiver, a montagem dele esta duplicada e os 41")
print("residuos acima do teto sao artefato de reconstrucao, nao geometria.")
print("SOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
