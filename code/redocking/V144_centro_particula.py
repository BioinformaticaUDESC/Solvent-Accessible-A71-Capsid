#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V144 - recupera o centro da particula pelo ponto fixo dos operadores de simetria

SOMENTE LEITURA. Nao escreve nada.

POR QUE
-------
O ajuste de esfera ao patch deu centro errado: raios de 66.8 a 148.0 A com
dispersao de 13.2 A, minimo longe dos 106.8 A da casca interna. Uma casca
espessa com cobertura angular parcial enverga o ajuste para dentro do patch.

METODO
------
O patch contem varias copias da mesma cadeia, relacionadas por operadores do
grupo icosaedrico. Superpondo a copia P sobre a copia Q obtem-se o operador
(R, t) com Q = R P + t. O centro da particula e o ponto fixo de todo operador
proprio do grupo:
        c = R c + t   ->   (I - R) c = t
Empilhando varios operadores, c sai por minimos quadrados. Nao e ajuste de
forma: e algebra sobre a simetria, e o residuo diz se os operadores sao mesmo
de um grupo pontual comum.

CRITERIO DE ACEITACAO (declarado antes de rodar)
------------------------------------------------
Com o centro certo, os raios dos atomos do patch formam uma casca estreita e o
MINIMO cai perto de 106.8 A, que e o raio da casca interna relatado pelo V117
por outro caminho. Se nao cair, o script diz que falhou e nao imprime
CENTROIDE= - melhor nao ter a coluna do que te-la errada.

Uso:
  python3 V144_centro_particula.py /home/juan/redocking_2026/entradas/vp1_montado.pdb
  python3 V144_centro_particula.py <pdb> --esperado 106.8 --tolerancia 3.0
"""

import sys, os
import numpy as np

if len(sys.argv) < 2:
    sys.exit(__doc__)
PDB = sys.argv[1]
ESPERADO = 106.8
TOL = 3.0
if "--esperado" in sys.argv:
    ESPERADO = float(sys.argv[sys.argv.index("--esperado") + 1])
if "--tolerancia" in sys.argv:
    TOL = float(sys.argv[sys.argv.index("--tolerancia") + 1])
if not os.path.exists(PDB):
    sys.exit("ERRO: nao achei %s" % PDB)

print("=" * 78)
print("V144 - centro da particula pelo ponto fixo dos operadores")
print("=" * 78)
print("arquivo: %s" % PDB)
print("criterio: raio minimo da casca perto de %.1f A (tolerancia %.1f)" % (ESPERADO, TOL))

cadeias = {}
todos = []
with open(PDB, errors="ignore") as fh:
    for l in fh:
        if not l.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        except ValueError:
            continue
        todos.append(xyz)
        if l[12:16].strip() != "CA":
            continue
        try:
            nres = int(l[22:26])
        except ValueError:
            continue
        cadeias.setdefault(l[21], {})[nres] = xyz
todos = np.array(todos)
print("\natomos: %d   cadeias com CA: %d" % (len(todos), len(cadeias)))
if len(cadeias) < 2:
    sys.exit("ERRO: menos de duas cadeias com CA; nao da para extrair operador.")

# agrupa cadeias que sao copias: mesmo conjunto de numeros de residuo
grupos = {}
for c, d in cadeias.items():
    grupos.setdefault(tuple(sorted(d)), []).append(c)
grupos = {k: v for k, v in grupos.items() if len(v) >= 2}
print("grupos de copias (mesma numeracao de residuos): %d" % len(grupos))
for k, v in sorted(grupos.items(), key=lambda kv: -len(kv[1]))[:6]:
    print("   %3d residuos  ->  %2d copias: %s" % (len(k), len(v), "".join(v)[:30]))
if not grupos:
    sys.exit("ERRO: nenhuma cadeia repetida. Sem copias nao ha operador.")


def kabsch(P, Q):
    cp, cq = P.mean(0), Q.mean(0)
    H = (P - cp).T @ (Q - cq)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    t = cq - R @ cp
    rms = float(np.sqrt((((R @ P.T).T + t - Q) ** 2).sum(1).mean()))
    return R, t, rms


def angulo(R):
    v = (np.trace(R) - 1.0) / 2.0
    return float(np.degrees(np.arccos(np.clip(v, -1.0, 1.0))))


As, bs, usados, descartados = [], [], [], 0
for res_ids, copias in grupos.items():
    ids = sorted(res_ids)
    for i in range(len(copias)):
        for j in range(len(copias)):
            if i == j:
                continue
            P = np.array([cadeias[copias[i]][r] for r in ids])
            Q = np.array([cadeias[copias[j]][r] for r in ids])
            R, t, rms = kabsch(P, Q)
            ang = angulo(R)
            if rms > 2.0 or ang < 20.0 or ang > 179.0:
                descartados += 1
                continue
            As.append(np.eye(3) - R)
            bs.append(t)
            usados.append((copias[i], copias[j], ang, rms))

print("\noperadores aceitos: %d   descartados: %d" % (len(usados), descartados))
print("  (descarta RMSD > 2.0 A, rotacao < 20 graus ou > 179 graus:")
print("   quase-identidade e rotacao de 180 graus deixam (I-R) mal condicionada)")
if len(usados) < 3:
    sys.exit("\nFALHOU: menos de tres operadores utilizaveis. Nao estimo o centro.")

for a, b, ang, rms in sorted(usados, key=lambda u: -u[2])[:8]:
    print("    %s -> %s   rotacao %6.2f graus   RMSD %.3f A" % (a, b, ang, rms))

A = np.vstack(As); bvec = np.concatenate(bs)
c, res, rank, sv = np.linalg.lstsq(A, bvec, rcond=None)
resid = float(np.sqrt(((A @ c - bvec) ** 2).mean()))
print("\ncentro estimado : %.3f %.3f %.3f" % tuple(c))
print("posto da matriz : %d de 3   (3 e o necessario)" % rank)
print("residuo do ajuste: %.3f A" % resid)

r = np.linalg.norm(todos - c, axis=1)
print("\nraio dos atomos desde o centro estimado:")
print("  min %.1f   p5 %.1f   mediana %.1f   p95 %.1f   max %.1f"
      % (r.min(), np.percentile(r, 5), np.median(r), np.percentile(r, 95), r.max()))
print("  espessura da casca (p95-p5): %.1f A" % (np.percentile(r, 95) - np.percentile(r, 5)))

print("\n" + "=" * 78)
ok = abs(r.min() - ESPERADO) <= TOL and rank == 3 and resid < 2.0
if ok:
    print("PASSOU: raio minimo %.1f A contra %.1f esperado (dif %.1f, tolerancia %.1f)."
          % (r.min(), ESPERADO, abs(r.min() - ESPERADO), TOL))
    print("Dois caminhos independentes dao o mesmo numero: a simetria do patch")
    print("agora, e o V117 em dezembro. Pode usar:")
    print("\n  CENTROIDE=%.4f,%.4f,%.4f\n" % tuple(c))
else:
    print("FALHOU o criterio declarado. NAO imprimo CENTROIDE=.")
    motivos = []
    if abs(r.min() - ESPERADO) > TOL:
        motivos.append("raio minimo %.1f A contra %.1f esperado (dif %.1f > %.1f)"
                       % (r.min(), ESPERADO, abs(r.min() - ESPERADO), TOL))
    if rank < 3:
        motivos.append("posto %d < 3: os operadores nao abrangem as tres direcoes" % rank)
    if resid >= 2.0:
        motivos.append("residuo %.3f A: os operadores nao tem ponto fixo comum" % resid)
    for m in motivos:
        print("  - %s" % m)
    print("\nA coluna de raio por pose nao sai desta rodada. Os 86.7-90.8 A do")
    print("manuscrito continuam validos como estao, vindos do V117; o que falta e")
    print("so a tabela por pose, e as tabelas 3a e 3b ja estao completas sem ela.")
print("=" * 78)
