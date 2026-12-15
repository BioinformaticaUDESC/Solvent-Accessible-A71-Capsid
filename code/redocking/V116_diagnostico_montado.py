#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V116 - o braco montado esta medindo oclusao ou a borda artificial do patch?

SOMENTE LEITURA. Nao roda docking, nao altera nada.

A corrida montado__naive__324324 devolveu 36/100 para o residuo 22 e
enriquecimento 1,63x - e ao mesmo tempo 100/100 poses tocando residuo de
borda, interface media de 5,9 residuos e so 22 residuos nomeados. Antes de
ler isso como confirmacao da tese, este script separa as duas explicacoes.

Mede:
  A) o marcador de borda esta saturado? quantos residuos do patch ele pega
  B) onde o DAT pousa: raio, deslocamento angular em relacao a cadeia A,
     distancia ao atomo mais proximo da cadeia A
  C) com quem o DAT faz contato: cadeia A, vizinhas, zona de borda
  D) quais residuos da cadeia A sao nomeados, com ocupacao e raio

Uso:
  python3 V116_diagnostico_montado.py /home/juan/redocking_2026 [run]
"""

import sys, os, glob, re
import numpy as np
from scipy.spatial import cKDTree
import gemmi

RAIO_CONE, COS_CONE = 30.0, 0.7071
CORTE_CONTATO = 4.0
RAIO_PATCH, ZONA_BORDA = 40.0, 10.0
TETO = 112

BASE = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "/home/juan/redocking_2026")
RUN = sys.argv[2] if len(sys.argv) > 2 else "montado__naive__324324"
DIR = os.path.join(BASE, "runs", RUN)
if not os.path.isdir(DIR):
    sys.exit("ERRO: %s nao existe." % DIR)

print("=" * 78)
print("V116 - borda do patch ou oclusao real?   run: %s" % RUN)
print("=" * 78)

# ---------------------------------------------------------------------------
# particula completa: centroide e ocupacao de cone
# ---------------------------------------------------------------------------
cif = os.path.join(BASE, "bruto", "3VBS.cif")
st = gemmi.read_structure(cif); st.setup_entities()
st.transform_to_assembly(st.assemblies[0].name, gemmi.HowToNameCopiedChain.AddNumber)
st.remove_alternative_conformations(); st.remove_hydrogens()
st.remove_ligands_and_waters(); st.remove_empty_chains()
xyz_part = np.array([[a.pos.x, a.pos.y, a.pos.z] for c in st[0] for r in c for a in r])
CENT = xyz_part.mean(axis=0)
arv_part = cKDTree(xyz_part)
alvo = next((c for c in st[0] if c.name in ("A", "A1")), st[0][0])

def ocupacao(v, eixo):
    idx = arv_part.query_ball_point(v, RAIO_CONE)
    if not idx:
        return 0
    d = xyz_part[idx] - v
    n = np.linalg.norm(d, axis=1)
    m = n > 1e-6
    return int((((d[m] @ eixo) / n[m]) >= COS_CONE).sum())

ocup, raio_res = {}, {}
for res in alvo:
    ca = next((a for a in res if a.name == "CA"), None)
    if ca is None:
        continue
    v = np.array([ca.pos.x, ca.pos.y, ca.pos.z])
    e = v - CENT
    nn = np.linalg.norm(e)
    ocup[res.seqid.num] = ocupacao(v, e / nn)
    raio_res[res.seqid.num] = nn
print("particula: %d atomos, centroide (%.2f, %.2f, %.2f)"
      % (len(xyz_part), *CENT))

# ---------------------------------------------------------------------------
# A) o marcador de borda esta saturado?
# ---------------------------------------------------------------------------
rec = os.path.join(DIR, "receptor.pdb")
st_r = gemmi.read_structure(rec); st_r.remove_hydrogens()
cad_A = [c for c in st_r[0] if c.name == "A"]
if not cad_A:
    sys.exit("ERRO: cadeia A ausente em %s" % rec)
xyz_A = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cad_A[0] for a in r])
arv_A = cKDTree(xyz_A)
cent_A = xyz_A.mean(axis=0)

dist_res, borda_set, res_xyz = {}, set(), {}
for c in st_r[0]:
    for r in c:
        pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
        dmin = arv_A.query(pts)[0].min()
        chave = (c.name, r.seqid.num)
        dist_res[chave] = dmin
        res_xyz[chave] = pts
        if c.name != "A" and dmin > RAIO_PATCH - ZONA_BORDA:
            borda_set.add(chave)

n_res_tot = len(dist_res)
n_nao_A = sum(1 for k in dist_res if k[0] != "A")
print("\n[A] saturacao do marcador de borda")
print("  receptor: %d residuos (%d fora da cadeia A)" % (n_res_tot, n_nao_A))
print("  marcados como borda (>%g A da cadeia A): %d  = %.1f%% dos nao-A"
      % (RAIO_PATCH - ZONA_BORDA, len(borda_set), 100 * len(borda_set) / max(n_nao_A, 1)))
d_naoA = np.array([v for k, v in dist_res.items() if k[0] != "A"])
print("  distancia a cadeia A: mediana %.1f, p10 %.1f, p90 %.1f A"
      % (np.median(d_naoA), np.percentile(d_naoA, 10), np.percentile(d_naoA, 90)))
if len(borda_set) / max(n_nao_A, 1) > 0.8:
    print("  -> marcador SATURADO: '100/100 poses tocam borda' nao diz nada.")
else:
    print("  -> marcador informativo: tocar borda e um sinal de verdade.")

# ---------------------------------------------------------------------------
# B+C) onde o DAT pousa e com quem faz contato
# ---------------------------------------------------------------------------
poses = sorted(glob.glob(os.path.join(DIR, "top_*.pdb")),
               key=lambda p: int(re.search(r"top_(\d+)", p).group(1)))
if not poses:
    sys.exit("ERRO: nenhum top_*.pdb em %s" % DIR)
print("\n[B/C] %d poses" % len(poses))

u_A = (cent_A - CENT) / np.linalg.norm(cent_A - CENT)
linhas, freq_res = [], {}
for p in poses:
    s = gemmi.read_structure(p); s.remove_hydrogens()
    ch = {c.name: c for c in s[0]}
    if "0" not in ch:
        continue
    dat = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in ch["0"] for a in r])
    cdat = dat.mean(axis=0)
    raio = np.linalg.norm(cdat - CENT)
    u_d = (cdat - CENT) / raio
    ang = np.degrees(np.arccos(np.clip(u_d @ u_A, -1, 1)))
    d_A = arv_A.query(cdat)[0]

    arv_dat = cKDTree(dat)
    n_A = n_viz = n_borda = 0
    for c in s[0]:
        if c.name == "0":
            continue
        for r in c:
            pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
            if arv_dat.query(pts)[0].min() <= CORTE_CONTATO:
                if c.name == "A":
                    n_A += 1
                    freq_res[r.seqid.num] = freq_res.get(r.seqid.num, 0) + 1
                else:
                    n_viz += 1
                    if (c.name, r.seqid.num) in borda_set:
                        n_borda += 1
    linhas.append((raio, ang, d_A, n_A, n_viz, n_borda))

L = np.array(linhas)
print("\n  raio do centroide do DAT (A): mediana %.1f, min %.1f, max %.1f"
      % (np.median(L[:, 0]), L[:, 0].min(), L[:, 0].max()))
print("  cadeia A ocupa raios %.1f a %.1f A" % (min(raio_res.values()), max(raio_res.values())))
print("  desvio angular do DAT em relacao a cadeia A: mediana %.1f graus, max %.1f"
      % (np.median(L[:, 1]), L[:, 1].max()))
print("  distancia do centroide do DAT ao atomo mais proximo da cadeia A:")
print("    mediana %.1f, min %.1f, max %.1f A"
      % (np.median(L[:, 2]), L[:, 2].min(), L[:, 2].max()))

print("\n  contatos por pose (residuos)")
print("    com a cadeia A : mediana %.0f" % np.median(L[:, 3]))
print("    com vizinhas   : mediana %.0f" % np.median(L[:, 4]))
print("    na zona de borda: mediana %.0f" % np.median(L[:, 5]))
tot = L[:, 3] + L[:, 4]
frac_A = np.where(tot > 0, L[:, 3] / np.maximum(tot, 1), np.nan)
frac_b = np.where(tot > 0, L[:, 5] / np.maximum(tot, 1), np.nan)
print("    fracao dos contatos que e com a cadeia A: mediana %.2f" % np.nanmedian(frac_A))
print("    fracao dos contatos que e na zona de borda: mediana %.2f" % np.nanmedian(frac_b))
print("\n  poses cuja MAIORIA dos contatos esta na zona de borda: %d de %d"
      % (int(np.nansum(frac_b > 0.5)), len(L)))

# ---------------------------------------------------------------------------
# D) quem sao os residuos nomeados
# ---------------------------------------------------------------------------
print("\n[D] residuos da cadeia A nomeados (%d distintos)" % len(freq_res))
print("  %6s %7s %10s %8s" % ("residuo", "poses", "ocupacao", "raio A"))
print("  " + "-" * 36)
for n in sorted(freq_res, key=lambda k: -freq_res[k])[:25]:
    print("  %6d %7d %10s %8s"
          % (n, freq_res[n],
             ocup.get(n, "?"), "%.1f" % raio_res[n] if n in raio_res else "?"))
if 22 in freq_res:
    print("\n  residuo 22: %d poses, ocupacao %s, raio %.1f A"
          % (freq_res[22], ocup.get(22, "?"), raio_res.get(22, float("nan"))))

rr = np.array([raio_res[n] for n in freq_res if n in raio_res])
print("\n  raio dos residuos nomeados: mediana %.1f (cadeia A vai de %.1f a %.1f)"
      % (np.median(rr), min(raio_res.values()), max(raio_res.values())))
print("  -> se a mediana estiver perto do raio MINIMO, o docking esta na")
print("     face luminal; se perto do maximo, na face externa.")

print("\n" + "=" * 78)
print("SOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
