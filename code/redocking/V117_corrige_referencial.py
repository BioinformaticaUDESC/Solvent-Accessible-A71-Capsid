#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V117 - corrige o erro de referencial e reaplica a regra luminal.

SOMENTE LEITURA.

O LightDock centra as estruturas no referencial interno dele. As poses em
top_*.pdb estao nesse referencial; o centroide da particula e os raios dos
residuos estao no referencial do deposito. O V116 comparou os dois e devolveu
centroide do DAT a 294 A do centro e a 313 A da cadeia A - impossivel junto
com os contatos que ele mesmo contou.

A mesma falha deixou INERTE a regra de exclusao luminal do V111 (emenda 6d):
ela compara o raio do centroide do DAT com 106,8 A, e no referencial errado
nenhum valor cai abaixo disso. Por isso excluiu zero poses.

Aqui a cadeia A da pose e superposta por corpo rigido sobre a cadeia A
original, o RMSD dessa superposicao e reportado como conferencia (tem de ser
~0, porque o receptor nao se move no docking), e a transformacao e aplicada
ao DAT antes de qualquer medida geometrica.

Uso:
  python3 V117_corrige_referencial.py /home/juan/redocking_2026 [run]
"""

import sys, os, glob, re
import numpy as np
from scipy.spatial import cKDTree
import gemmi

RAIO_CONE, COS_CONE = 30.0, 0.7071
CORTE_CONTATO = 4.0
TETO = 112
RMSD_MAX = 0.5          # acima disso a superposicao nao e confiavel

BASE = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "/home/juan/redocking_2026")
RUN = sys.argv[2] if len(sys.argv) > 2 else "montado__naive__324324"
DIR = os.path.join(BASE, "runs", RUN)
if not os.path.isdir(DIR):
    sys.exit("ERRO: %s nao existe." % DIR)

print("=" * 78)
print("V117 - referencial corrigido   run: %s" % RUN)
print("=" * 78)


def kabsch(P, Q):
    """Rotacao e translacao que levam P sobre Q."""
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, cQ - R @ cP


# ---------------------------------------------------------------------------
# particula: centroide, ocupacao e raio por residuo
# ---------------------------------------------------------------------------
st = gemmi.read_structure(os.path.join(BASE, "bruto", "3VBS.cif"))
st.setup_entities()
st.transform_to_assembly(st.assemblies[0].name, gemmi.HowToNameCopiedChain.AddNumber)
st.remove_alternative_conformations(); st.remove_hydrogens()
st.remove_ligands_and_waters(); st.remove_empty_chains()
xyz_part = np.array([[a.pos.x, a.pos.y, a.pos.z] for c in st[0] for r in c for a in r])
CENT = xyz_part.mean(0)
arv_part = cKDTree(xyz_part)
alvo = next((c for c in st[0] if c.name in ("A", "A1")), st[0][0])

ocup, raio_res = {}, {}
for res in alvo:
    ca = next((a for a in res if a.name == "CA"), None)
    if ca is None:
        continue
    v = np.array([ca.pos.x, ca.pos.y, ca.pos.z])
    e = v - CENT; n = np.linalg.norm(e)
    raio_res[res.seqid.num] = n
    idx = arv_part.query_ball_point(v, RAIO_CONE)
    if idx:
        d = xyz_part[idx] - v
        nn = np.linalg.norm(d, axis=1); m = nn > 1e-6
        ocup[res.seqid.num] = int((((d[m] @ (e / n)) / nn[m]) >= COS_CONE).sum())

raios_ca = np.array(list(raio_res.values()))
R_INTERNO = float(np.percentile(raios_ca, 1))
print("particula: centroide (%.2f, %.2f, %.2f)" % tuple(CENT))
print("cadeia A: raios de Ca de %.1f a %.1f A, p1 = %.1f"
      % (raios_ca.min(), raios_ca.max(), R_INTERNO))

# ---------------------------------------------------------------------------
# cadeia A original, para ancorar a superposicao
# ---------------------------------------------------------------------------
st_r = gemmi.read_structure(os.path.join(DIR, "receptor.pdb")); st_r.remove_hydrogens()
cA = next((c for c in st_r[0] if c.name == "A"), None)
if cA is None:
    sys.exit("ERRO: cadeia A ausente em receptor.pdb")
ref_map = {(r.seqid.num, a.name): np.array([a.pos.x, a.pos.y, a.pos.z])
           for r in cA for a in r}
xyz_A_orig = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cA for a in r])
arv_A = cKDTree(xyz_A_orig)
cent_A = xyz_A_orig.mean(0)
u_A = (cent_A - CENT) / np.linalg.norm(cent_A - CENT)

# ---------------------------------------------------------------------------
# poses
# ---------------------------------------------------------------------------
poses = sorted(glob.glob(os.path.join(DIR, "top_*.pdb")),
               key=lambda p: int(re.search(r"top_(\d+)", p).group(1)))
if not poses:
    sys.exit("ERRO: nenhum top_*.pdb em %s" % DIR)
print("\n%d poses" % len(poses))

dados, freq, freq_mantidas = [], {}, {}
rmsds, falhas = [], 0
for p in poses:
    s = gemmi.read_structure(p); s.remove_hydrogens()
    ch = {c.name: c for c in s[0]}
    if "A" not in ch or "0" not in ch:
        falhas += 1
        continue
    P, Q = [], []
    for r in ch["A"]:
        for a in r:
            k = (r.seqid.num, a.name)
            if k in ref_map:
                P.append([a.pos.x, a.pos.y, a.pos.z]); Q.append(ref_map[k])
    if len(P) < 100:
        falhas += 1
        continue
    P, Q = np.array(P), np.array(Q)
    R, t = kabsch(P, Q)
    rmsd = float(np.sqrt((((R @ P.T).T + t - Q) ** 2).sum(1).mean()))
    rmsds.append(rmsd)

    dat = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in ch["0"] for a in r])
    dat_c = (R @ dat.T).T + t                      # DAT no referencial da particula
    cdat = dat_c.mean(0)
    raio = np.linalg.norm(cdat - CENT)
    ang = np.degrees(np.arccos(np.clip(((cdat - CENT) / raio) @ u_A, -1, 1)))
    d_A = float(arv_A.query(cdat)[0])
    luminal = raio < R_INTERNO

    arv_dat = cKDTree(dat_c)
    ct = set()
    for r in ch["A"]:
        pts = np.array([ref_map[(r.seqid.num, a.name)] for a in r
                        if (r.seqid.num, a.name) in ref_map])
        if len(pts) and arv_dat.query(pts)[0].min() <= CORTE_CONTATO:
            ct.add(r.seqid.num)
    for n in ct:
        freq[n] = freq.get(n, 0) + 1
        if not luminal:
            freq_mantidas[n] = freq_mantidas.get(n, 0) + 1
    dados.append((raio, ang, d_A, luminal, 22 in ct, len(ct)))

print("\n[conferencia] superposicao de corpo rigido da cadeia A")
print("  RMSD: mediana %.4f, max %.4f A  (esperado ~0: o receptor nao se move)"
      % (np.median(rmsds), max(rmsds)))
if max(rmsds) > RMSD_MAX:
    sys.exit("\nABORTADO: RMSD acima de %.1f A. A cadeia A da pose nao e a mesma\n"
             "do receptor, entao a transformacao nao vale e nada abaixo seria\n"
             "confiavel." % RMSD_MAX)
if falhas:
    print("  %d pose(s) sem cadeia A ou '0' utilizavel, descartadas" % falhas)

D = np.array([(a, b, c, float(d), float(e), f) for a, b, c, d, e, f in dados])
print("\n[geometria, agora no referencial da particula]")
print("  raio do centroide do DAT: mediana %.1f, min %.1f, max %.1f A"
      % (np.median(D[:, 0]), D[:, 0].min(), D[:, 0].max()))
print("  desvio angular da cadeia A: mediana %.1f, max %.1f graus"
      % (np.median(D[:, 1]), D[:, 1].max()))
print("  distancia do centroide ao atomo mais proximo da cadeia A:")
print("    mediana %.1f, min %.1f, max %.1f A"
      % (np.median(D[:, 2]), D[:, 2].min(), D[:, 2].max()))
print("  (um DAT de ~60 A em contato tem de ficar na casa das dezenas, nao das")
print("   centenas - foi esse numero que denunciou o erro no V116)")

n_lum = int(D[:, 3].sum())
print("\n[emenda 6d, agora efetiva]")
print("  limite interno da casca: %.1f A" % R_INTERNO)
print("  poses por aproximacao luminal: %d de %d (%.1f%%)"
      % (n_lum, len(D), 100 * n_lum / len(D)))
print("  no V111 esse numero era 0, porque a regra comparava referenciais")
print("  diferentes e nunca disparava.")

r22_tot = int(D[:, 4].sum())
r22_lum = int(((D[:, 4] == 1) & (D[:, 3] == 1)).sum())
print("\n[O1 - residuo 22]")
print("  em contato: %d de %d poses" % (r22_tot, len(D)))
print("  dessas, por aproximacao luminal: %d" % r22_lum)
print("  O1 depois da exclusao: %d/%d" % (r22_tot - r22_lum, len(D) - n_lum))

print("\n[O2 - residuos nomeados, antes e depois da exclusao]")
for rot, f in (("todas as poses", freq), ("so as nao-luminais", freq_mantidas)):
    if not f:
        print("  %-20s nenhum residuo nomeado" % rot)
        continue
    oc = np.array([ocup[n] for n in f if n in ocup])
    rr = np.array([raio_res[n] for n in f if n in raio_res])
    print("  %-20s %3d residuos | ocupacao mediana %.0f | %.0f%% acima do teto"
          % (rot, len(f), np.median(oc), 100 * (oc > TETO).mean()))
    print("  %-20s raio mediano %.1f A (cadeia A: %.1f a %.1f)"
          % ("", np.median(rr), raios_ca.min(), raios_ca.max()))

print("\n" + "=" * 78)
print("SOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
