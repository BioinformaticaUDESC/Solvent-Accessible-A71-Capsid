#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V132 - a vantagem do cone e separabilidade ou transferencia de limiar?

SOMENTE LEITURA. Nao altera nem sobrescreve nada.

PERGUNTA
--------
O V131 mostrou que, na mesma sensibilidade, o cone e mais especifico que o
radial (+0.13 a +0.16) e que o SASA (+0.10 a +0.23), com limiar ajustado
leave-one-complex-out. Duas explicacoes diferentes produzem esse resultado:

  (S) SEPARABILIDADE: dentro de cada capsideo o cone separa contato de
      nao-contato melhor que os outros dois, independente de limiar.
  (T) TRANSFERENCIA: a separacao e parecida, mas UM limiar fixo do cone serve
      para capsideos diferentes, enquanto o do radial/SASA precisa ser
      recalibrado em cada um.

As duas sustentam o artigo, mas sustentam frases DIFERENTES, e um parecerista
vai perguntar qual e. Os dados do V131 sozinhos nao separam.

DESENHO
-------
Para cada complexo e cada descritor, na mesma sensibilidade alvo:
  (i)  limiar ajustado LOCO nos outros 21   -> especificidade transferida
  (ii) limiar otimo DENTRO do proprio complexo -> especificidade teto
O teto (ii) mede separabilidade pura. A perda (ii)-(i) mede o custo de
transferir o limiar. Compara-se o cone contra radial e SASA nas duas.

(ii) usa os rotulos do complexo avaliado: NAO e estimativa de desempenho,
e so o teto de cada descritor. Nao citar (ii) como desempenho do metodo.

Uso:
  ANOTACAO=/home/juan/V126_anotacao_virus_receptor.tsv \
  python3 V132_separabilidade_vs_transferencia.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv
import numpy as np
from scipy.stats import rankdata

DIR = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
REG = os.environ.get("REGISTRO_INCLUSAO",
                     "/home/juan/repo_a71_limpo/data/benchmark/results/V94_inclusao.tsv")
ANOT = os.environ.get("ANOTACAO", os.path.expanduser("~/V126_anotacao_virus_receptor.tsv"))
B = 5000

print("=" * 78)
print("V132 - separabilidade vs transferencia de limiar")
print("=" * 78)

arquivos = sorted(glob.glob(os.path.join(DIR, "*_descritores.tsv")))
if not arquivos:
    sys.exit("ERRO: nenhum *_descritores.tsv em %s" % DIR)
if not os.path.exists(REG):
    sys.exit("ERRO: registro de inclusao ausente em %s." % REG)
inc = set()
with open(REG, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if (r.get("veredito") or "").strip().lower().startswith("inclu"):
            inc.add((r.get("complexo") or "").strip().upper())
arquivos = [a for a in arquivos if os.path.basename(a).split("_")[0].upper() in inc]
print("registro: %s  ->  %d complexos" % (REG, len(arquivos)))


def rotulo(v):
    s = str(v).strip().lower()
    if s in ("1", "yes", "sim", "true", "y", "t"):
        return 1.0
    if s in ("0", "no", "nao", "false", "n", "f", ""):
        return 0.0
    try:
        return 1.0 if float(s) > 0 else 0.0
    except ValueError:
        return np.nan


dados = {}
for a in arquivos:
    pdb = os.path.basename(a).split("_")[0].upper()
    with open(a, newline="") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    X = np.array([[float(r["sasa_1.4"]), float(r["shell_pct"]),
                   float(r["cone_45_30"])] for r in linhas])
    y = np.array([rotulo(r["contato"]) for r in linhas])
    ok = ~(np.isnan(X).any(1) | np.isnan(y))
    dados[pdb] = (X[ok], y[ok])
complexos = sorted(dados)

if not os.path.exists(ANOT):
    sys.exit("ERRO: anotacao ausente em %s. Rode o V126 primeiro." % ANOT)
with open(ANOT, newline="") as fh:
    rr = list(csv.DictReader(fh, delimiter="\t"))
cab = list(rr[0].keys())
c_pdb = next((k for k in cab if k.strip().lower() in
              {"complexo", "pdb", "pdb_id", "codigo"}), None)
c_vir = next((k for k in cab if k.strip().lower() in
              {"virus", "virus_norm", "organismo", "organism", "virus_mmcif"}), None)
if not c_pdb or not c_vir:
    sys.exit("ERRO: colunas de complexo/virus nao encontradas: %s" % cab)
SIN = {"seneca valley virus": "senecavirus a", "senecavirus a": "senecavirus a",
       "seneca valley virus 001": "senecavirus a"}
grupo = {}
for r in rr:
    p = (r.get(c_pdb) or "").strip().upper()
    if p:
        grupo[p] = SIN.get((r.get(c_vir) or "").strip().lower(),
                           (r.get(c_vir) or "").strip().lower())
if [p for p in complexos if p not in grupo]:
    sys.exit("ERRO: anotacao incompleta.")

Xtudo = np.vstack([dados[p][0] for p in complexos])
ytudo = np.concatenate([dados[p][1] for p in complexos])


def auc(score, label):
    p, n = int((label == 1).sum()), int((label == 0).sum())
    if p == 0 or n == 0:
        return np.nan
    r = rankdata(score)
    return (r[label == 1].sum() - p * (p + 1) / 2.0) / (p * n)


DESC = [("SASA", 0), ("radial", 1), ("cone", 2)]
dirn = {}
for nome, j in DESC:
    dirn[nome] = 1.0 if auc(Xtudo[:, j], ytudo) >= 0.5 else -1.0


def sens_spec(v, y, t):
    pred = (v >= t).astype(int)
    tp = ((pred == 1) & (y == 1)).sum(); fn = ((pred == 0) & (y == 1)).sum()
    tn = ((pred == 0) & (y == 0)).sum(); fp = ((pred == 1) & (y == 0)).sum()
    return (tp / (tp + fn) if (tp + fn) else np.nan,
            tn / (tn + fp) if (tn + fp) else np.nan)


def limiar_para_sens(v, y, alvo):
    """maior limiar que ainda atinge o alvo de sensibilidade"""
    cand = np.unique(v)
    ok = [t for t in cand if ((v >= t) & (y == 1)).sum() >= alvo * max(y.sum(), 1) - 1e-9]
    return max(ok) if ok else cand.min()


gs = np.array([grupo[p] for p in complexos])
grupos = sorted(set(gs))
rng = np.random.default_rng(20261215)


def boot(d):
    out = []
    for _ in range(B):
        sel = [grupos[i] for i in rng.integers(0, len(grupos), len(grupos))]
        idx = np.concatenate([np.flatnonzero(gs == k) for k in sel])
        v = d[idx]; v = v[np.isfinite(v)]
        if len(v):
            out.append(v.mean())
    out = np.array(out)
    return np.percentile(out, [2.5, 97.5]) if len(out) > 100 else (np.nan, np.nan)


for alvo in (0.80, 0.90, 0.95):
    print("\n" + "=" * 78)
    print("SENSIBILIDADE ALVO %.2f" % alvo)
    print("=" * 78)
    transf = {n: [] for n, _ in DESC}      # (i)  limiar LOCO
    teto = {n: [] for n, _ in DESC}        # (ii) limiar otimo no proprio complexo
    for p in complexos:
        Xa, ya = dados[p]
        Xt = np.vstack([dados[q][0] for q in complexos if q != p])
        yt = np.concatenate([dados[q][1] for q in complexos if q != p])
        for nome, j in DESC:
            va, vt = Xa[:, j] * dirn[nome], Xt[:, j] * dirn[nome]
            t_loco = limiar_para_sens(vt, yt, alvo)
            s_i, e_i = sens_spec(va, ya, t_loco)
            # teto: limiar no proprio complexo, na MESMA sensibilidade realizada
            t_in = limiar_para_sens(va, ya, s_i if np.isfinite(s_i) else alvo)
            s_ii, e_ii = sens_spec(va, ya, t_in)
            transf[nome].append((s_i, e_i))
            teto[nome].append((s_ii, e_ii))

    print("%-8s %10s %10s %10s %10s"
          % ("", "sens (i)", "spec (i)", "spec (ii)", "perda"))
    print("-" * 78)
    for nome, _ in DESC:
        si = np.array([x[0] for x in transf[nome]], float)
        ei = np.array([x[1] for x in transf[nome]], float)
        eii = np.array([x[1] for x in teto[nome]], float)
        print("%-8s %10.4f %10.4f %10.4f %10.4f"
              % (nome, np.nanmean(si), np.nanmean(ei), np.nanmean(eii),
                 np.nanmean(eii - ei)))
    print("-" * 78)
    for nome in ("radial", "SASA"):
        ec = np.array([x[1] for x in teto["cone"]], float)
        eo = np.array([x[1] for x in teto[nome]], float)
        d = ec - eo
        lo, hi = boot(d)
        print("  SEPARABILIDADE  spec teto  cone - %-6s %+.4f  IC95%% (%+.4f, %+.4f)  %s"
              % (nome, np.nanmean(d), lo, hi,
                 "exclui zero" if (lo > 0 or hi < 0) else "inclui zero"))
        pc = np.array([x[1] for x in teto["cone"]], float) - \
             np.array([x[1] for x in transf["cone"]], float)
        po = np.array([x[1] for x in teto[nome]], float) - \
             np.array([x[1] for x in transf[nome]], float)
        d2 = po - pc    # positivo = o outro perde mais ao transferir
        lo2, hi2 = boot(d2)
        print("  TRANSFERENCIA   perda %-6s - perda cone  %+.4f  IC95%% (%+.4f, %+.4f)  %s"
              % (nome, np.nanmean(d2), lo2, hi2,
                 "exclui zero" if (lo2 > 0 or hi2 < 0) else "inclui zero"))

print("\n" + "=" * 78)
print("COMO LER")
print("  separabilidade positiva e transferencia ~zero -> o cone separa melhor")
print("    dentro de cada capsideo; a frase do artigo e sobre o descritor.")
print("  separabilidade ~zero e transferencia positiva -> os tres separam")
print("    parecido, mas so o limiar do cone atravessa capsideos; a frase do")
print("    artigo e sobre o limiar fixo, nao sobre o descritor.")
print("  as duas positivas -> diga as duas, nessa ordem.")
print("  spec (ii) usa os rotulos do proprio complexo. E teto, nao desempenho.")
print("=" * 78)
print("\nSOMENTE LEITURA. Nada foi alterado.")
