#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V127 (= V124, reenviado) - o cone supera a combinacao simples de SASA + posicao radial?

SOMENTE LEITURA. Responde ao item 2.1 do parecer do Reviewer #1:
"o descritor supera SASA e profundidade radial individualmente, mas nao foi
demonstrado que supera uma combinacao simples dessas variaveis."

Desenho:
  - regressao logistica ajustada por LEAVE-ONE-COMPLEX-OUT: treina em 21
    complexos, prediz no 22o. Nenhum modelo ve o complexo onde e avaliado.
  - cinco modelos:
      M1  SASA 1.4 A
      M2  posicao radial
      M3  SASA + radial            <- o controle que o parecer exige
      M4  cone 45/30               <- o descritor do artigo
      M5  SASA + radial + cone     <- o cone acrescenta sobre a combinacao?
  - AUC por complexo, diferenca pareada M4-M3 e M5-M3, bootstrap por complexo.

Regressao logistica por IRLS em numpy, sem dependencia externa, para o
resultado nao depender de versao de biblioteca.

Uso:
  python3 V127_combinacao_por_complexo.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv
import numpy as np
from scipy.stats import rankdata

DIR = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
REG = os.environ.get("REGISTRO_INCLUSAO",
                     "/home/juan/repo_a71_limpo/data/benchmark/results/V94_inclusao.tsv")
B = 5000

print("=" * 78)
print("V127 - cone contra a combinacao SASA + radial")
print("=" * 78)

arquivos = sorted(glob.glob(os.path.join(DIR, "*_descritores.tsv")))
if not arquivos:
    sys.exit("ERRO: nenhum *_descritores.tsv em %s" % DIR)

if os.path.exists(REG):
    inc = set()
    with open(REG, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if (r.get("veredito") or "").strip().lower().startswith("inclu"):
                inc.add((r.get("complexo") or "").strip().upper())
    arquivos = [a for a in arquivos
                if os.path.basename(a).split("_")[0].upper() in inc]
    print("registro: %s  ->  %d complexos" % (REG, len(arquivos)))
else:
    print("AVISO: registro ausente; usando as %d tabelas." % len(arquivos))

with open(arquivos[0], newline="") as fh:
    cab = next(csv.reader(fh, delimiter="\t"))
print("colunas disponiveis: %s" % cab)
for c in ("sasa_1.4", "shell_pct", "cone_45_30", "contato"):
    if c not in cab:
        sys.exit("ERRO: coluna '%s' ausente. Disponiveis: %s" % (c, cab))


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
n_tot = sum(len(y) for _, y in dados.values())
n_ct = int(sum(y.sum() for _, y in dados.values()))
print("\n%d complexos | %d residuos | %d contatos (%.2f%%)"
      % (len(complexos), n_tot, n_ct, 100 * n_ct / n_tot))


def auc(score, label):
    label = np.asarray(label)
    p, n = int((label == 1).sum()), int((label == 0).sum())
    if p == 0 or n == 0:
        return np.nan
    r = rankdata(score)
    return (r[label == 1].sum() - p * (p + 1) / 2.0) / (p * n)


def logistica(X, y, l2=1e-3, iters=50):
    """IRLS com regularizacao leve; determinista, sem dependencia externa."""
    X = np.column_stack([np.ones(len(X)), X])
    b = np.zeros(X.shape[1])
    for _ in range(iters):
        z = np.clip(X @ b, -30, 30)
        p = 1.0 / (1.0 + np.exp(-z))
        W = np.clip(p * (1 - p), 1e-6, None)
        H = X.T @ (X * W[:, None]) + l2 * np.eye(X.shape[1])
        g = X.T @ (y - p) - l2 * b
        try:
            passo = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
        b = b + passo
        if np.abs(passo).max() < 1e-8:
            break
    return b


def prediz(b, X):
    return np.column_stack([np.ones(len(X)), X]) @ b


MODELOS = [("M1 SASA 1.4", [0]), ("M2 radial", [1]), ("M3 SASA+radial", [0, 1]),
           ("M4 cone 45/30", [2]), ("M5 SASA+radial+cone", [0, 1, 2])]

print("\nAUC por complexo, modelos ajustados em leave-one-complex-out")
print("\n%-7s %5s" % ("PDB", "cont") + "".join("%14s" % m for m, _ in MODELOS))
print("-" * (13 + 14 * len(MODELOS)))

res = {m: [] for m, _ in MODELOS}
usados = []
for alvo in complexos:
    Xa, ya = dados[alvo]
    if ya.sum() == 0 or ya.sum() == len(ya):
        continue
    Xt = np.vstack([dados[p][0] for p in complexos if p != alvo])
    yt = np.concatenate([dados[p][1] for p in complexos if p != alvo])
    mu, sd = Xt.mean(0), Xt.std(0)
    sd[sd == 0] = 1.0
    linha = []
    for m, cols in MODELOS:
        b = logistica((Xt[:, cols] - mu[cols]) / sd[cols], yt)
        s = prediz(b, (Xa[:, cols] - mu[cols]) / sd[cols])
        a = auc(s, ya)
        res[m].append(a); linha.append(a)
    usados.append(alvo)
    print("%-7s %5d" % (alvo, int(ya.sum())) + "".join("%14.3f" % v for v in linha))

print("-" * (13 + 14 * len(MODELOS)))
print("%-7s %5s" % ("media", "") + "".join("%14.3f" % np.mean(res[m]) for m, _ in MODELOS))

M3 = np.array(res["M3 SASA+radial"])
M4 = np.array(res["M4 cone 45/30"])
M5 = np.array(res["M5 SASA+radial+cone"])
rng = np.random.default_rng(20261214)

print("\n" + "=" * 78)
print("DIFERENCAS PAREADAS (por complexo, bootstrap de complexos B=%d)" % B)
print("=" * 78)
for rot, dif in (("M4 cone  -  M3 combinacao", M4 - M3),
                 ("M5 com cone  -  M3 sem cone", M5 - M3)):
    bs = np.array([dif[rng.integers(0, len(dif), len(dif))].mean() for _ in range(B)])
    lo, hi = np.percentile(bs, 2.5), np.percentile(bs, 97.5)
    venc = int((dif > 0).sum())
    print("\n%s" % rot)
    print("  media %+.3f   IC95%% (%+.3f, %+.3f)   positivo em %d de %d complexos"
          % (dif.mean(), lo, hi, venc, len(dif)))
    if lo > 0:
        print("  -> o intervalo exclui zero: o cone acrescenta sobre a combinacao")
    elif hi < 0:
        print("  -> o intervalo exclui zero NA DIRECAO OPOSTA: a combinacao e melhor")
    else:
        print("  -> o intervalo inclui zero: nao da para afirmar diferenca")

print("\nleitura para o item 2.1 do parecer:")
print("  se M3 alcancar M4, a pergunta 'por que um descritor novo' fica sem")
print("  resposta e a originalidade cai. Se M4 superar M3 e M5 superar M3,")
print("  o cone carrega informacao que nenhuma combinacao das duas convencionais")
print("  reproduz - que e exatamente o que o parecer pede para demonstrar.")
print("\nSOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
