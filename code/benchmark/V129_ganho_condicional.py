#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V129 - o ganho do cone e condicional? Teste no nivel de grupo + controle de teto.

SOMENTE LEITURA. Nao altera nem sobrescreve nada.

MOTIVO
------
O V127 mostrou, por complexo:
    M4 cone      - M3 SASA+radial : +0.019  IC95% (+0.005, +0.033)   15/22
    M5 com cone  - M3 sem cone    : +0.034  IC95% (-0.006, +0.075)   14/22

Decompondo a mao a tabela impressa pelo V127, os dois numeros vem quase
inteiramente de UM virus (os sete complexos 7VXZ/7VY5/7VY6/7VYK/7VYL/7VYM/7W14,
99 dos 278 contatos):
    M4-M3   dentro desse grupo +0.053 (7/7)   fora +0.003 (8/15)
    M5-M3   dentro desse grupo +0.136 (7/7)   fora -0.015 (7/15)
O bootstrap POR COMPLEXO trata 7 estruturas do mesmo virus como 7 observacoes
independentes. Este script refaz tudo com o grupo como unidade de reamostragem,
que e o que o item 2.1 do parecer cobra.

HIPOTESE POS HOC (declarada como tal)
-------------------------------------
O ganho do cone parece crescer na medida em que a posicao radial sozinha falha.
Spearman entre AUC(radial) e (M5-M3), calculado a mao sobre a tabela do V127:
    rho = -0.944 (n=22)  e  rho = -0.912 (n=15, excluindo aquele grupo)
Isto NAO foi pre-especificado. Foi visto depois dos dados e entra no texto como
observacao pos hoc, nunca como criterio.

CONFUNDIDOR OBRIGATORIO
-----------------------
(M5-M3) tem teto matematico 1-M3. Onde o radial ja e bom, M3 e alto e sobra
pouco espaco para ganhar - parte da correlacao e aritmetica, nao mecanismo.
O script mede a mesma relacao de tres formas e so a concordancia entre elas
sustenta a leitura mecanistica:
    (a) bruta        M5 - M3
    (b) logito       logit(M5) - logit(M3)
    (c) normalizada  (M5 - M3) / (1 - M3)

Uso:
  ANOTACAO=/home/juan/V126_anotacao_virus_receptor.tsv \
  python3 V129_ganho_condicional.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv
import numpy as np
from scipy.stats import rankdata, spearmanr

DIR = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
REG = os.environ.get("REGISTRO_INCLUSAO",
                     "/home/juan/repo_a71_limpo/data/benchmark/results/V94_inclusao.tsv")
ANOT = os.environ.get("ANOTACAO", os.path.expanduser("~/V126_anotacao_virus_receptor.tsv"))
SAIDA = os.environ.get("SAIDA", os.path.expanduser("~/V129_ganho_condicional"))
B = 5000

print("=" * 78)
print("V129 - ganho condicional do cone, no nivel de grupo")
print("=" * 78)

# ---------------------------------------------------------------- dados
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
    sys.exit("ERRO: registro de inclusao ausente em %s. Nao vou adivinhar o conjunto." % REG)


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

# ---------------------------------------------------------- anotacao de virus
if not os.path.exists(ANOT):
    sys.exit("ERRO: anotacao ausente em %s.\n"
             "Rode o V126 primeiro - ele extrai virus/receptor/estudo do mmCIF\n"
             "e grava o TSV. Nao vou inventar a atribuicao de virus." % ANOT)

with open(ANOT, newline="") as fh:
    rr = list(csv.DictReader(fh, delimiter="\t"))
if not rr:
    sys.exit("ERRO: anotacao vazia em %s" % ANOT)
cab = list(rr[0].keys())
print("anotacao: %s" % ANOT)
print("  colunas: %s" % cab)


def acha(cands):
    for c in cab:
        if c.strip().lower() in cands:
            return c
    return None


c_pdb = acha({"complexo", "pdb", "pdb_id", "codigo"})
c_vir = acha({"virus", "virus_norm", "organismo", "organism", "virus_mmcif"})
if c_pdb is None or c_vir is None:
    sys.exit("ERRO: nao achei coluna de complexo e/ou de virus em %s.\n"
             "Colunas presentes: %s\n"
             "Renomeie no TSV ou me diga os nomes." % (ANOT, cab))
print("  usando complexo='%s'  virus='%s'" % (c_pdb, c_vir))

# normalizacao de nomes: unico merge, explicito e impresso
SINONIMOS = {
    "seneca valley virus": "senecavirus a",
    "senecavirus a": "senecavirus a",
    "seneca valley virus 001": "senecavirus a",
}
grupo = {}
brutos = {}
for r in rr:
    p = (r.get(c_pdb) or "").strip().upper()
    v = (r.get(c_vir) or "").strip()
    if not p:
        continue
    k = SINONIMOS.get(v.strip().lower(), v.strip().lower())
    grupo[p] = k
    brutos.setdefault(k, set()).add(v)

faltam = [p for p in complexos if p not in grupo]
if faltam:
    sys.exit("ERRO: sem anotacao para %s. Complete o TSV e rode de novo." % ", ".join(faltam))

print("\n  nomes agrupados (verifique):")
for k in sorted(brutos):
    nomes = sorted(brutos[k])
    marca = "  <- MERGE" if len(nomes) > 1 else ""
    print("    %-34s <- %s%s" % (k, " | ".join(nomes), marca))

# ------------------------------------------------------------------ modelos
def auc(score, label):
    label = np.asarray(label)
    p, n = int((label == 1).sum()), int((label == 0).sum())
    if p == 0 or n == 0:
        return np.nan
    r = rankdata(score)
    return (r[label == 1].sum() - p * (p + 1) / 2.0) / (p * n)


def logistica(X, y, l2=1e-3, iters=50):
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

# AUC por complexo, leave-one-complex-out (identico ao V127: os numeros tem de bater)
usados, cont, A = [], [], []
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
        linha.append(auc(prediz(b, (Xa[:, cols] - mu[cols]) / sd[cols]), ya))
    usados.append(alvo); cont.append(int(ya.sum())); A.append(linha)

A = np.array(A); cont = np.array(cont); usados = np.array(usados)
M1, M2, M3, M4, M5 = (A[:, i] for i in range(5))
g = np.array([grupo[p] for p in usados])
grupos = sorted(set(g))

print("\n%d complexos | %d contatos | %d grupos de virus"
      % (len(usados), cont.sum(), len(grupos)))

# ------------------------------------------------- decomposicao por grupo
print("\n" + "=" * 78)
print("DIFERENCAS POR GRUPO DE VIRUS")
print("=" * 78)
print("%-30s %4s %5s %9s %9s %9s" % ("virus", "n", "cont", "AUC rad", "M4-M3", "M5-M3"))
print("-" * 78)
med4, med5, pesos = [], [], []
for k in grupos:
    s = g == k
    print("%-30s %4d %5d %9.3f %+9.3f %+9.3f"
          % (k[:30], s.sum(), cont[s].sum(), M2[s].mean(),
             (M4 - M3)[s].mean(), (M5 - M3)[s].mean()))
    med4.append((M4 - M3)[s].mean()); med5.append((M5 - M3)[s].mean())
    pesos.append(cont[s].sum())
med4, med5, pesos = np.array(med4), np.array(med5), np.array(pesos)
print("-" * 78)
print("%-30s %4d %5d %9.3f %+9.3f %+9.3f"
      % ("media entre grupos", len(usados), cont.sum(), M2.mean(), med4.mean(), med5.mean()))

rng = np.random.default_rng(20261215)
print("\nbootstrap COM O GRUPO COMO UNIDADE (B=%d, n=%d grupos)" % (B, len(grupos)))
for rot, d in (("M4 cone        -  M3 combinacao", med4),
               ("M5 com cone    -  M3 sem cone  ", med5)):
    bs = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(B)])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print("  %s  %+.3f  IC95%% (%+.3f, %+.3f)  positivo em %d de %d"
          % (rot, d.mean(), lo, hi, int((d > 0).sum()), len(d)))
    print("     -> %s" % ("intervalo exclui zero" if lo > 0 or hi < 0
                          else "intervalo inclui zero: nao da para afirmar diferenca"))

# -------------------------------------------- influencia: tira um grupo de cada vez
print("\n" + "=" * 78)
print("INFLUENCIA: media por complexo RETIRANDO um grupo de cada vez")
print("=" * 78)
print("(se um unico grupo sustenta o resultado, aparece aqui)")
print("%-30s %6s %9s %9s" % ("grupo retirado", "sobram", "M4-M3", "M5-M3"))
print("-" * 78)
print("%-30s %6d %+9.3f %+9.3f" % ("(nenhum)", len(usados), (M4 - M3).mean(), (M5 - M3).mean()))
ordem = sorted(grupos, key=lambda k: -abs((M5 - M3)[g == k].mean() - (M5 - M3).mean()))
for k in ordem:
    s = g != k
    print("%-30s %6d %+9.3f %+9.3f"
          % (k[:30], s.sum(), (M4 - M3)[s].mean(), (M5 - M3)[s].mean()))

# --------------------------------------------- relacao condicional (POS HOC)
print("\n" + "=" * 78)
print("RELACAO CONDICIONAL  -  ANALISE POS HOC, NAO PRE-ESPECIFICADA")
print("=" * 78)


def lg(x):
    x = np.clip(x, 1e-6, 1 - 1e-6)
    return np.log(x / (1 - x))


alvos = [("bruta          M5 - M3", M5 - M3),
         ("logito    logit M5 - logit M3", lg(M5) - lg(M3)),
         ("normalizada  (M5-M3)/(1-M3)", (M5 - M3) / np.clip(1 - M3, 1e-6, None))]

print("\nSpearman entre AUC(radial sozinho) e o ganho do cone:")
for rot, d in alvos:
    r = spearmanr(M2, d)
    # bootstrap com o grupo como unidade
    bs = []
    for _ in range(B):
        sel = [grupos[i] for i in rng.integers(0, len(grupos), len(grupos))]
        idx = np.concatenate([np.flatnonzero(g == k) for k in sel])
        if len(set(M2[idx])) < 3:
            continue
        bs.append(spearmanr(M2[idx], d[idx]).statistic)
    bs = np.array([b for b in bs if np.isfinite(b)])
    lo, hi = (np.percentile(bs, [2.5, 97.5]) if len(bs) > 100 else (np.nan, np.nan))
    print("  %-30s rho %+.3f  p %.2g   IC95%% por grupo (%+.3f, %+.3f)"
          % (rot, r.statistic, r.pvalue, lo, hi))

print("\nmesma relacao DENTRO vs FORA do grupo mais influente:")
k0 = ordem[0]
for rot, d in alvos:
    s = g != k0
    r_all = spearmanr(M2, d).statistic
    r_out = spearmanr(M2[s], d[s]).statistic if s.sum() >= 4 else np.nan
    print("  %-30s todos %+.3f   sem '%s' %+.3f (n=%d)"
          % (rot, r_all, k0[:18], r_out, s.sum()))
print("\n  se rho sobrevive nas tres formas e tambem fora do grupo mais influente,")
print("  a relacao nao e so o teto aritmetico nem um unico virus.")
print("  ATENCAO: AUC(radial) usa os rotulos. Nao e um criterio aplicavel a priori")
print("  para decidir quando usar o cone - e descricao, nao regra de selecao.")

# ------------------------------------------------------------------ saidas
tsv = SAIDA + ".tsv"
with open(tsv, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["complexo", "virus", "contatos", "auc_sasa", "auc_radial",
                "auc_sasa_radial", "auc_cone", "auc_sasa_radial_cone",
                "delta_M4_M3", "delta_M5_M3"])
    for i, p in enumerate(usados):
        w.writerow([p, g[i], cont[i]] + ["%.4f" % v for v in A[i]] +
                   ["%+.4f" % (M4[i] - M3[i]), "%+.4f" % (M5[i] - M3[i])])
print("\ntabela gravada: %s" % tsv)

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(3.4, 3.0), dpi=300)
    ax.axhline(0.0, color="black", lw=0.6)
    ax.scatter(M2, M5 - M3, s=16, facecolors="none", edgecolors="black", linewidths=0.8)
    ax.set_xlabel("AUC, radial position alone", fontsize=8)
    ax.set_ylabel(r"$\Delta$AUC, cone added to SASA + radial", fontsize=8)
    ax.tick_params(labelsize=7, width=0.6)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.6)
    fig.tight_layout()
    fig.savefig(SAIDA + ".png")
    fig.savefig(SAIDA + ".tif", format="tiff", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("figura gravada: %s.png  e  %s.tif" % (SAIDA, SAIDA))
except Exception as e:
    print("figura nao gerada (%s). A tabela acima basta para plotar depois." % e)

print("\nSOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
