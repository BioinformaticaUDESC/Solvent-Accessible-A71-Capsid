#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V130 - (A) dispersao entre virus  (B) triagem sem treino: cone vs radial vs SASA

SOMENTE LEITURA. Nao altera nem sobrescreve nada.

POR QUE ESTE SCRIPT EXISTE
--------------------------
O V129 mediu Spearman entre AUC(radial) e (M5-M3) e deu -0.945, estavel nas
tres formas (bruta, logito, normalizada) e fora do grupo mais influente.
Eu li isso como "o cone recupera o que o raio perde". A leitura esta ERRADA.
Os tres controles corrigem o TETO aritmetico, mas nenhum corrige o fato de que
M3 CONTEM o radial: onde o radial e bom, M3 e alto e a diferenca M5-M3 e
empurrada para baixo por construcao. Por isso as tres formas concordaram -
elas compartilham o mesmo confundidor, logo a concordancia nao era evidencia
independente.

O controle sem componente compartilhado (nenhum dos dois lados contem radial),
calculado sobre a tabela impressa do V129:
    rho(AUC radial, AUC cone)      = +0.890  (p = 3e-08)
    rho(AUC radial, M4 cone - M1 SASA) = +0.433  (p = 0.044)
Ou seja: o cone vai MELHOR onde o radial vai melhor. Os dois nao sao
complementares - sao correlacionados, como ja se sabia por residuo
(rho mediano -0.940). A hipotese de ganho condicional cai.

O que sobra dos mesmos dados, e que e verificavel: o cone VARIA MENOS entre
virus. Media, desvio e pior caso por complexo (tabela do V129):
    M2 radial   media 0.808   dp 0.130   min 0.590
    M3 S+R      media 0.863   dp 0.084   min 0.683
    M4 cone     media 0.882   dp 0.067   min 0.759
Este script poe intervalo nisso, reamostrando GRUPOS DE VIRUS, e nao complexos.

(B) A comparacao que de fato sustenta o artigo nunca foi feita: a triagem do
artigo e SEM TREINO (um limiar geometrico), enquanto M3 e um modelo AJUSTADO.
Aqui o cone entra com o limiar pre-registrado e o radial e o SASA recebem o
limiar que reproduz A MESMA SENSIBILIDADE, por complexo. Assim nenhuma
vantagem pode vir de escolha de corte.

Uso:
  ANOTACAO=/home/juan/V126_anotacao_virus_receptor.tsv LIMIAR_CONE=106 \
  python3 V130_robustez_e_triagem.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv
import numpy as np
from scipy.stats import rankdata

DIR = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
REG = os.environ.get("REGISTRO_INCLUSAO",
                     "/home/juan/repo_a71_limpo/data/benchmark/results/V94_inclusao.tsv")
ANOT = os.environ.get("ANOTACAO", os.path.expanduser("~/V126_anotacao_virus_receptor.tsv"))
LIM_CONE = float(os.environ.get("LIMIAR_CONE", "106"))
B = 5000

print("=" * 78)
print("V130 - dispersao entre virus e triagem sem treino")
print("=" * 78)
print("limiar do cone usado: %g  (pre-registrado; mude com LIMIAR_CONE=)" % LIM_CONE)

# ------------------------------------------------------------------ dados
arquivos = sorted(glob.glob(os.path.join(DIR, "*_descritores.tsv")))
if not arquivos:
    sys.exit("ERRO: nenhum *_descritores.tsv em %s" % DIR)
if not os.path.exists(REG):
    sys.exit("ERRO: registro de inclusao ausente em %s. Nao vou adivinhar o conjunto." % REG)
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

# --------------------------------------------------------------- anotacao
if not os.path.exists(ANOT):
    sys.exit("ERRO: anotacao ausente em %s. Rode o V126 primeiro." % ANOT)
with open(ANOT, newline="") as fh:
    rr = list(csv.DictReader(fh, delimiter="\t"))
cab = list(rr[0].keys())


def acha(c):
    for k in cab:
        if k.strip().lower() in c:
            return k
    return None


c_pdb = acha({"complexo", "pdb", "pdb_id", "codigo"})
c_vir = acha({"virus", "virus_norm", "organismo", "organism", "virus_mmcif"})
if not c_pdb or not c_vir:
    sys.exit("ERRO: colunas de complexo/virus nao encontradas em %s: %s" % (ANOT, cab))
SIN = {"seneca valley virus": "senecavirus a", "senecavirus a": "senecavirus a",
       "seneca valley virus 001": "senecavirus a"}
grupo = {}
for r in rr:
    p = (r.get(c_pdb) or "").strip().upper()
    v = (r.get(c_vir) or "").strip().lower()
    if p:
        grupo[p] = SIN.get(v, v)
falta = [p for p in complexos if p not in grupo]
if falta:
    sys.exit("ERRO: sem anotacao para %s." % ", ".join(falta))
print("anotacao: %s  (complexo='%s', virus='%s')" % (ANOT, c_pdb, c_vir))

# ------------------------------------------------------------- AUC por complexo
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
        gr = X.T @ (y - p) - l2 * b
        try:
            passo = np.linalg.solve(H, gr)
        except np.linalg.LinAlgError:
            break
        b = b + passo
        if np.abs(passo).max() < 1e-8:
            break
    return b


MODELOS = [("M1 SASA", [0]), ("M2 radial", [1]), ("M3 S+R", [0, 1]),
           ("M4 cone", [2]), ("M5 S+R+C", [0, 1, 2])]
usados, A = [], []
for alvo in complexos:
    Xa, ya = dados[alvo]
    if ya.sum() == 0 or ya.sum() == len(ya):
        continue
    Xt = np.vstack([dados[p][0] for p in complexos if p != alvo])
    yt = np.concatenate([dados[p][1] for p in complexos if p != alvo])
    mu, sd = Xt.mean(0), Xt.std(0); sd[sd == 0] = 1.0
    A.append([auc(np.column_stack([np.ones(len(Xa)), (Xa[:, c] - mu[c]) / sd[c]])
                  @ logistica((Xt[:, c] - mu[c]) / sd[c], yt), ya) for _, c in MODELOS])
    usados.append(alvo)
A = np.array(A); usados = np.array(usados)
g = np.array([grupo[p] for p in usados]); grupos = sorted(set(g))
rng = np.random.default_rng(20261215)


def boot_grupos(fn):
    """reamostra GRUPOS; dentro do grupo entram todos os complexos dele"""
    out = []
    for _ in range(B):
        sel = [grupos[i] for i in rng.integers(0, len(grupos), len(grupos))]
        idx = np.concatenate([np.flatnonzero(g == k) for k in sel])
        out.append(fn(idx))
    out = np.array([v for v in out if np.isfinite(v)])
    return np.percentile(out, [2.5, 97.5]) if len(out) > 100 else (np.nan, np.nan)


print("\n" + "=" * 78)
print("(A) DISPERSAO ENTRE COMPLEXOS  (IC95%% reamostrando %d grupos de virus)" % len(grupos))
print("=" * 78)
print("%-10s %16s %16s %16s" % ("modelo", "media", "desvio padrao", "pior complexo"))
print("-" * 78)
for j, (m, _) in enumerate(MODELOS):
    v = A[:, j]
    l1, h1 = boot_grupos(lambda i, j=j: A[i, j].mean())
    l2_, h2 = boot_grupos(lambda i, j=j: A[i, j].std(ddof=1))
    l3, h3 = boot_grupos(lambda i, j=j: A[i, j].min())
    print("%-10s %6.3f (%.3f-%.3f) %6.3f (%.3f-%.3f) %6.3f (%.3f-%.3f)"
          % (m, v.mean(), l1, h1, v.std(ddof=1), l2_, h2, v.min(), l3, h3))
print("-" * 78)
print("comparacoes pareadas de dispersao (cone contra a combinacao ajustada):")
j3 = [m for m, _ in MODELOS].index("M3 S+R")
j4 = [m for m, _ in MODELOS].index("M4 cone")
for rot, fn in (("desvio padrao  M4 - M3",
                 lambda i: A[i, j4].std(ddof=1) - A[i, j3].std(ddof=1)),
                ("pior complexo  M4 - M3",
                 lambda i: A[i, j4].min() - A[i, j3].min())):
    obs = fn(np.arange(len(usados)))
    lo, hi = boot_grupos(fn)
    print("  %-24s %+.3f  IC95%% (%+.3f, %+.3f)  %s"
          % (rot, obs, lo, hi,
             "exclui zero" if (lo > 0 or hi < 0) else "inclui zero"))
print("\nATENCAO: desvio padrao e minimo sobre %d complexos sao instaveis;" % len(usados))
print("o minimo depende de UM complexo. Leia pelo intervalo, nao pelo ponto.")

# ------------------------------------------- (B) triagem sem treino
print("\n" + "=" * 78)
print("(B) TRIAGEM SEM TREINO - cone no limiar pre-registrado, radial e SASA")
print("    recebem o limiar que REPRODUZ A MESMA SENSIBILIDADE, por complexo")
print("=" * 78)

# direcao de cada descritor, decidida pelos dados agrupados e impressa
Xtudo = np.vstack([dados[p][0] for p in usados])
ytudo = np.concatenate([dados[p][1] for p in usados])
dir_ = {}
for j, nome in ((0, "SASA"), (1, "radial"), (2, "cone")):
    a = auc(Xtudo[:, j], ytudo)
    dir_[nome] = +1 if a >= 0.5 else -1
    print("  direcao %-7s AUC bruta %.3f  ->  contato quando valor %s"
          % (nome, a, "ALTO" if dir_[nome] > 0 else "BAIXO"))


def metricas(pred, y):
    tp = float(((pred == 1) & (y == 1)).sum()); fp = float(((pred == 1) & (y == 0)).sum())
    tn = float(((pred == 0) & (y == 0)).sum()); fn = float(((pred == 0) & (y == 1)).sum())
    return dict(sens=tp / max(tp + fn, 1), spec=tn / max(tn + fp, 1),
                ppv=tp / max(tp + fp, 1), npv=tn / max(tn + fn, 1),
                frac_neg=(tn + fn) / max(len(y), 1))


linhas = []
for p in usados:
    X, y = dados[p]
    # mesma convencao para os tres: v = valor * direcao, predito positivo se v >= t
    vc = X[:, 2] * dir_["cone"]
    mc = metricas((vc >= LIM_CONE * dir_["cone"]).astype(int), y)
    linha = {"pdb": p, "virus": grupo[p], "n": len(y), "cont": int(y.sum()),
             "cone": mc}
    # radial e SASA: limiar que iguala a sensibilidade do cone neste complexo
    for j, nome in ((1, "radial"), (0, "sasa")):
        v = X[:, j] * dir_[{"radial": "radial", "sasa": "SASA"}[nome]]
        alvo = mc["sens"]
        cand = np.unique(v)
        melhor, dmelhor = None, None
        for t in cand:
            pr = (v >= t).astype(int)
            s = metricas(pr, y)["sens"]
            d = abs(s - alvo)
            if dmelhor is None or d < dmelhor - 1e-12:
                melhor, dmelhor = t, d
        linha[nome] = metricas((v >= melhor).astype(int), y)
        linha[nome + "_dsens"] = dmelhor
    linhas.append(linha)

print("\n%-7s %5s %7s %7s %7s %7s %7s %7s %7s"
      % ("PDB", "cont", "sensC", "specC", "specR", "specS", "npvC", "npvR", "npvS"))
print("-" * 78)
for L in linhas:
    print("%-7s %5d %7.3f %7.3f %7.3f %7.3f %7.4f %7.4f %7.4f"
          % (L["pdb"], L["cont"], L["cone"]["sens"], L["cone"]["spec"],
             L["radial"]["spec"], L["sasa"]["spec"],
             L["cone"]["npv"], L["radial"]["npv"], L["sasa"]["npv"]))
print("-" * 78)
for k in ("sens", "spec", "npv", "ppv"):
    print("media  %-5s  cone %.4f   radial %.4f   SASA %.4f"
          % (k, np.mean([L["cone"][k] for L in linhas]),
             np.mean([L["radial"][k] for L in linhas]),
             np.mean([L["sasa"][k] for L in linhas])))
dmax = max(max(L["radial_dsens"], L["sasa_dsens"]) for L in linhas)
print("\nmaior desvio de sensibilidade no pareamento: %.4f" % dmax)
print("(se for grande, o pareamento falhou nesse complexo e a comparacao nao vale)")

gs = np.array([L["virus"] for L in linhas])
for k in ("spec", "npv"):
    for nome in ("radial", "sasa"):
        d = np.array([L["cone"][k] - L[nome][k] for L in linhas])
        def fn(i, d=d): return d[i].mean()
        lo, hi = boot_grupos(fn)
        print("  %-4s cone - %-6s  %+.4f  IC95%% (%+.4f, %+.4f)  %s"
              % (k, nome, d.mean(), lo, hi,
                 "exclui zero" if (lo > 0 or hi < 0) else "inclui zero"))

print("\nleitura: nesta comparacao nenhum dos tres foi ajustado e todos operam na")
print("mesma sensibilidade, entao diferenca de especificidade ou de VPN nao pode")
print("vir de escolha de limiar. E a comparacao que corresponde ao que o artigo")
print("propoe - uma triagem geometrica, nao um classificador treinado.")
print("\nSOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
