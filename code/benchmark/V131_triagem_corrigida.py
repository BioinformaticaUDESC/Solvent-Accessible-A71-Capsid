#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V131 - triagem sem treino, CORRIGINDO dois defeitos do V130(B)

SOMENTE LEITURA. Nao altera nem sobrescreve nada.

O QUE ESTAVA ERRADO NO V130(B)
------------------------------
1. DESEMPATE ENVIESADO. Ao procurar o limiar do radial/SASA que reproduz a
   sensibilidade do cone, varios limiares empatam na mesma sensibilidade.
   O V130 varria np.unique(v) em ordem crescente e guardava o PRIMEIRO empate,
   que e o limiar minimo - a regra que chama tudo de positivo. Resultado:
   especificidade 0.000 forcada em 16 dos 22 complexos. Entre limiares
   empatados em sensibilidade e preciso escolher o de MAIOR especificidade.
   O vies apontava a favor do cone, que e o pior tipo de erro possivel.

2. VPN DEFINIDA COMO ZERO QUANDO NAO EXISTE. Com tudo predito positivo nao ha
   negativos, logo VPN e indefinida. metricas() devolvia 0/1 = 0, e dai sairam
   as medias "radial 0.3599" e os ganhos "+0.637" - aritmetica sobre casas
   vazias. Agora devolve NaN e o complexo e excluido daquela media, declarado.

3. ALVO DEGENERADO. O limiar pre-registrado 106 da sensibilidade 1.000 em
   muitos complexos. Igualar sensibilidade 1.000 com um limiar so e possivel,
   em varios casos, chamando tudo de positivo - entao o pareamento perde
   sentido justamente onde o cone e mais permissivo. Por isso aqui o limiar e
   ajustado NO CONJUNTO AGREGADO dos outros 21 complexos (leave-one-complex-out),
   nao dentro do complexo avaliado, e a comparacao e repetida em alvos fixos.

DOIS BLOCOS
-----------
  B1  cone no limiar pre-registrado (sem ajuste nenhum) contra radial e SASA
      com limiar ajustado LOCO para a mesma sensibilidade agregada do cone.
  B2  os tres com limiar ajustado LOCO para sensibilidade alvo 0.80/0.90/0.95,
      todos em pe de igualdade.

Uso:
  ANOTACAO=/home/juan/V126_anotacao_virus_receptor.tsv LIMIAR_CONE=106 \
  python3 V131_triagem_corrigida.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv
import numpy as np

DIR = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
REG = os.environ.get("REGISTRO_INCLUSAO",
                     "/home/juan/repo_a71_limpo/data/benchmark/results/V94_inclusao.tsv")
ANOT = os.environ.get("ANOTACAO", os.path.expanduser("~/V126_anotacao_virus_receptor.tsv"))
LIM_CONE = float(os.environ.get("LIMIAR_CONE", "106"))
B = 5000

print("=" * 78)
print("V131 - triagem sem treino (corrige o V130 parte B)")
print("=" * 78)
print("limiar pre-registrado do cone: %g" % LIM_CONE)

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
falta = [p for p in complexos if p not in grupo]
if falta:
    sys.exit("ERRO: sem anotacao para %s." % ", ".join(falta))

# ---------------------------------------------------------------- direcao
Xtudo = np.vstack([dados[p][0] for p in complexos])
ytudo = np.concatenate([dados[p][1] for p in complexos])
from scipy.stats import rankdata


def auc(score, label):
    p, n = int((label == 1).sum()), int((label == 0).sum())
    if p == 0 or n == 0:
        return np.nan
    r = rankdata(score)
    return (r[label == 1].sum() - p * (p + 1) / 2.0) / (p * n)


DESC = [("SASA", 0), ("radial", 1), ("cone", 2)]
dirn = {}
print("\ndirecao de cada descritor (decidida pelos dados, impressa):")
for nome, j in DESC:
    a = auc(Xtudo[:, j], ytudo)
    dirn[nome] = 1.0 if a >= 0.5 else -1.0
    print("  %-7s AUC bruta %.3f  ->  contato quando valor %s"
          % (nome, a, "ALTO" if dirn[nome] > 0 else "BAIXO"))


def met(pred, y):
    """NaN quando a casa nao existe - nunca zero no lugar de indefinido."""
    tp = float(((pred == 1) & (y == 1)).sum()); fp = float(((pred == 1) & (y == 0)).sum())
    tn = float(((pred == 0) & (y == 0)).sum()); fn = float(((pred == 0) & (y == 1)).sum())
    return dict(
        sens=tp / (tp + fn) if (tp + fn) else np.nan,
        spec=tn / (tn + fp) if (tn + fp) else np.nan,
        ppv=tp / (tp + fp) if (tp + fp) else np.nan,
        npv=tn / (tn + fn) if (tn + fn) else np.nan,
        trivial=bool(fn + tn == 0))          # tudo predito positivo


def limiar_para_sens(v, y, alvo):
    """Maior limiar cuja sensibilidade atinge o alvo; entre empates, o de maior
    especificidade (que e justamente o maior limiar). Devolve tambem se a regra
    resultante e trivial."""
    cand = np.unique(v)
    ok = [t for t in cand if ((v >= t) & (y == 1)).sum() >= alvo * max(y.sum(), 1) - 1e-9]
    if not ok:                                   # alvo inatingivel: o menor limiar
        t = cand.min()
    else:
        t = max(ok)                              # <- a correcao do V130
    return t


# --------------------------------------------------------------------- B1
print("\n" + "=" * 78)
print("B1 - cone no limiar pre-registrado %g, sem ajuste nenhum" % LIM_CONE)
print("     radial e SASA com limiar ajustado LOCO para a mesma sensibilidade")
print("=" * 78)

# sensibilidade agregada do cone com o limiar fixo
vc_tudo = Xtudo[:, 2] * dirn["cone"]
sens_cone_global = met((vc_tudo >= LIM_CONE * dirn["cone"]).astype(int), ytudo)["sens"]
print("sensibilidade agregada do cone no limiar fixo: %.4f" % sens_cone_global)

res = {n: [] for n, _ in DESC}
trivial = {n: 0 for n, _ in DESC}
for alvo_pdb in complexos:
    Xa, ya = dados[alvo_pdb]
    Xt = np.vstack([dados[p][0] for p in complexos if p != alvo_pdb])
    yt = np.concatenate([dados[p][1] for p in complexos if p != alvo_pdb])
    for nome, j in DESC:
        va, vt = Xa[:, j] * dirn[nome], Xt[:, j] * dirn[nome]
        if nome == "cone":
            t = LIM_CONE * dirn["cone"]          # pre-registrado, nao ajustado
        else:
            t = limiar_para_sens(vt, yt, sens_cone_global)
        m = met((va >= t).astype(int), ya)
        m["pdb"] = alvo_pdb; m["virus"] = grupo[alvo_pdb]; m["cont"] = int(ya.sum())
        res[nome].append(m)
        trivial[nome] += int(m["trivial"])

print("\n%-7s %5s | %-21s | %-21s | %-21s"
      % ("PDB", "cont", "cone (sens/spec/VPN)", "radial", "SASA"))
print("-" * 78)
for i, p in enumerate(complexos):
    cel = []
    for nome, _ in (("cone", 0), ("radial", 0), ("SASA", 0)):
        m = res[nome][i]
        cel.append("%5.3f %5.3f %6.4f" % (m["sens"], m["spec"], m["npv"])
                   if np.isfinite(m["npv"]) else "%5.3f %5.3f   n/d" % (m["sens"], m["spec"]))
    print("%-7s %5d | %-21s | %-21s | %-21s"
          % (p, res["cone"][i]["cont"], cel[0], cel[1], cel[2]))
print("-" * 78)
for nome, _ in DESC:
    print("  %-7s regras triviais (tudo positivo): %d de %d"
          % (nome, trivial[nome], len(complexos)))

print("\nmedias (complexos com a casa indefinida sao excluidos daquela media):")
print("%-8s %9s %9s %9s %9s" % ("", "sens", "spec", "VPN", "VPP"))
for nome, _ in (("cone", 0), ("radial", 0), ("SASA", 0)):
    linha = []
    for k in ("sens", "spec", "npv", "ppv"):
        v = np.array([m[k] for m in res[nome]], dtype=float)
        v = v[np.isfinite(v)]
        linha.append("%9.4f" % v.mean() if len(v) else "      n/d")
    n_npv = int(np.isfinite([m["npv"] for m in res[nome]]).sum())
    print("%-8s%s   (VPN sobre %d complexos)" % (nome, "".join(linha), n_npv))

gs = np.array([grupo[p] for p in complexos])
grupos = sorted(set(gs))
rng = np.random.default_rng(20261215)


def boot_dif(d, mask):
    """reamostra GRUPOS; usa so complexos com a casa definida nos dois lados"""
    out = []
    for _ in range(B):
        sel = [grupos[i] for i in rng.integers(0, len(grupos), len(grupos))]
        idx = np.concatenate([np.flatnonzero((gs == k) & mask) for k in sel])
        if len(idx) == 0:
            continue
        out.append(d[idx].mean())
    out = np.array(out)
    return (np.percentile(out, [2.5, 97.5]) if len(out) > 100 else (np.nan, np.nan))


print("\ndiferencas pareadas (bootstrap de %d grupos de virus):" % len(grupos))
for k in ("spec", "npv"):
    for nome in ("radial", "SASA"):
        a = np.array([m[k] for m in res["cone"]], dtype=float)
        b = np.array([m[k] for m in res[nome]], dtype=float)
        mask = np.isfinite(a) & np.isfinite(b)
        if mask.sum() < 4:
            print("  %-4s cone - %-6s  casas definidas em so %d complexos: nao comparo"
                  % (k, nome, mask.sum()))
            continue
        d = np.where(mask, a - b, 0.0)
        lo, hi = boot_dif(d, mask)
        print("  %-4s cone - %-6s  %+.4f  IC95%% (%+.4f, %+.4f)  %s  [n=%d]"
              % (k, nome, d[mask].mean(), lo, hi,
                 "exclui zero" if (lo > 0 or hi < 0) else "inclui zero", int(mask.sum())))

# --------------------------------------------------------------------- B2
print("\n" + "=" * 78)
print("B2 - os tres em pe de igualdade: limiar ajustado LOCO para alvo fixo")
print("=" * 78)
for alvo in (0.80, 0.90, 0.95):
    print("\nsensibilidade alvo %.2f" % alvo)
    acc = {n: {"sens": [], "spec": [], "npv": [], "triv": 0} for n, _ in DESC}
    for alvo_pdb in complexos:
        Xa, ya = dados[alvo_pdb]
        Xt = np.vstack([dados[p][0] for p in complexos if p != alvo_pdb])
        yt = np.concatenate([dados[p][1] for p in complexos if p != alvo_pdb])
        for nome, j in DESC:
            va, vt = Xa[:, j] * dirn[nome], Xt[:, j] * dirn[nome]
            t = limiar_para_sens(vt, yt, alvo)
            m = met((va >= t).astype(int), ya)
            for k in ("sens", "spec", "npv"):
                acc[nome][k].append(m[k])
            acc[nome]["triv"] += int(m["trivial"])
    print("  %-8s %9s %9s %9s %8s" % ("", "sens", "spec", "VPN", "triviais"))
    for nome, _ in DESC:
        f = lambda k: np.array(acc[nome][k], dtype=float)
        g_ = lambda k: (np.nanmean(f(k)) if np.isfinite(f(k)).any() else np.nan)
        print("  %-8s %9.4f %9.4f %9.4f %8d"
              % (nome, g_("sens"), g_("spec"), g_("npv"), acc[nome]["triv"]))
    for nome in ("radial", "SASA"):
        for k in ("spec", "npv"):
            a = np.array(acc["cone"][k], dtype=float)
            b = np.array(acc[nome][k], dtype=float)
            mask = np.isfinite(a) & np.isfinite(b)
            if mask.sum() < 4:
                continue
            d = np.where(mask, a - b, 0.0)
            lo, hi = boot_dif(d, mask)
            print("    %-4s cone - %-6s %+.4f  IC95%% (%+.4f, %+.4f)  %s  [n=%d]"
                  % (k, nome, d[mask].mean(), lo, hi,
                     "exclui zero" if (lo > 0 or hi < 0) else "inclui zero",
                     int(mask.sum())))

print("\nSOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
