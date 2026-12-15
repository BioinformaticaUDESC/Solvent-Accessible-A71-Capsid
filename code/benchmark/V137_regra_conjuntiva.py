#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V137 - a regra conjuntiva domina mesmo? (fecha o item 2.4) + mecanismo

SOMENTE LEITURA. Nao altera nem sobrescreve nada.

O QUE FALTAVA NO V136
---------------------
O V136 mostrou, nos alvos 0.90 e 0.95, que a regra "cone baixo E SASA alto" tem
sensibilidade E especificidade medias maiores que o cone sozinho. Mas eu botei
intervalo so na especificidade. Dominancia afirmada apenas na media nao se
sustenta: a media pode esconder troca complexo a complexo.

Aqui:
  1. diferenca pareada de sensibilidade, especificidade e VPN, com bootstrap de
     grupos de virus, para E e OU contra o cone sozinho;
  2. contagem de complexos em que E domina o cone nos DOIS eixos ao mesmo tempo
     (nao basta a media de cada eixo subir separadamente);
  3. mecanismo: entre os residuos que o cone chama de positivo e o SASA rejeita,
     qual e a distribuicao de SASA e quantos sao contato de fato. Se a hipotese
     estiver certa - residuo pouco ocluido na direcao radial mas enterrado - eles
     devem ter SASA baixo e quase nenhum contato.

Uso:
  ANOTACAO=/home/juan/V126_anotacao_virus_receptor.tsv \
  python3 V137_regra_conjuntiva.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv
import numpy as np
from scipy.stats import rankdata

DIR = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
ANOT = os.environ.get("ANOTACAO", os.path.expanduser("~/V126_anotacao_virus_receptor.tsv"))
REG = os.environ.get("REGISTRO_INCLUSAO",
                     os.path.join(os.path.dirname(DIR.rstrip("/")), "results", "V94_inclusao.tsv"))
B = 5000

print("=" * 78)
print("V137 - regra conjuntiva: dominancia e mecanismo")
print("=" * 78)

arquivos = sorted(glob.glob(os.path.join(DIR, "*_descritores.tsv")))
if not os.path.exists(REG):
    sys.exit("ERRO: registro ausente em %s. Passe REGISTRO_INCLUSAO=" % REG)
inc = set()
with open(REG, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if (r.get("veredito") or "").strip().lower().startswith("inclu"):
            inc.add((r.get("complexo") or "").strip().upper())
arquivos = [a for a in arquivos if os.path.basename(a).split("_")[0].upper() in inc]
print("registro: %d complexos" % len(arquivos))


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

grupo = {}
if os.path.exists(ANOT):
    with open(ANOT, newline="") as fh:
        rr = list(csv.DictReader(fh, delimiter="\t"))
    cab = list(rr[0].keys()) if rr else []
    c_pdb = next((k for k in cab if k.strip().lower() in
                  {"complexo", "pdb", "pdb_id", "codigo"}), None)
    c_vir = next((k for k in cab if k.strip().lower() in
                  {"virus", "virus_norm", "organismo", "organism", "virus_mmcif"}), None)
    SIN = {"seneca valley virus": "senecavirus a", "senecavirus a": "senecavirus a"}
    if c_pdb and c_vir:
        for r in rr:
            p = (r.get(c_pdb) or "").strip().upper()
            if p:
                v = (r.get(c_vir) or "").strip().lower()
                grupo[p] = SIN.get(v, v)
gs = np.array([grupo.get(p, p) for p in complexos])
grupos = sorted(set(gs))
print("grupos de virus: %d" % len(grupos))

Xtudo = np.vstack([dados[p][0] for p in complexos])
ytudo = np.concatenate([dados[p][1] for p in complexos])


def auc(score, label):
    pp, nn = int((label == 1).sum()), int((label == 0).sum())
    if pp == 0 or nn == 0:
        return np.nan
    r = rankdata(score)
    return (r[label == 1].sum() - pp * (pp + 1) / 2.0) / (pp * nn)


dc = 1.0 if auc(Xtudo[:, 2], ytudo) >= 0.5 else -1.0
ds = 1.0 if auc(Xtudo[:, 0], ytudo) >= 0.5 else -1.0
print("direcao: cone %+g, SASA %+g" % (dc, ds))


def met(pred, y):
    tp = ((pred == 1) & (y == 1)).sum(); fn = ((pred == 0) & (y == 1)).sum()
    tn = ((pred == 0) & (y == 0)).sum(); fp = ((pred == 1) & (y == 0)).sum()
    return (tp / (tp + fn) if (tp + fn) else np.nan,
            tn / (tn + fp) if (tn + fp) else np.nan,
            tn / (tn + fn) if (tn + fn) else np.nan)


def lim_simples(v, y, alvo):
    cand = np.unique(v)
    ok = [t for t in cand if ((v >= t) & (y == 1)).sum() >= alvo * max(y.sum(), 1) - 1e-9]
    return max(ok) if ok else cand.min()


def lim_par(vc, vs, y, alvo, modo, n=60):
    pos = y == 1
    vcp, vsp = vc[pos], vs[pos]
    minimo = alvo * max(int(pos.sum()), 1) - 1e-9
    gc = np.unique(np.quantile(vc, np.linspace(0, 1, n)))
    gsv = np.unique(np.quantile(vs, np.linspace(0, 1, n)))
    melhor, best = None, -1.0
    for tc in gc:
        mcp = vcp >= tc
        ok = [ts for ts in gsv
              if (int((mcp & (vsp >= ts)).sum()) if modo == "E"
                  else int((mcp | (vsp >= ts)).sum())) >= minimo]
        if not ok:
            continue
        ts = max(ok)
        pred = (((vc >= tc) & (vs >= ts)) if modo == "E"
                else ((vc >= tc) | (vs >= ts))).astype(int)
        e = met(pred, y)[1]
        if np.isfinite(e) and e > best:
            melhor, best = (tc, ts), e
    return melhor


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


REG_ = ("cone", "cone E SASA", "cone OU SASA")
for alvo in (0.80, 0.90, 0.95):
    print("\n" + "=" * 78)
    print("SENSIBILIDADE ALVO %.2f" % alvo)
    print("=" * 78)
    acc = {r: {"s": [], "e": [], "v": []} for r in REG_}
    for p in complexos:
        Xa, ya = dados[p]
        Xt = np.vstack([dados[q][0] for q in complexos if q != p])
        yt = np.concatenate([dados[q][1] for q in complexos if q != p])
        vca, vct = Xa[:, 2] * dc, Xt[:, 2] * dc
        vsa, vst = Xa[:, 0] * ds, Xt[:, 0] * ds
        pr = {"cone": (vca >= lim_simples(vct, yt, alvo)).astype(int)}
        for modo, nome in (("E", "cone E SASA"), ("OU", "cone OU SASA")):
            par = lim_par(vct, vst, yt, alvo, modo)
            pr[nome] = None if par is None else \
                (((vca >= par[0]) & (vsa >= par[1])) if modo == "E"
                 else ((vca >= par[0]) | (vsa >= par[1]))).astype(int)
        for r in REG_:
            if pr[r] is None:
                acc[r]["s"].append(np.nan); acc[r]["e"].append(np.nan); acc[r]["v"].append(np.nan)
            else:
                s, e, v = met(pr[r], ya)
                acc[r]["s"].append(s); acc[r]["e"].append(e); acc[r]["v"].append(v)

    print("  %-14s %9s %9s %9s" % ("", "sens", "spec", "VPN"))
    for r in REG_:
        print("  %-14s %9.4f %9.4f %9.4f"
              % (r, np.nanmean(acc[r]["s"]), np.nanmean(acc[r]["e"]), np.nanmean(acc[r]["v"])))

    print("\n  diferencas pareadas contra o cone sozinho (bootstrap de %d grupos):" % len(grupos))
    for r in ("cone E SASA", "cone OU SASA"):
        for k, nome in (("s", "sens"), ("e", "spec"), ("v", "VPN ")):
            d = np.array(acc[r][k], float) - np.array(acc["cone"][k], float)
            lo, hi = boot(d)
            print("    %-13s %s  %+.4f  IC95%% (%+.4f, %+.4f)  %s"
                  % (r, nome, np.nanmean(d), lo, hi,
                     "exclui zero" if (lo > 0 or hi < 0) else "inclui zero"))

    # dominancia complexo a complexo: precisa subir nos DOIS eixos
    ds_ = np.array(acc["cone E SASA"]["s"], float) - np.array(acc["cone"]["s"], float)
    de_ = np.array(acc["cone E SASA"]["e"], float) - np.array(acc["cone"]["e"], float)
    ok = np.isfinite(ds_) & np.isfinite(de_)
    EPS = 1e-9
    melhor_s, pior_s = ds_ > EPS, ds_ < -EPS
    melhor_e, pior_e = de_ > EPS, de_ < -EPS
    # categorias mutuamente exclusivas - um empate exato nao pode contar nos dois lados
    dom = int((ok & ~pior_s & ~pior_e & (melhor_s | melhor_e)).sum())
    perde = int((ok & ~melhor_s & ~melhor_e & (pior_s | pior_e)).sum())
    empata = int((ok & ~melhor_s & ~melhor_e & ~pior_s & ~pior_e).sum())
    troca = int(ok.sum()) - dom - perde - empata
    print("\n  E contra cone, complexo a complexo (categorias exclusivas):")
    print("    domina (melhor em um eixo, pior em nenhum): %d" % dom)
    print("    perde  (pior em um eixo, melhor em nenhum): %d" % perde)
    print("    empata exatamente nos dois eixos:           %d" % empata)
    print("    troca um eixo pelo outro:                   %d" % troca)
    print("    total: %d" % int(ok.sum()))

# ----------------------------------------------------- mecanismo
print("\n" + "=" * 78)
print("MECANISMO - quem o SASA remove dos positivos do cone")
print("=" * 78)
print("hipotese: residuo com pouca massa no cone radial mas enterrado no capsideo.")
print("se certa, os removidos tem SASA baixo e quase nenhum e contato.\n")
alvo = 0.95
tot_rem, tot_rem_ct, sasas_rem, sasas_fica = 0, 0, [], []
for p in complexos:
    Xa, ya = dados[p]
    Xt = np.vstack([dados[q][0] for q in complexos if q != p])
    yt = np.concatenate([dados[q][1] for q in complexos if q != p])
    vca, vct = Xa[:, 2] * dc, Xt[:, 2] * dc
    vsa, vst = Xa[:, 0] * ds, Xt[:, 0] * ds
    par = lim_par(vct, vst, yt, alvo, "E")
    if par is None:
        continue
    tc, ts = par
    pos_cone = vca >= tc
    removidos = pos_cone & (vsa < ts)
    mantidos = pos_cone & (vsa >= ts)
    tot_rem += int(removidos.sum())
    tot_rem_ct += int(ya[removidos].sum())
    sasas_rem.extend(Xa[removidos, 0].tolist())
    sasas_fica.extend(Xa[mantidos, 0].tolist())
sasas_rem = np.array(sasas_rem); sasas_fica = np.array(sasas_fica)
print("residuos chamados positivos pelo cone e removidos pelo SASA: %d" % tot_rem)
print("  destes, contatos de fato: %d (%.2f%%)"
      % (tot_rem_ct, 100.0 * tot_rem_ct / max(tot_rem, 1)))
if len(sasas_rem):
    print("  SASA dos removidos  mediana %7.2f  p90 %7.2f  max %7.2f"
          % (np.median(sasas_rem), np.percentile(sasas_rem, 90), sasas_rem.max()))
if len(sasas_fica):
    print("  SASA dos mantidos   mediana %7.2f  p10 %7.2f  min %7.2f"
          % (np.median(sasas_fica), np.percentile(sasas_fica, 10), sasas_fica.min()))
print("\n  compare com a taxa de contato geral, 4.69%: se a taxa entre os removidos")
print("  for muito menor, o SASA esta removendo falso positivo, nao contato.")

print("\nSOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
