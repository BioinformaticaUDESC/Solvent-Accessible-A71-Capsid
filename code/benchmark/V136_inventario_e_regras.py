#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V136 - (A) inventario do que existe  (B) resido 22 do EV-A71  (C) regras conjuntivas
       e disjuntivas (item 2.4 do parecer)

SOMENTE LEITURA. Nao altera, nao sobrescreve e nao cria nada fora do que for pedido.

POR QUE
-------
Faltam quatro itens do parecer e eu nao sei o que existe no repositorio para cada um.
Escrever script supondo nome de arquivo ja custou travada demais hoje, entao este
primeiro faz inventario e so depois calcula o que da para calcular com o que ha.

  (A) lista TODAS as tabelas de descritores (inclusive fora dos 22), os arquivos de
      resultados, e procura por Parvoviridae / 23BG / 23PS para os itens 2.6 e 2.10.
  (B) imprime os valores do residuo 22 do EV-A71 - o [N] que falta no abstract.
  (C) item 2.4: cone sozinho, SASA sozinho, cone E SASA, cone OU SASA, todos com
      limiar ajustado leave-one-complex-out na mesma sensibilidade alvo.

Uso:
  ANOTACAO=/home/juan/V126_anotacao_virus_receptor.tsv \
  python3 V136_inventario_e_regras.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv, re
import numpy as np
from scipy.stats import rankdata

DIR = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
ANOT = os.environ.get("ANOTACAO", os.path.expanduser("~/V126_anotacao_virus_receptor.tsv"))
B = 5000

print("=" * 78)
print("V136 - inventario, residuo 22, e regras conjuntivas/disjuntivas")
print("=" * 78)

# ============================================================ (A) INVENTARIO
print("\n" + "=" * 78)
print("(A) INVENTARIO")
print("=" * 78)

raiz = DIR
for _ in range(4):                      # sobe ate achar algo que pareca a raiz
    pai = os.path.dirname(raiz.rstrip("/"))
    if not pai or pai == "/":
        break
    raiz = pai
    if os.path.isdir(os.path.join(raiz, "data")) and os.path.isdir(os.path.join(raiz, "code")):
        break
print("raiz presumida do repositorio: %s" % raiz)

todas = sorted(glob.glob(os.path.join(DIR, "*_descritores.tsv")))
print("\ntabelas de descritores em %s: %d" % (DIR, len(todas)))
for a in todas:
    n = sum(1 for _ in open(a)) - 1
    print("   %-34s %6d linhas" % (os.path.basename(a), n))

outros = []
for padrao in ("**/*descritores*.tsv", "**/*per_residue*/*.tsv"):
    for a in glob.glob(os.path.join(raiz, padrao), recursive=True):
        if os.path.dirname(a) != DIR.rstrip("/"):
            outros.append(a)
outros = sorted(set(outros))
if outros:
    print("\ntabelas de descritores FORA de %s: %d" % (DIR, len(outros)))
    for a in outros[:40]:
        print("   %s" % a.replace(raiz, "."))
    if len(outros) > 40:
        print("   ... e mais %d" % (len(outros) - 40))
else:
    print("\nnenhuma tabela de descritores fora de %s." % DIR)

resdir = os.path.join(os.path.dirname(DIR.rstrip("/")), "results")
if os.path.isdir(resdir):
    print("\narquivos em %s:" % resdir)
    for a in sorted(glob.glob(os.path.join(resdir, "*"))):
        print("   %-44s %8.1f kB" % (os.path.basename(a), os.path.getsize(a) / 1e3))
else:
    print("\nnao achei diretorio de resultados em %s" % resdir)

print("\nprocurando Parvoviridae / 23BG / 23PS (itens 2.6 e 2.10):")
ALVOS = ("parvovirid", "parvovirus", "aav", "23bg", "23ps", "b19", "mvm")
achados = {}
for dirp, _, arqs in os.walk(raiz):
    if any(x in dirp for x in (".git", "__pycache__")):
        continue
    for nome in arqs:
        baixo = nome.lower()
        for t in ALVOS:
            if t in baixo:
                achados.setdefault(t, []).append(os.path.join(dirp, nome).replace(raiz, "."))
        if baixo.endswith((".tsv", ".csv", ".md", ".txt", ".json")) and \
           os.path.getsize(os.path.join(dirp, nome)) < 8_000_000:
            try:
                with open(os.path.join(dirp, nome), errors="ignore") as fh:
                    conteudo = fh.read().lower()
            except OSError:
                continue
            for t in ALVOS:
                if t in conteudo:
                    achados.setdefault(t + " (conteudo)", []).append(
                        os.path.join(dirp, nome).replace(raiz, "."))
if achados:
    for t in sorted(achados):
        lista = sorted(set(achados[t]))
        print("   %-18s %d arquivo(s): %s" % (t, len(lista), ", ".join(lista[:6])))
        if len(lista) > 6:
            print("                      ... e mais %d" % (len(lista) - 6))
else:
    print("   nada encontrado. Os itens 2.6 e 2.10 nao tem dado neste repositorio,")
    print("   ou estao com outro nome - me diga qual e eu adapto.")

# ============================================================ dados dos 22
REG = os.environ.get("REGISTRO_INCLUSAO", os.path.join(resdir, "V94_inclusao.tsv"))
if not os.path.exists(REG):
    sys.exit("\nERRO: registro de inclusao ausente em %s. Passe REGISTRO_INCLUSAO=" % REG)
inc = set()
with open(REG, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if (r.get("veredito") or "").strip().lower().startswith("inclu"):
            inc.add((r.get("complexo") or "").strip().upper())
arquivos = [a for a in todas if os.path.basename(a).split("_")[0].upper() in inc]
print("\nregistro de inclusao: %d complexos" % len(arquivos))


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


dados, brutos = {}, {}
for a in arquivos:
    pdb = os.path.basename(a).split("_")[0].upper()
    with open(a, newline="") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    brutos[pdb] = linhas
    X = np.array([[float(r["sasa_1.4"]), float(r["shell_pct"]),
                   float(r["cone_45_30"])] for r in linhas])
    y = np.array([rotulo(r["contato"]) for r in linhas])
    ok = ~(np.isnan(X).any(1) | np.isnan(y))
    dados[pdb] = (X[ok], y[ok])
complexos = sorted(dados)

# ====================================================== (B) residuo 22 EV-A71
print("\n" + "=" * 78)
print("(B) RESIDUO 22 - o [N] que falta no abstract")
print("=" * 78)
grupo = {}
if os.path.exists(ANOT):
    with open(ANOT, newline="") as fh:
        rr = list(csv.DictReader(fh, delimiter="\t"))
    cab = list(rr[0].keys()) if rr else []
    c_pdb = next((k for k in cab if k.strip().lower() in
                  {"complexo", "pdb", "pdb_id", "codigo"}), None)
    c_vir = next((k for k in cab if k.strip().lower() in
                  {"virus", "virus_norm", "organismo", "organism", "virus_mmcif"}), None)
    if c_pdb and c_vir:
        for r in rr:
            p = (r.get(c_pdb) or "").strip().upper()
            if p:
                grupo[p] = (r.get(c_vir) or "").strip()
alvo71 = [p for p, v in grupo.items() if "a71" in v.lower() or "ev-a71" in v.lower()]
print("complexos anotados como EV-A71: %s" % (", ".join(sorted(alvo71)) or "nenhum"))
print("\nATENCAO: o estudo de caso do artigo e o capsideo MADURO do EV-A71, que nao e")
print("um dos complexos receptor do benchmark. Se o valor do residuo 22 nao estiver")
print("aqui, ele vem da tabela do estudo de caso - me diga o caminho dela.")

for p in sorted(set(alvo71) & set(brutos)):
    print("\n%s - linhas com residuo 22:" % p)
    cols = list(brutos[p][0].keys())
    c_res = next((c for c in cols if c.strip().lower() in ("residuo", "residue", "resid")), None)
    if not c_res:
        print("   coluna de residuo nao identificada entre %s" % cols)
        continue
    achou = False
    for r in brutos[p]:
        if re.search(r"(^|\D)22($|\D)", str(r[c_res])):
            achou = True
            print("   %s=%s  cone_45_30=%s  sasa_1.4=%s  shell_pct=%s  contato=%s"
                  % (c_res, r[c_res], r.get("cone_45_30"), r.get("sasa_1.4"),
                     r.get("shell_pct"), r.get("contato")))
    if not achou:
        print("   nenhuma linha com 22 nessa coluna.")

# ============================================ (C) item 2.4 - regras combinadas
print("\n" + "=" * 78)
print("(C) ITEM 2.4 - regra simples, conjuntiva (E) e disjuntiva (OU)")
print("=" * 78)

Xtudo = np.vstack([dados[p][0] for p in complexos])
ytudo = np.concatenate([dados[p][1] for p in complexos])


def auc(score, label):
    pp, nn = int((label == 1).sum()), int((label == 0).sum())
    if pp == 0 or nn == 0:
        return np.nan
    r = rankdata(score)
    return (r[label == 1].sum() - pp * (pp + 1) / 2.0) / (pp * nn)


dir_cone = 1.0 if auc(Xtudo[:, 2], ytudo) >= 0.5 else -1.0
dir_sasa = 1.0 if auc(Xtudo[:, 0], ytudo) >= 0.5 else -1.0
print("direcao: cone %s, SASA %s (contato quando valor %s / %s)"
      % (dir_cone, dir_sasa, "ALTO" if dir_cone > 0 else "BAIXO",
         "ALTO" if dir_sasa > 0 else "BAIXO"))


def ss(pred, y):
    tp = ((pred == 1) & (y == 1)).sum(); fn = ((pred == 0) & (y == 1)).sum()
    tn = ((pred == 0) & (y == 0)).sum(); fp = ((pred == 1) & (y == 0)).sum()
    return (tp / (tp + fn) if (tp + fn) else np.nan,
            tn / (tn + fp) if (tn + fp) else np.nan,
            tn / (tn + fn) if (tn + fn) else np.nan)


def limiar_simples(v, y, alvo):
    cand = np.unique(v)
    ok = [t for t in cand if ((v >= t) & (y == 1)).sum() >= alvo * max(y.sum(), 1) - 1e-9]
    return max(ok) if ok else cand.min()


def limiar_par(vc, vs, y, alvo, modo, n_grade=60):
    """melhor par de limiares que ainda atinge o alvo, na grade de quantis.
    A checagem de sensibilidade roda so no subconjunto de positivos (~5% das
    linhas), que e o que a torna rapida; a especificidade so e calculada para
    o par escolhido."""
    pos = y == 1
    vcp, vsp = vc[pos], vs[pos]
    n_pos = max(int(pos.sum()), 1)
    minimo = alvo * n_pos - 1e-9
    gc = np.unique(np.quantile(vc, np.linspace(0, 1, n_grade)))
    gs_ = np.unique(np.quantile(vs, np.linspace(0, 1, n_grade)))
    melhor, best_e = None, -1.0
    for tc in gc:
        mc_pos = vcp >= tc
        ok = []
        for ts in gs_:
            ms_pos = vsp >= ts
            n = int((mc_pos & ms_pos).sum()) if modo == "E" else int((mc_pos | ms_pos).sum())
            if n >= minimo:
                ok.append(ts)
        if not ok:
            continue
        ts = max(ok)
        pred = (((vc >= tc) & (vs >= ts)) if modo == "E"
                else ((vc >= tc) | (vs >= ts))).astype(int)
        e = ss(pred, y)[1]
        if np.isfinite(e) and e > best_e:
            melhor, best_e = (tc, ts), e
    return melhor


gs = np.array([grupo.get(p, "?") for p in complexos])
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


REGRAS = ("cone", "SASA", "cone E SASA", "cone OU SASA")
for alvo in (0.80, 0.90, 0.95):
    print("\nsensibilidade alvo %.2f" % alvo)
    acc = {r: {"s": [], "e": [], "v": []} for r in REGRAS}
    for p in complexos:
        Xa, ya = dados[p]
        Xt = np.vstack([dados[q][0] for q in complexos if q != p])
        yt = np.concatenate([dados[q][1] for q in complexos if q != p])
        vca, vct = Xa[:, 2] * dir_cone, Xt[:, 2] * dir_cone
        vsa, vst = Xa[:, 0] * dir_sasa, Xt[:, 0] * dir_sasa
        preds = {}
        preds["cone"] = (vca >= limiar_simples(vct, yt, alvo)).astype(int)
        preds["SASA"] = (vsa >= limiar_simples(vst, yt, alvo)).astype(int)
        for modo, nome in (("E", "cone E SASA"), ("OU", "cone OU SASA")):
            par = limiar_par(vct, vst, yt, alvo, modo)
            if par is None:
                preds[nome] = None
            else:
                tc, ts = par
                preds[nome] = (((vca >= tc) & (vsa >= ts)) if modo == "E"
                               else ((vca >= tc) | (vsa >= ts))).astype(int)
        for r in REGRAS:
            if preds[r] is None:
                acc[r]["s"].append(np.nan); acc[r]["e"].append(np.nan); acc[r]["v"].append(np.nan)
            else:
                s, e, v = ss(preds[r], ya)
                acc[r]["s"].append(s); acc[r]["e"].append(e); acc[r]["v"].append(v)
    print("  %-14s %9s %9s %9s" % ("", "sens", "spec", "VPN"))
    for r in REGRAS:
        print("  %-14s %9.4f %9.4f %9.4f"
              % (r, np.nanmean(acc[r]["s"]), np.nanmean(acc[r]["e"]), np.nanmean(acc[r]["v"])))
    base = np.array(acc["cone"]["e"], float)
    for r in ("cone E SASA", "cone OU SASA"):
        d = np.array(acc[r]["e"], float) - base
        lo, hi = boot(d)
        print("    spec  %-13s - cone  %+.4f  IC95%% (%+.4f, %+.4f)  %s"
              % (r, np.nanmean(d), lo, hi,
                 "exclui zero" if (lo > 0 or hi < 0) else "inclui zero"))

print("\nleitura do item 2.4: se a regra E ou OU superar o cone sozinho, o artigo tem de")
print("propor a regra combinada; se nao superar, o cone sozinho e a regra, e isso")
print("precisa estar escrito em vez de ficar implicito.")
print("\nLEIA A COLUNA sens JUNTO COM A spec. O limiar das regras combinadas e ajustado")
print("nos outros 21 complexos, entao a sensibilidade REALIZADA no complexo avaliado")
print("pode cair abaixo do alvo - e cai mais nas regras combinadas, que tem dois")
print("limiares para transferir. Uma regra que chega a especificidade igual com")
print("sensibilidade menor e PIOR, nao empate. Foi exatamente esse tipo de leitura")
print("que produziu o erro do V130.")
print("\nSOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
