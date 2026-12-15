#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V140 - exporta os dados brutos das analises novas da V32 para /home/juan/dados_figuras_v32/

SOMENTE LEITURA sobre os dados. So escreve dentro da pasta de saida, e nunca
sobrescreve: se um arquivo ja existir, aborta aquele arquivo e avisa.

EXPORTA (calculado aqui, dos mesmos TSVs que geraram os numeros da V32):
  tabela1_modelos_e_pareado.tsv   AUC dos 5 modelos + sens/spec por complexo nos
                                  alvos 0.80/0.90/0.95 e no teto fixo 106
  tabela2_conjuncao.tsv           cone isolado vs conjuncao cone+SASA, por complexo
  tabela2b_removidos_sasa.tsv     os residuos que o piso de SASA remove dos positivos
  README.txt                      o que e cada coluna e como foi calculada

NAO EXPORTA, e diz por que:
  re-docking (item 3)   os numeros estao nas saidas das corridas, nao neste pipeline.
                        O script LOCALIZA os arquivos e lista o que ha, sem inventar
                        coluna que nunca foi calculada.
  Parvoviridae (item 4) nao houve analise nova de Parvoviridae na V32. As tabelas dos
                        39 complexos sao do pipeline V49 e tem 'blocking', nao
                        'cone_45_30'. O script checa se as duas colunas sao a mesma
                        coisa onde ambas existem, e reporta.

Uso:
  ANOTACAO=/home/juan/V126_anotacao_virus_receptor.tsv \
  python3 V140_exporta_figuras.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv
import numpy as np
from scipy.stats import rankdata

DIR = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
ANOT = os.environ.get("ANOTACAO", os.path.expanduser("~/V126_anotacao_virus_receptor.tsv"))
REG = os.environ.get("REGISTRO_INCLUSAO",
                     os.path.join(os.path.dirname(DIR.rstrip("/")), "results", "V94_inclusao.tsv"))
OUT = os.environ.get("SAIDA", "/home/juan/dados_figuras_v32")
LIM_CONE = float(os.environ.get("LIMIAR_CONE", "106"))
ALVOS = (0.80, 0.90, 0.95)

print("=" * 78)
print("V140 - exportacao dos dados das figuras da V32")
print("=" * 78)
os.makedirs(OUT, exist_ok=True)
print("pasta de saida: %s" % OUT)


def grava(nome, cabecalho, linhas):
    caminho = os.path.join(OUT, nome)
    if os.path.exists(caminho):
        print("  JA EXISTE, nao sobrescrevi: %s" % caminho)
        return
    with open(caminho, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cabecalho)
        w.writerows(linhas)
    print("  gravado: %-38s %5d linhas" % (nome, len(linhas)))


# ------------------------------------------------------------------ dados
arquivos = sorted(glob.glob(os.path.join(DIR, "*_descritores.tsv")))
if not arquivos:
    sys.exit("ERRO: nenhum *_descritores.tsv em %s" % DIR)
if not os.path.exists(REG):
    sys.exit("ERRO: registro de inclusao ausente em %s" % REG)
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


dados, brutos = {}, {}
for a in arquivos:
    pdb = os.path.basename(a).split("_")[0].upper()
    with open(a, newline="") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    X = np.array([[float(r["sasa_1.4"]), float(r["shell_pct"]),
                   float(r["cone_45_30"])] for r in linhas])
    y = np.array([rotulo(r["contato"]) for r in linhas])
    ok = ~(np.isnan(X).any(1) | np.isnan(y))
    dados[pdb] = (X[ok], y[ok])
    brutos[pdb] = [l for l, k in zip(linhas, ok) if k]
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
else:
    print("AVISO: anotacao ausente; virus_group sai vazio.")

Xtudo = np.vstack([dados[p][0] for p in complexos])
ytudo = np.concatenate([dados[p][1] for p in complexos])


def auc(score, label):
    pp, nn = int((label == 1).sum()), int((label == 0).sum())
    if pp == 0 or nn == 0:
        return np.nan
    r = rankdata(score)
    return (r[label == 1].sum() - pp * (pp + 1) / 2.0) / (pp * nn)


DESC = [("sasa", 0), ("radial", 1), ("cone", 2)]
dirn = {n: (1.0 if auc(Xtudo[:, j], ytudo) >= 0.5 else -1.0) for n, j in DESC}
print("direcoes: " + "  ".join("%s %+g" % (n, dirn[n]) for n, _ in DESC))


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


def ss(v, y, t):
    pred = (v >= t).astype(int)
    tp = ((pred == 1) & (y == 1)).sum(); fn = ((pred == 0) & (y == 1)).sum()
    tn = ((pred == 0) & (y == 0)).sum(); fp = ((pred == 1) & (y == 0)).sum()
    return (tp / (tp + fn) if (tp + fn) else np.nan,
            tn / (tn + fp) if (tn + fp) else np.nan)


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
        e = ss(np.where(pred == 1, 1.0, 0.0), y, 0.5)[1]
        if np.isfinite(e) and e > best:
            melhor, best = (tc, ts), e
    return melhor


MODELOS = [("sasa", [0]), ("radial", [1]), ("sasa_radial", [0, 1]),
           ("cone", [2]), ("all3", [0, 1, 2])]

# sensibilidade agregada do cone no teto fixo, para o pareamento do bloco "fix106"
sens_fix = ss(Xtudo[:, 2] * dirn["cone"], ytudo, LIM_CONE * dirn["cone"])[0]
print("sensibilidade agregada do cone no teto %g: %.4f" % (LIM_CONE, sens_fix))

# ================================================================ TABELA 1
cab1 = ["pdb_id", "virus_group", "n_residuos", "n_contatos"] + \
       ["auc_" + m for m, _ in MODELOS]
for alvo in ALVOS:
    for d, _ in DESC:
        cab1 += ["sens_%s_t%03d" % (d, int(alvo * 100)), "spec_%s_t%03d" % (d, int(alvo * 100))]
for d, _ in DESC:
    cab1 += ["sens_%s_fix106" % d, "spec_%s_fix106" % d]
cab1 += ["limiar_cone_fix106"]

lin1 = []
for p in complexos:
    Xa, ya = dados[p]
    Xt = np.vstack([dados[q][0] for q in complexos if q != p])
    yt = np.concatenate([dados[q][1] for q in complexos if q != p])
    mu, sd = Xt.mean(0), Xt.std(0); sd[sd == 0] = 1.0
    linha = [p, grupo.get(p, ""), len(ya), int(ya.sum())]
    for _, cols in MODELOS:
        b = logistica((Xt[:, cols] - mu[cols]) / sd[cols], yt)
        s = np.column_stack([np.ones(len(Xa)), (Xa[:, cols] - mu[cols]) / sd[cols]]) @ b
        linha.append("%.6f" % auc(s, ya))
    for alvo in ALVOS:
        for d, j in DESC:
            va, vt = Xa[:, j] * dirn[d], Xt[:, j] * dirn[d]
            s, e = ss(va, ya, lim_simples(vt, yt, alvo))
            linha += ["%.6f" % s, "%.6f" % e]
    for d, j in DESC:
        va, vt = Xa[:, j] * dirn[d], Xt[:, j] * dirn[d]
        t = LIM_CONE * dirn["cone"] if d == "cone" else lim_simples(vt, yt, sens_fix)
        s, e = ss(va, ya, t)
        linha += ["%.6f" % s, "%.6f" % e]
    linha.append("%g" % LIM_CONE)
    lin1.append(linha)
grava("tabela1_modelos_e_pareado.tsv", cab1, lin1)

# ================================================================ TABELA 2
cab2 = ["pdb_id", "virus_group", "n_residuos", "n_contatos"]
for alvo in ALVOS:
    a = int(alvo * 100)
    cab2 += ["sens_cone_t%03d" % a, "spec_cone_t%03d" % a,
             "sens_conj_t%03d" % a, "spec_conj_t%03d" % a,
             "limiar_cone_conj_t%03d" % a, "limiar_sasa_conj_t%03d" % a]
lin2, removidos = [], []
col_res = None
for p in complexos:
    Xa, ya = dados[p]
    Xt = np.vstack([dados[q][0] for q in complexos if q != p])
    yt = np.concatenate([dados[q][1] for q in complexos if q != p])
    vca, vct = Xa[:, 2] * dirn["cone"], Xt[:, 2] * dirn["cone"]
    vsa, vst = Xa[:, 0] * dirn["sasa"], Xt[:, 0] * dirn["sasa"]
    linha = [p, grupo.get(p, ""), len(ya), int(ya.sum())]
    for alvo in ALVOS:
        s1, e1 = ss(vca, ya, lim_simples(vct, yt, alvo))
        par = lim_par(vct, vst, yt, alvo, "E")
        if par is None:
            linha += ["%.6f" % s1, "%.6f" % e1, "", "", "", ""]
            continue
        tc, ts = par
        pred = ((vca >= tc) & (vsa >= ts)).astype(int)
        tp = ((pred == 1) & (ya == 1)).sum(); fn = ((pred == 0) & (ya == 1)).sum()
        tn = ((pred == 0) & (ya == 0)).sum(); fp = ((pred == 1) & (ya == 0)).sum()
        s2 = tp / (tp + fn) if (tp + fn) else np.nan
        e2 = tn / (tn + fp) if (tn + fp) else np.nan
        linha += ["%.6f" % s1, "%.6f" % e1, "%.6f" % s2, "%.6f" % e2,
                  "%g" % (tc * dirn["cone"]), "%g" % (ts * dirn["sasa"])]
        if abs(alvo - 0.95) < 1e-9:          # os 407 sao do alvo 0.95
            rem = (vca >= tc) & (vsa < ts)
            if col_res is None:
                cols = list(brutos[p][0].keys())
                col_res = next((c for c in cols if c.strip().lower() in
                                ("residuo", "residue", "resid")), cols[0])
            for k in np.flatnonzero(rem):
                r = brutos[p][k]
                removidos.append([p, grupo.get(p, ""), r.get(col_res, ""),
                                  r.get("resname", ""), "%.4f" % Xa[k, 0],
                                  "%.0f" % Xa[k, 2], "%.4f" % Xa[k, 1],
                                  int(ya[k])])
    lin2.append(linha)
grava("tabela2_conjuncao.tsv", cab2, lin2)
grava("tabela2b_removidos_sasa.tsv",
      ["pdb_id", "virus_group", "residuo", "resname", "sasa_1.4", "cone_45_30",
       "shell_pct", "contato"], removidos)
print("  (removidos no alvo 0.95: %d; contatos entre eles: %d)"
      % (len(removidos), sum(int(r[-1]) for r in removidos)))

# ======================================================= itens 3 e 4: inventario
print("\n" + "=" * 78)
print("ITEM 3 - re-docking: procurando os arquivos (nao invento coluna)")
print("=" * 78)
PADROES = ["**/top_*.pdb", "**/gso_*.out", "**/*redocking*", "**/V111*", "**/V113*",
           "**/V116*", "**/V117*", "**/PREREGISTRO*", "**/swarm_*/", "**/*pose*"]
vistos = set()
for pad in PADROES:
    hits = glob.glob(os.path.join("/home/juan", pad), recursive=True)
    if not hits:
        continue
    print("  %-22s %5d" % (pad, len(hits)))
    for h in sorted(hits)[:4]:
        if h not in vistos:
            vistos.add(h)
            print("      %s" % h)
if not vistos:
    print("  nada encontrado sob /home/juan.")
print("\n  Os campos que voce pediu (run_id, seed, enriquecimento, ic_low, ic_high,")
print("  auc_deslocamento, contatos_res22; pose_id, raio_centroide_dat, dist_cadeia_a,")
print("  desvio_angular, toca_res22, luminal) nao estao todos gravados em TSV por")
print("  nenhum script desta sessao - parte so saiu impressa na tela. Me diga quais")
print("  desses diretorios sao os bons e eu escrevo o exportador em cima deles.")

print("\n" + "=" * 78)
print("ITEM 4 - Parvoviridae: 'blocking' e 'cone_45_30' sao a mesma coluna?")
print("=" * 78)
v49 = sorted(glob.glob("/home/juan/repo_a71_limpo/data/per_residue/*_pegada_V49.tsv"))
print("tabelas V49 encontradas: %d" % len(v49))
if v49:
    print("colunas: %s" % list(csv.DictReader(open(v49[0], newline=""), delimiter="\t")
                               .fieldnames))
comuns = 0
for a in v49:
    pdb = os.path.basename(a).split("_")[0].upper()
    if pdb not in dados:
        continue
    with open(a, newline="") as fh:
        rv = {str(r.get("residue", "")).strip(): r.get("blocking") for r in
              csv.DictReader(fh, delimiter="\t")}
    cols = list(brutos[pdb][0].keys())
    cr = next((c for c in cols if c.strip().lower() in ("residuo", "residue", "resid")), None)
    if not cr:
        continue
    par = [(float(rv[str(r[cr]).strip()]), float(r["cone_45_30"]))
           for r in brutos[pdb] if str(r[cr]).strip() in rv
           and rv[str(r[cr]).strip()] not in (None, "")]
    if not par:
        continue
    comuns += 1
    a_ = np.array([p[0] for p in par]); b_ = np.array([p[1] for p in par])
    igual = np.allclose(a_, b_)
    print("  %-6s n=%4d  identicas=%s  corr=%.4f  medias %.1f vs %.1f"
          % (pdb, len(par), igual, np.corrcoef(a_, b_)[0, 1] if len(par) > 2 else float("nan"),
             a_.mean(), b_.mean()))
if comuns == 0:
    print("  nenhum complexo em comum para comparar as duas colunas.")
print("\n  Se 'identicas=True' nos complexos em comum, 'blocking' e o cone sob outro")
print("  nome e eu exporto a tabela de Parvoviridae. Se nao for, nao ha analise nova")
print("  de Parvoviridae na V32 para exportar - os numeros da V32 sao dos 22")
print("  picornavirus, e os de Parvoviridae vem do pipeline V49 antigo.")

# ------------------------------------------------------------------ README
readme = """DADOS DAS FIGURAS DA V32
gerado por V140_exporta_figuras.py, somente leitura sobre os dados de origem
origem: %s
registro de inclusao: %s
anotacao de virus: %s
teto fixo do cone: %g

tabela1_modelos_e_pareado.tsv
  Um registro por complexo (22).
  auc_*            AUC no complexo mantido de fora, com o modelo logistico ajustado
                   nos outros 21 (leave-one-complex-out). Cinco modelos: sasa,
                   radial, sasa_radial, cone, all3.
  sens_X_tNNN      sensibilidade do descritor X no complexo, com o limiar ajustado
  spec_X_tNNN      nos outros 21 para o alvo de sensibilidade 0.NN. Entre limiares
                   empatados em sensibilidade, usa-se o de maior especificidade.
  sens_X_fix106    cone: limiar fixo em %g, sem ajuste nenhum.
  spec_X_fix106    radial e sasa: limiar ajustado nos outros 21 para reproduzir a
                   sensibilidade AGREGADA do cone nesse teto (%.4f).
  Direcao de cada descritor decidida pelo sinal da AUC bruta agregada:
  %s

tabela2_conjuncao.tsv
  Um registro por complexo. Cone isolado contra a conjuncao (cone baixo E sasa alto),
  nos tres alvos. Os dois limiares da conjuncao sao escolhidos nos outros 21 numa
  grade de 60 quantis por eixo, maximizando especificidade sujeito ao alvo.
  limiar_*_conj_*  limiares na escala ORIGINAL do descritor (ja desfeita a direcao).

tabela2b_removidos_sasa.tsv
  Os residuos que o cone admite e o piso de SASA remove, no alvo 0.95.
  Um registro por residuo. 'contato' e 1 para contato de receptor observado.

NAO INCLUIDOS
  re-docking    os campos pedidos nao estao gravados em TSV por nenhum script desta
                sessao; parte so foi impressa na tela.
  Parvoviridae  nao houve analise nova de Parvoviridae na V32.
""" % (DIR, REG, ANOT, LIM_CONE, LIM_CONE, sens_fix,
       "  ".join("%s %+g" % (n, dirn[n]) for n, _ in DESC))
cam_readme = os.path.join(OUT, "README.txt")
if os.path.exists(cam_readme):
    print("  JA EXISTE, nao sobrescrevi: %s" % cam_readme)
else:
    open(cam_readme, "w", encoding="utf-8").write(readme)
    print("  gravado: README.txt")

print("\nSOMENTE LEITURA sobre os dados. Nada fora de %s foi alterado." % OUT)
print("=" * 78)
