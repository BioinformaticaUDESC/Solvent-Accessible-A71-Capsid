#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V123 - Diagnostico, restrito aos complexos do registro de inclusao dos tres pontos que decidem o artigo (parecer V31).

NAO altera nenhum arquivo. NAO roda simulacao. NAO baixa nada.
Le apenas as tabelas por residuo ja publicadas no repositorio.

Responde:
  A) P2 - o descritor carrega informacao propria alem do percentil radial?
          rho por complexo + AUC ortogonalizada (nos dois sentidos)
  B) P3 - o desempenho sobrevive a um negativo informativo?
          AUC/PR-AUC/especificidade com negativo restrito, e AUC por decil radial
  C) P5 - valores preditivos no ponto operacional, a partir de contagens reais
  D) P1 - saturacao empirica e versao normalizada do descritor

Uso:
  python3 V123_diagnostico_22.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv, math
import numpy as np
from scipy.stats import rankdata, spearmanr

# ----------------------------------------------------------------------------
# 0. Localizar as tabelas
# ----------------------------------------------------------------------------
if len(sys.argv) > 1:
    DIR = sys.argv[1]
else:
    DIR = "/home/juan/repo_a71_limpo/data/benchmark/per_residue"

if not os.path.isdir(DIR):
    sys.exit("ERRO: diretorio nao encontrado: %s\n"
             "Passe o caminho das tabelas por residuo como argumento." % DIR)

arquivos = sorted(glob.glob(os.path.join(DIR, "*_descritores.tsv")))

# --- restricao ao conjunto primario -----------------------------------------
# Os quatro complexos reconstruidos depois (8B8R, 7C9W, 6EIT, 6ADR) gravaram
# dentro_tolerancia=False no proprio npz e sao os mesmos que o V31 exclui da
# comparacao primaria. O conjunto valido e o do registro de inclusao, nao uma
# lista escrita a mao aqui.
REG = os.environ.get("REGISTRO_INCLUSAO",
                     "/home/juan/repo_a71_limpo/data/benchmark/results/V94_inclusao.tsv")
if os.path.exists(REG):
    import csv as _csv
    _inc = set()
    with open(REG, newline="") as _fh:
        for _r in _csv.DictReader(_fh, delimiter="\t"):
            if (_r.get("veredito") or "").strip().lower().startswith("inclu"):
                _inc.add((_r.get("complexo") or "").strip().upper())
    _antes = len(arquivos)
    arquivos = [a for a in arquivos
                if os.path.basename(a).split("_")[0].upper() in _inc]
    print("registro de inclusao: %s" % REG)
    print("  complexos incluidos: %d | tabelas usadas: %d de %d"
          % (len(_inc), len(arquivos), _antes))
    _fora = sorted(_inc - {os.path.basename(a).split("_")[0].upper() for a in arquivos})
    if _fora:
        print("  AVISO: no registro mas sem tabela: %s" % ", ".join(_fora))
else:
    print("AVISO: registro de inclusao nao encontrado em %s" % REG)
    print("  rodando com TODAS as tabelas - os quatro reprovados entram junto.")
if not arquivos:
    sys.exit("ERRO: nenhum *_descritores.tsv em %s\nConteudo: %s"
             % (DIR, sorted(os.listdir(DIR))[:20]))

print("=" * 78)
print("V123 - diagnostico nos complexos INCLUIDOS (Tabela 4)")
print("=" * 78)
print("diretorio : %s" % DIR)
print("arquivos  : %d" % len(arquivos))

# ----------------------------------------------------------------------------
# 1. Cabecalho real ANTES de usar qualquer coluna
#    (licao do V79: nunca assumir o conteudo de uma tabela)
# ----------------------------------------------------------------------------
with open(arquivos[0], newline="") as fh:
    cabecalho = next(csv.reader(fh, delimiter="\t"))

print("\n--- cabecalho real de %s ---" % os.path.basename(arquivos[0]))
for i, c in enumerate(cabecalho):
    print("  [%2d] %s" % (i, c))

# conferir que todos os arquivos tem o mesmo cabecalho
divergentes = []
for a in arquivos:
    with open(a, newline="") as fh:
        h = next(csv.reader(fh, delimiter="\t"))
    if h != cabecalho:
        divergentes.append(os.path.basename(a))
if divergentes:
    print("\nAVISO: cabecalho diferente em %d arquivo(s): %s"
          % (len(divergentes), divergentes[:5]))
else:
    print("\ncabecalho identico nos %d arquivos" % len(arquivos))


def achar(candidatos, obrigatorio=True, rotulo=""):
    """Localiza uma coluna por nome exato e depois por substring.
    Falha alto e explicito em vez de adivinhar."""
    baixo = [c.lower() for c in cabecalho]
    for cand in candidatos:
        if cand.lower() in baixo:
            return cabecalho[baixo.index(cand.lower())]
    for cand in candidatos:
        for i, c in enumerate(baixo):
            if cand.lower() in c:
                return cabecalho[i]
    if obrigatorio:
        print("\nERRO: nao achei a coluna de %s." % (rotulo or candidatos[0]))
        print("Candidatos testados: %s" % candidatos)
        print("Colunas disponiveis: %s" % cabecalho)
        sys.exit(1)
    return None


COL_OCC = achar(["ocupacao_45_30", "occ_45_30", "cone_45_30", "ocupacao",
                 "occupancy", "blocking"], rotulo="ocupacao do cone 45/30")
COL_RAD = achar(["shell_pct", "percentil_radial", "radial_percentile",
                 "radial_pct", "percentil", "radial"],
                rotulo="posicao radial / percentil radial")
COL_LAB = achar(["contato", "contact", "rotulo", "label", "is_contact",
                 "footprint"], rotulo="rotulo de contato")
COL_SAS = achar(["sasa_1.4", "sasa_14", "sasa_montagem", "sasa_assembly",
                 "sasa"], obrigatorio=False, rotulo="SASA 1.4 A")
COL_RES = achar(["residuo", "resi", "res_id", "resnum"],
                obrigatorio=False, rotulo="numero do residuo")

# a variavel radial tem nome ambiguo entre versoes; mostrar a distribuicao
# para confirmar que e posicao atraves da casca e nao outra coisa
print("\ncolunas em uso")
print("  ocupacao 45/30  : %s" % COL_OCC)
print("  percentil radial: %s" % COL_RAD)
print("  rotulo contato  : %s" % COL_LAB)
print("  SASA 1.4 A      : %s" % COL_SAS)

# colunas da grade 3x3, se existirem
grade = [c for c in cabecalho
         if any(k in c.lower() for k in ("ocup", "occ", "cone"))
         and any(g in c for g in ("30", "45", "60"))]
if grade:
    print("  grade detectada : %s" % ", ".join(grade))

# ----------------------------------------------------------------------------
# 2. Carregar
# ----------------------------------------------------------------------------
def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def rotulo_bin(v):
    s = str(v).strip().lower()
    if s in ("1", "true", "yes", "sim", "y", "t", "contact", "contato"):
        return 1
    if s in ("0", "false", "no", "nao", "n", "f", ""):
        return 0
    try:
        return 1 if float(s) > 0 else 0
    except ValueError:
        return np.nan


dados = {}
for a in arquivos:
    pdb = os.path.basename(a).split("_")[0]
    with open(a, newline="") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    if not linhas:
        print("AVISO: %s vazio, pulado" % os.path.basename(a))
        continue
    occ = np.array([num(r[COL_OCC]) for r in linhas])
    rad = np.array([num(r[COL_RAD]) for r in linhas])
    lab = np.array([rotulo_bin(r[COL_LAB]) for r in linhas], dtype=float)
    sas = (np.array([num(r[COL_SAS]) for r in linhas])
           if COL_SAS else np.full(len(linhas), np.nan))
    ok = ~(np.isnan(occ) | np.isnan(rad) | np.isnan(lab))
    if ok.sum() < len(ok):
        print("AVISO: %s - %d linha(s) com valor ausente, descartadas"
              % (pdb, int((~ok).sum())))
    if pdb in dados:
        print("AVISO: %s aparece mais de uma vez; mantendo o primeiro" % pdb)
        continue
    dados[pdb] = dict(occ=occ[ok], rad=rad[ok], lab=lab[ok], sas=sas[ok])

complexos = sorted(dados)
n_res = sum(len(d["lab"]) for d in dados.values())
n_con = int(sum(d["lab"].sum() for d in dados.values()))
_r = np.concatenate([d["rad"] for d in dados.values()])
print("\ndistribuicao de %s: min %.2f, p25 %.2f, mediana %.2f, p75 %.2f, max %.2f"
      % (COL_RAD, _r.min(), np.percentile(_r, 25), np.median(_r),
         np.percentile(_r, 75), _r.max()))
print("  (0 = face interna da casca, 100 = face externa; o sitio 22 do"
      " manuscrito esta em 1,6%)")

print("\ncarregado: %d complexos, %d residuos, %d contatos (%.2f%%)"
      % (len(complexos), n_res, n_con, 100.0 * n_con / n_res))

# ----------------------------------------------------------------------------
# 3. Utilitarios estatisticos
# ----------------------------------------------------------------------------
def auc(score, label):
    """Mann-Whitney com tratamento de empates. Retorna nan se faltar classe."""
    label = np.asarray(label)
    pos, neg = label == 1, label == 0
    npos, nneg = int(pos.sum()), int(neg.sum())
    if npos == 0 or nneg == 0:
        return np.nan
    r = rankdata(score)
    return (r[pos].sum() - npos * (npos + 1) / 2.0) / (npos * nneg)


def pr_auc(score, label):
    """Average precision (soma de Riemann a direita sobre o recall)."""
    label = np.asarray(label)
    if label.sum() == 0:
        return np.nan
    ordem = np.argsort(-np.asarray(score), kind="mergesort")
    y = label[ordem]
    tp = np.cumsum(y)
    prec = tp / np.arange(1, len(y) + 1)
    rec = tp / y.sum()
    drec = np.diff(np.concatenate(([0.0], rec)))
    return float((prec * drec).sum())


def pava_nao_crescente(x, y):
    """Regressao isotonica nao-crescente de y em x. Sem parametro livre,
    portanto nao ha limite escolhido para favorecer o modelo."""
    ordem = np.argsort(x, kind="mergesort")
    yo = -np.asarray(y, dtype=float)[ordem]          # nao-decrescente em -y
    n = len(yo)
    val = yo.copy()
    peso = np.ones(n)
    idx = list(range(n))
    j = 0
    pilha_v, pilha_w, pilha_n = [], [], []
    for i in range(n):
        v, w, c = val[i], peso[i], 1
        while pilha_v and pilha_v[-1] > v:
            pv, pw, pc = pilha_v.pop(), pilha_w.pop(), pilha_n.pop()
            v = (v * w + pv * pw) / (w + pw)
            w += pw
            c += pc
        pilha_v.append(v); pilha_w.append(w); pilha_n.append(c)
    ajuste = np.empty(n)
    k = 0
    for v, c in zip(pilha_v, pilha_n):
        ajuste[k:k + c] = v
        k += c
    saida = np.empty(n)
    saida[ordem] = -ajuste
    return saida


def especificidade_em_sens(score, label, alvo=0.95):
    """Especificidade no menor limiar que atinge sensibilidade >= alvo."""
    label = np.asarray(label)
    pos, neg = score[label == 1], score[label == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan, np.nan
    # descritor: valor BAIXO = aprovado. limiar t aprova score <= t
    t = np.quantile(pos, alvo, method="linear")
    sens = float((pos <= t).mean())
    espec = float((neg > t).mean())
    return t, (sens, espec)


# ----------------------------------------------------------------------------
# A) P2 - o descritor e o percentil radial sao a mesma variavel?
# ----------------------------------------------------------------------------
print("\n" + "=" * 78)
print("A) P2 - redundancia com o percentil radial")
print("=" * 78)

print("\n%-7s %6s %5s %8s %8s %9s %9s"
      % ("PDB", "n", "cont", "rho", "AUC occ", "AUC rad", "AUC orto"))
print("-" * 78)

rhos, auc_occ, auc_rad, auc_ort, auc_ort_inv = [], [], [], [], []
for pdb in complexos:
    d = dados[pdb]
    occ, rad, lab = d["occ"], d["rad"], d["lab"]
    if lab.sum() == 0 or lab.sum() == len(lab):
        print("%-7s %6d %5d   (sem as duas classes, fora das medias)"
              % (pdb, len(lab), int(lab.sum())))
        continue
    rho = spearmanr(occ, rad).correlation
    # ocupacao alta = ocluso = nao-contato, logo o escore e -occ
    a_occ = auc(-occ, lab)
    a_rad = auc(rad, lab)
    # residuo da ocupacao depois de remover o que o raio explica
    res = occ - pava_nao_crescente(rad, occ)
    a_ort = auc(-res, lab)
    # e o simetrico: o raio carrega algo que a ocupacao nao carrega?
    res_inv = rad - pava_nao_crescente(occ, rad)
    a_inv = auc(res_inv, lab)

    rhos.append(rho); auc_occ.append(a_occ); auc_rad.append(a_rad)
    auc_ort.append(a_ort); auc_ort_inv.append(a_inv)
    print("%-7s %6d %5d %8.3f %8.3f %8.3f %9.3f"
          % (pdb, len(lab), int(lab.sum()), rho, a_occ, a_rad, a_ort))

rhos = np.array(rhos)
auc_occ = np.array(auc_occ); auc_rad = np.array(auc_rad)
auc_ort = np.array(auc_ort); auc_ort_inv = np.array(auc_ort_inv)

print("-" * 78)
print("rho(ocupacao, percentil radial) nos %d complexos" % len(rhos))
print("  mediana %.3f   faixa %.3f a %.3f   media %.3f"
      % (np.median(rhos), rhos.min(), rhos.max(), rhos.mean()))
print("\nAUC media por complexo")
print("  ocupacao bruta                 %.3f" % auc_occ.mean())
print("  percentil radial               %.3f" % auc_rad.mean())
print("  ocupacao ortogonalizada        %.3f   <-- TESTE EXISTENCIAL" % auc_ort.mean())
print("  percentil radial ortogonalizado %.3f" % auc_ort_inv.mean())

print("\nleitura:")
print("  AUC ortogonalizada proxima de 0.50 -> o descritor e percentil radial")
print("  com passos extras, e a contribuicao do artigo nao existe como alegada.")
print("  Substancialmente acima de 0.50 -> carrega informacao propria.")

# bootstrap de complexos sobre a AUC ortogonalizada
rng = np.random.default_rng(20261127)
B = 5000
bs = np.array([auc_ort[rng.integers(0, len(auc_ort), len(auc_ort))].mean()
               for _ in range(B)])
# agrupamento por prefixo do codigo PDB: PROXY para o cluster de sequencia
# que o P7 exige. Declarado como proxy, nao como identidade de sequencia.
_pref = {}
for _p, _a in zip([p for p in complexos if dados[p]["lab"].sum() not in (0, len(dados[p]["lab"]))],
                  auc_ort):
    _pref.setdefault(_p[:3], []).append(_a)
_cl = np.array([np.mean(v) for v in _pref.values()])
print("\nmedia por grupo de prefixo PDB (proxy de cluster, %d grupos): %.3f"
      % (len(_cl), _cl.mean()))
_bs = np.array([_cl[rng.integers(0, len(_cl), len(_cl))].mean() for _ in range(B)])
print("  IC95%% por grupo: (%.3f - %.3f)"
      % (np.percentile(_bs, 2.5), np.percentile(_bs, 97.5)))
print("  grupos: %s" % ", ".join("%s(n=%d)" % (k, len(v)) for k, v in sorted(_pref.items())))
print("  AVISO: prefixo de codigo PDB nao e identidade de sequencia; o P7")
print("  pede agrupamento por identidade, que exige alinhar as sequencias.")

print("\nAUC ortogonalizada media %.3f  IC95%% percentil (%.3f - %.3f), B=%d"
      % (auc_ort.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5), B))
print("  (IC percentil com %d clusters e anticonservador - ver P6;" % len(auc_ort))
print("   aqui serve so para ordem de grandeza)")

# ----------------------------------------------------------------------------
# B) P3 - negativo informativo e estratificacao radial
# ----------------------------------------------------------------------------
print("\n" + "=" * 78)
print("B) P3 - negativo restrito e estratificacao por decil radial")
print("=" * 78)

if COL_SAS is None:
    print("\ncoluna de SASA nao encontrada: negativo restrito nao calculado.")
else:
    print("\nnegativo restrito = nao-contato com SASA >= corte E percentil radial >= 50")
    print("(varios cortes, para nao escolher o que favorece o modelo)")
    print("\n%8s %8s %7s %9s %9s %9s %9s"
          % ("corte", "n", "cont", "AUC occ", "AUC rad", "PR-AUC", "espec@95"))
    print("-" * 78)
    for corte in (0.0, 5.0, 10.0, 20.0, 30.0):
        O, R, L = [], [], []
        for pdb in complexos:
            d = dados[pdb]
            manter = (d["lab"] == 1) | ((d["sas"] >= corte) & (d["rad"] >= 50))
            manter &= ~np.isnan(d["sas"])
            O.append(d["occ"][manter]); R.append(d["rad"][manter])
            L.append(d["lab"][manter])
        O = np.concatenate(O); R = np.concatenate(R); L = np.concatenate(L)
        if L.sum() == 0 or L.sum() == len(L):
            print("%8.1f  (sem as duas classes)" % corte)
            continue
        _, se = especificidade_em_sens(O, L, 0.95)
        print("%8.1f %8d %7d %9.3f %9.3f %9.3f %9s"
              % (corte, len(L), int(L.sum()), auc(-O, L), auc(R, L),
                 pr_auc(-O, L),
                 "%.3f" % se[1] if se == se else "nan"))

print("\nAUC da ocupacao DENTRO de cada decil de percentil radial (agrupado)")
print("se colapsa para ~0.50, o descritor so sabe separar dentro de fora")
O = np.concatenate([dados[p]["occ"] for p in complexos])
R = np.concatenate([dados[p]["rad"] for p in complexos])
L = np.concatenate([dados[p]["lab"] for p in complexos])
print("\n%6s %8s %7s %9s" % ("decil", "n", "contatos", "AUC occ"))
print("-" * 36)
bordas = np.quantile(R, np.linspace(0, 1, 11))
for i in range(10):
    lo, hi = bordas[i], bordas[i + 1]
    m = (R >= lo) & (R <= hi if i == 9 else R < hi)
    if m.sum() == 0:
        continue
    a = auc(-O[m], L[m])
    print("%6d %8d %7d %9s"
          % (i + 1, int(m.sum()), int(L[m].sum()),
             "%.3f" % a if a == a else "sem contato"))

# ----------------------------------------------------------------------------
# C) P5 - valores preditivos a partir de contagens reais
# ----------------------------------------------------------------------------
print("\n" + "=" * 78)
print("C) P5 - valores preditivos no ponto operacional (contagens reais)")
print("=" * 78)

prev = L.mean()
print("\nprevalencia de contato  %.2f%%  (%d / %d)"
      % (100 * prev, int(L.sum()), len(L)))
print("\n%9s %7s %7s %7s %7s %8s %8s %8s"
      % ("limiar", "TP", "FP", "TN", "FN", "sens", "espec", "PPV"))
print("-" * 70)
for t in (103, 106, 106.5, 112):
    aprov = O <= t
    TP = int(((L == 1) & aprov).sum()); FN = int(((L == 1) & ~aprov).sum())
    FP = int(((L == 0) & aprov).sum()); TN = int(((L == 0) & ~aprov).sum())
    sens = TP / (TP + FN) if TP + FN else float("nan")
    espec = TN / (TN + FP) if TN + FP else float("nan")
    ppv = TP / (TP + FP) if TP + FP else float("nan")
    npv = TN / (TN + FN) if TN + FN else float("nan")
    print("%9s %7d %7d %7d %7d %8.3f %8.3f %8.3f  VPN %.4f"
          % (t, TP, FP, TN, FN, sens, espec, ppv, npv))

print("\nPR-AUC da ocupacao no conjunto completo  %.3f" % pr_auc(-O, L))
print("linha de base (prevalencia)              %.3f" % prev)

# ----------------------------------------------------------------------------
# D) P1 - saturacao empirica e normalizacao
# ----------------------------------------------------------------------------
print("\n" + "=" * 78)
print("D) P1 - saturacao empirica e descritor normalizado")
print("=" * 78)

print("\nocupacao observada no conjunto (%d residuos)" % len(O))
for q in (50, 90, 95, 99, 99.5, 100):
    print("  percentil %5s  %8.1f atomos" % (q, np.percentile(O, q)))

Nmax = np.percentile(O, 99.5)
print("\nNmax empirico (percentil 99,5)  %.1f atomos" % Nmax)
print("teto fisico calculado pela banca  955 atomos (45 graus, 30 A)")
print("\nlimiar como fracao f = N / Nmax")
for t in (103, 106, 106.5, 112):
    print("  limiar %-6s -> f = %.4f" % (t, t / Nmax))

f = O / Nmax
print("\nAUC da fracao normalizada (identica a bruta por monotonia): %.3f"
      % auc(-f, L))
print("a normalizacao nao muda o ordenamento dentro de uma geometria;")
print("o ganho dela e tornar o limiar transferivel entre geometrias e")
print("entre modelos de completude atomica diferente (P14).")

if grade and len(grade) > 1:
    print("\nNmax e limiar equivalente por geometria da grade")
    print("%-24s %10s %12s" % ("coluna", "Nmax p99.5", "AUC"))
    print("-" * 50)
    for g in grade:
        vals = []
        for a in arquivos:
            with open(a, newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    vals.append(num(r[g]))
        v = np.array([x for x in vals if x == x])
        if len(v) == len(L):
            print("%-24s %10.1f %12.3f"
                  % (g, np.percentile(v, 99.5), auc(-v, L)))
        else:
            print("%-24s %10.1f %12s"
                  % (g, np.percentile(v, 99.5), "n diferente"))

print("\n" + "=" * 78)
print("FIM - nenhum arquivo foi alterado")
print("=" * 78)
