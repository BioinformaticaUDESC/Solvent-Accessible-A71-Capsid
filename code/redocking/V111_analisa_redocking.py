#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V111 - Analise do re-docking VP1-DAT, exatamente como o pre-registro fixou.

Nao altera nada. Nao escolhe limiar. Nao reclassifica pose.

Faz, nesta ordem:
  0) teste unitario analitico do contador de cone        (P17 do parecer)
  1) ocupacao de cone de TODOS os residuos de VP1 em 3VBS, do zero,
     com conferencia contra o valor publicado do sitio 22 (840 atomos)
  2) O1 - frequencia do residuo 22 nas 100 melhores poses
  3) O2 - ocupacao dos residuos que o docking nomeia  (desfecho primario)
  4) O3 - isolado versus montado
  5) O4 - tamanho de interface e score, descritivo

Uso:
  python3 V111_analisa_redocking.py /home/juan/redocking_2026
"""

import sys, os, glob, csv, math, re
import numpy as np
from scipy.spatial import cKDTree

RAIO, COS_CONE = 30.0, 0.7071     # constantes literais de filtro_externo.py
CORTE_CONTATO = 4.0               # heavy-atom, definicao do manuscrito
CORTE_CB = 8.0                    # Cbeta-Cbeta, secundaria
TOP = 100                         # fixado no pre-registro
TETO_CALIBRADO = 112              # teto de bloqueio calibrado em 13 complexos
OCUPACAO_PUBLICADA_22 = 840       # 3VBS, valor do manuscrito

if len(sys.argv) < 2:
    sys.exit(__doc__)
BASE = os.path.abspath(sys.argv[1])
import gemmi

print("=" * 78)
print("V111 - analise do re-docking VP1-DAT")
print("=" * 78)


# ---------------------------------------------------------------------------
def ocupacao_cone(vertice, eixo, xyz, arvore):
    """Atomos dentro do cone externo. Exclui so o atomo do vertice."""
    idx = arvore.query_ball_point(vertice, RAIO)
    if not idx:
        return 0
    v = xyz[idx] - vertice
    d = np.linalg.norm(v, axis=1)
    viz = d > 1e-6                       # remove o proprio atomo do vertice
    if not viz.any():
        return 0
    cos = (v[viz] @ eixo) / d[viz]
    return int((cos >= COS_CONE).sum())


# ---------------------------------------------------------------------------
# 0. Teste unitario analitico
# ---------------------------------------------------------------------------
print("\n[0] teste unitario do contador de cone (grade cubica regular)")
vol = (2.0 / 3.0) * math.pi * RAIO ** 3 * (1 - COS_CONE)
for passo in (2.0, 1.5):
    g = np.arange(-RAIO - passo, RAIO + passo, passo)
    X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    obtido = ocupacao_cone(np.zeros(3), np.array([0.0, 0.0, 1.0]),
                           pts, cKDTree(pts))
    esperado = vol / passo ** 3
    erro = 100 * (obtido - esperado) / esperado
    print("  grade %.1f A: obtido %6d   analitico %8.1f   desvio %+.2f%%"
          % (passo, obtido, esperado, erro))
    if abs(erro) > 5.0:
        print("  AVISO: desvio acima do erro de discretizacao esperado.")

print("  casos de borda:")
for rot, p, eixo in (
        ("exatamente a 30,0 A no eixo", np.array([[0, 0, 30.0]]), [0, 0, 1.0]),
        ("exatamente em cos 45 graus", np.array([[10.0, 0, 10.0]]), [0, 0, 1.0]),
        ("logo fora do angulo", np.array([[10.1, 0, 10.0]]), [0, 0, 1.0]),
        ("coincidente com o vertice", np.array([[0.0, 0, 0]]), [0, 0, 1.0])):
    n = ocupacao_cone(np.zeros(3), np.array(eixo), p, cKDTree(p))
    print("    %-30s -> %d" % (rot, n))


# ---------------------------------------------------------------------------
# 1. Ocupacao de todos os residuos de VP1 em 3VBS
# ---------------------------------------------------------------------------
print("\n[1] ocupacao de cone de VP1 na particula montada (3VBS)")
cif = os.path.join(BASE, "bruto", "3VBS.cif")
if not os.path.exists(cif):
    sys.exit("ERRO: %s ausente. Rode o V109 primeiro." % cif)

st = gemmi.read_structure(cif)
st.setup_entities()
st.transform_to_assembly(st.assemblies[0].name, gemmi.HowToNameCopiedChain.AddNumber)
st.remove_alternative_conformations(); st.remove_hydrogens()
st.remove_ligands_and_waters(); st.remove_empty_chains()

xyz = np.array([[a.pos.x, a.pos.y, a.pos.z]
                for c in st[0] for r in c for a in r])
centroide = xyz.mean(axis=0)
arvore = cKDTree(xyz)
print("  particula: %d cadeias, %d atomos" % (len(st[0]), len(xyz)))
print("  centroide: (%.2f, %.2f, %.2f)" % tuple(centroide))

# a cadeia VP1 de referencia = a primeira copia da cadeia A
alvo = next((c for c in st[0] if c.name in ("A", "A1")), st[0][0])
print("  cadeia de referencia: %s" % alvo.name)

ocup = {}
for res in alvo:
    ca = next((a for a in res if a.name == "CA"), None)
    if ca is None:
        continue
    v = np.array([ca.pos.x, ca.pos.y, ca.pos.z])
    eixo = v - centroide
    n = np.linalg.norm(eixo)
    if n < 1e-6:
        continue
    ocup[res.seqid.num] = ocupacao_cone(v, eixo / n, xyz, arvore)

print("  %d residuos medidos" % len(ocup))
if 22 in ocup:
    d = ocup[22] - OCUPACAO_PUBLICADA_22
    print("  sitio 22: %d atomos   (publicado %d, diferenca %+d)"
          % (ocup[22], OCUPACAO_PUBLICADA_22, d))
    if abs(d) > 2:
        print("  AVISO: diferenca acima de 2 atomos. Confira a implementacao")
        print("  ANTES de usar qualquer numero abaixo - se o contador nao")
        print("  reproduz o valor publicado, nada aqui e confiavel.")
else:
    print("  AVISO: residuo 22 nao medido.")

vals = np.array(list(ocup.values()))
print("  distribuicao: mediana %.0f, p95 %.0f, max %d"
      % (np.median(vals), np.percentile(vals, 95), vals.max()))
print("  residuos acima do teto calibrado (%d): %d de %d (%.1f%%)"
      % (TETO_CALIBRADO, int((vals > TETO_CALIBRADO).sum()), len(vals),
         100 * (vals > TETO_CALIBRADO).mean()))
if 22 in ocup:
    pct22 = 100.0 * (vals < ocup[22]).mean()
    print("  sitio 22 esta no percentil %.1f da propria cadeia" % pct22)
    print("  (formulacao sem unidade, imune ao problema de saturacao do P1:")
    print("   '%.0fo percentil da propria cadeia' em vez de '7,6x o teto')" % pct22)


# ---------------------------------------------------------------------------
# 1b. Linha de base: o que o docking nomearia por acaso
# ---------------------------------------------------------------------------
print("\n[1b] linha de base - residuos que o docking PODE nomear")
print("  sem isto, uma fracao alta no O2 e indistinguivel de sorteio")
try:
    import freesasa
    est = freesasa.Structure(os.path.join(BASE, "entradas", "vp1_isolado.pdb"))
    areas = freesasa.calc(est).residueAreas()
    rasa = {}
    for cad in areas:
        for num, ar in areas[cad].items():
            try:
                rasa[int(num)] = (ar.relativeTotal
                                  if ar.relativeTotal is not None else 0.0)
            except ValueError:
                pass
except Exception as e:
    print("  AVISO: freesasa indisponivel (%s); linha de base = cadeia inteira." % e)
    rasa = {n: 1.0 for n in ocup}

NULOS = {}
print("\n  %8s %10s %14s" % ("rASA min", "n no nulo", "acima do teto"))
print("  " + "-" * 36)
for corte in (0.00, 0.05, 0.10, 0.20):
    sel = [n for n in ocup if rasa.get(n, 0.0) >= corte]
    NULOS[corte] = sel
    o = np.array([ocup[n] for n in sel])
    print("  %8.2f %10d %13.1f%%"
          % (corte, len(sel), 100 * (o > TETO_CALIBRADO).mean()))
print("  (varios cortes de propositio: a escolha de um nao pode carregar o")
print("   resultado)")
CORTE_NULO = 0.05


# ---------------------------------------------------------------------------
# 2. Leitura das poses
# ---------------------------------------------------------------------------
CAD_REF, CAD_LIG = "A", "0"   # fixados pelo V109


def cadeias_da_pose(caminho):
    s = gemmi.read_structure(caminho)
    s.remove_hydrogens()
    return {c.name: [(r.seqid.num, r.name, a.name,
                      np.array([a.pos.x, a.pos.y, a.pos.z]))
                     for r in c for a in r] for c in s[0]}


def carregar_pose(caminho):
    """VP1 de referencia e DAT por nome de cadeia, fixado pelo V109.

    Nao usar tamanho: no braco montado o patch tem 40 cadeias de ~2300 atomos
    e o DAT tem 4179, entao 'a maior cadeia' seria o DAT. A regra de tamanho
    identificaria o parceiro como receptor sem reclamar.
    """
    ch = cadeias_da_pose(caminho)
    if CAD_REF in ch and CAD_LIG in ch:
        return ch[CAD_REF], ch[CAD_LIG]
    return None


print("\n[2] inventario das poses")
plano = os.path.join(BASE, "plano_runs.tsv")
if not os.path.exists(plano):
    sys.exit("ERRO: plano_runs.tsv ausente.")
with open(plano) as fh:
    runs = list(csv.DictReader(fh, delimiter="\t"))

disponiveis = []
for r in runs:
    d = os.path.join(BASE, "runs", r["run_id"])
    if not os.path.exists(os.path.join(d, "done.ok")):
        print("  [incompleto] %s" % r["run_id"])
        continue
    # poses geradas: top_N.pdb (lgd_top.py) ou swarm_X/lightdock_N.pdb
    # (lgd_generate_conformations.py). NUNCA lightdock_receptor.pdb nem
    # lightdock_ligand.pdb, que sao as entradas processadas - foi o que a
    # versao anterior deste glob pegou por engano.
    poses = sorted(glob.glob(os.path.join(d, "top_*.pdb")),
                   key=lambda p: int(re.search(r"top_(\d+)", p).group(1)))
    if not poses:
        poses = sorted(glob.glob(os.path.join(d, "swarm_*", "lightdock_[0-9]*.pdb")))
    if not poses:
        print("  [sem poses]  %s - rode o V113 para gerar as coordenadas"
              % r["run_id"])
        continue
    print("  [ok] %-28s %d poses" % (r["run_id"], len(poses)))
    disponiveis.append((r, poses[:TOP]))

if not disponiveis:
    sys.exit("\nNenhuma corrida completa com poses. Rode o V110 ate o fim.")

# inventario real da primeira pose, ANTES de usar qualquer coisa
ex = disponiveis[0][1][0]
ch = cadeias_da_pose(ex)
print("\n  primeira pose: %s" % os.path.relpath(ex, BASE))
for nome in sorted(ch):
    nres = len({t[0] for t in ch[nome]})
    marca = ""
    if nome == CAD_REF:
        marca = "  <- VP1 de referencia"
    elif nome == CAD_LIG:
        marca = "  <- DAT"
    print("    cadeia %-4s %5d residuos %6d atomos%s"
          % (nome, nres, len(ch[nome]), marca))

if CAD_REF not in ch or CAD_LIG not in ch:
    sys.exit(
        "\nABORTADO: a pose nao tem as cadeias '%s' (VP1 de referencia) e '%s'\n"
        "(DAT) que o V109 fixou. O LightDock provavelmente renomeou as cadeias\n"
        "ao gerar as conformacoes.\n\n"
        "Nao vou adivinhar qual cadeia e qual: no braco montado o DAT tem mais\n"
        "atomos que qualquer cadeia do patch, entao toda heuristica por tamanho\n"
        "erra silenciosamente.\n\n"
        "Me mande o inventario de cadeias acima que eu ajusto o mapeamento."
        % (CAD_REF, CAD_LIG))

if 22 not in {t[0] for t in ch[CAD_REF]}:
    sys.exit("\nABORTADO: residuo 22 ausente na cadeia de referencia da pose.\n"
             "A numeracao nao sobreviveu ao LightDock - toda a analise depende\n"
             "dela.")
print("  conferido: cadeia '%s' tem o residuo 22; cadeia '%s' e o parceiro"
      % (CAD_REF, CAD_LIG))


# ---------------------------------------------------------------------------
# 3. Contatos e desfechos
# ---------------------------------------------------------------------------
def contatos(vp1, dat):
    a = np.array([t[3] for t in vp1]); b = np.array([t[3] for t in dat])
    pares = cKDTree(b).query_ball_point(a, CORTE_CONTATO)
    return {vp1[i][0] for i, p in enumerate(pares) if p}


def contatos_cb(vp1, dat):
    cb = lambda g: np.array([t[3] for t in g
                             if t[2] == ("CA" if t[1] == "GLY" else "CB")])
    nums = [t[0] for t in vp1 if t[2] == ("CA" if t[1] == "GLY" else "CB")]
    A, B = cb(vp1), cb(dat)
    if len(A) == 0 or len(B) == 0:
        return set()
    p = cKDTree(B).query_ball_point(A, CORTE_CB)
    return {nums[i] for i, q in enumerate(p) if q}


borda = set()
fb = os.path.join(BASE, "entradas", "borda_montado.list")
if os.path.exists(fb):
    with open(fb) as fh:
        borda = {int(l.split()[1]) for l in fh if len(l.split()) >= 2}

# Emenda 6d: raio interno da casca, para excluir aproximacao pelo lumen no
# braco montado. Calculado UMA vez, antes de ler qualquer pose, e so a partir
# da geometria - nao usa ocupacao, rotulo, score nem identidade de residuo.
raios_ca = np.array([np.linalg.norm(
    np.array([a.pos.x, a.pos.y, a.pos.z]) - centroide)
    for res in alvo for a in res if a.name == "CA"])
R_INTERNO = float(np.percentile(raios_ca, 1))
print("\n[2b] regra de exclusao luminal (emenda 6d)")
print("  raios de Ca na cadeia de referencia: min %.1f, p1 %.1f, max %.1f A"
      % (raios_ca.min(), R_INTERNO, raios_ca.max()))
print("  pose com centroide do DAT a raio < %.1f A = aproximacao pelo lumen"
      % R_INTERNO)
print("  (excluida de O1 e O2 no braco montado; contada e reportada)")

print("\n[3] desfechos")
print("\n%-28s %6s %8s %8s %9s %9s"
      % ("run", "poses", "O1 r22", "nomead.", "mediana", "acima teto"))
print("-" * 78)

res_runs, nomeados_por_ctx = [], {"isolado": {}, "montado": {}}
for r, poses in disponiveis:
    freq22 = 0
    freq = {}
    tam, edge, luminal = [], 0, 0
    for p in poses:
        car = carregar_pose(p)
        if car is None:
            continue
        vp1, dat = car
        # emenda 6d: aproximacao pelo lumen so se aplica ao braco montado
        if r["contexto"] == "montado":
            c_dat = np.mean([t[3] for t in dat], axis=0)
            if np.linalg.norm(c_dat - centroide) < R_INTERNO:
                luminal += 1
                continue
        ct = contatos(vp1, dat)
        if not ct:
            continue
        tam.append(len(ct))
        if 22 in ct:
            freq22 += 1
        if borda & ct:
            edge += 1
        for n in ct:
            freq[n] = freq.get(n, 0) + 1
    if not tam:
        print("%-28s %6d   (nenhuma pose com contato)" % (r["run_id"], len(poses)))
        continue
    oc = np.array([ocup[n] for n in freq if n in ocup])
    acima = 100 * (oc > TETO_CALIBRADO).mean() if len(oc) else float("nan")
    print("%-28s %6d %8s %8d %9.0f %8.1f%%"
          % (r["run_id"], len(poses), "%d/%d" % (freq22, len(poses)),
             len(freq), np.median(oc) if len(oc) else float("nan"), acima))
    if r["contexto"] == "montado":
        if luminal:
            print("%-28s        %d pose(s) excluidas por aproximacao luminal"
                  % ("", luminal))
        if edge:
            print("%-28s        %d pose(s) tocam residuo de borda do patch"
                  % ("", edge))
    res_runs.append(dict(run=r["run_id"], ctx=r["contexto"], braco=r["braco"],
                         seed=r["seed"], n=len(poses), freq22=freq22,
                         freq=freq, ocup=oc, tam=np.mean(tam), edge=edge,
                         com_contato=len(tam), luminal=luminal))
    for n, k in freq.items():
        nomeados_por_ctx[r["contexto"]][n] = nomeados_por_ctx[r["contexto"]].get(n, 0) + k

# O1 agregado
print("\nO1 - residuo 22 nas %d melhores poses" % TOP)
for ctx in ("isolado", "montado"):
    sub = [x for x in res_runs if x["ctx"] == ctx]
    if not sub:
        continue
    t22 = sum(x["freq22"] for x in sub); tn = sum(x["n"] for x in sub)
    print("  %-9s %d/%d (%.1f%%)   por seed: %s"
          % (ctx, t22, tn, 100 * t22 / tn,
             ", ".join("%d/%d" % (x["freq22"], x["n"]) for x in sub)))
print("  comparador documentado na campanha original: 37/100")
print("  (entrada de DAT diferente - ver o pre-registro; divergencia e esperada")
print("   e nao e evidencia contra nenhuma das duas campanhas)")

# O2 / O3 - enriquecimento contra a linha de base, nao fracao bruta
print("\nO2/O3 - ocupacao dos residuos nomeados (desfecho primario, EMENDADO)")

nulo = NULOS[CORTE_NULO]
oc_nulo = np.array([ocup[n] for n in nulo])
base = (oc_nulo > TETO_CALIBRADO).mean()
print("\nlinha de base (rASA >= %.2f no monomero isolado): %.1f%% de %d residuos"
      % (CORTE_NULO, 100 * base, len(nulo)))


def auc(score, label):
    from scipy.stats import rankdata
    label = np.asarray(label); pos, neg = label == 1, label == 0
    if pos.sum() == 0 or neg.sum() == 0:
        return float("nan")
    r = rankdata(score)
    return (r[pos].sum() - pos.sum() * (pos.sum() + 1) / 2.0) / (pos.sum() * neg.sum())


print("\n%-10s %8s %8s %9s %11s %9s"
      % ("contexto", "nomead.", "mediana", "acima", "enriquec.", "AUC desl."))
print("-" * 62)
rng = np.random.default_rng(20261128)
for ctx in ("isolado", "montado"):
    f = nomeados_por_ctx[ctx]
    if not f:
        continue
    chaves = [n for n in f if n in ocup]
    oc = np.array([ocup[n] for n in chaves])
    if not len(oc):
        continue
    frac = (oc > TETO_CALIBRADO).mean()
    enr = frac / base if base > 0 else float("nan")
    # deslocamento da distribuicao: nomeados contra os nao nomeados do nulo
    resto = [ocup[n] for n in nulo if n not in set(chaves)]
    a = auc(np.concatenate([oc, np.array(resto)]),
            np.concatenate([np.ones(len(oc)), np.zeros(len(resto))]))
    print("%-10s %8d %8.0f %8.1f%% %10.2fx %9.3f"
          % (ctx, len(oc), np.median(oc), 100 * frac, enr, a))

    bs = [(oc[rng.integers(0, len(oc), len(oc))] > TETO_CALIBRADO).mean() / base
          for _ in range(5000)]
    print("%-10s IC95%% do enriquecimento: %.2fx - %.2fx"
          % ("", np.percentile(bs, 2.5), np.percentile(bs, 97.5)))

print("\nleitura fixada:")
print("  enriquecimento ~1,0x e AUC ~0,50 -> o docking nomeia residuos sem")
print("    relacao com acessibilidade. Isso e um achado verdadeiro e util,")
print("    mas e MAIS FRACO que a tese atual: nao ha convergencia para o")
print("    lumen, ha indiferenca a ele.")
print("  enriquecimento >> 1,0x -> o docking converge preferencialmente para")
print("    superficie inacessivel, que e a tese do artigo, medida.")
print("  NAO ler fracao bruta alta como confirmacao: a linha de base ja e %.1f%%."
      % (100 * base))

print("\nO4 - tamanho medio de interface por run")
for x in res_runs:
    print("  %-28s %.1f residuos de VP1" % (x["run"], x["tam"]))

# conferencia exigida pela emenda de 30/11: a amostragem nao distorceu a
# comparacao entre bracos?
print("\nconferencia de amostragem (emenda 6c)")
print("fracao das %d melhores poses que tocam a cadeia de referencia" % TOP)
for ctx in ("isolado", "montado"):
    sub = [x for x in res_runs if x["ctx"] == ctx]
    if not sub:
        continue
    tocam = sum(1 for x in sub for _ in range(x["com_contato"]))
    tot = sum(x["n"] for x in sub)
    print("  %-9s %d/%d (%.1f%%)" % (ctx, tocam, tot, 100 * tocam / tot))
print("  se os dois bracos divergirem muito aqui, a comparacao esta")
print("  confundida por amostragem e deve ser reportada como tal, nao")
print("  como resultado.")

print("\n" + "=" * 78)
print("Leitura fixada no pre-registro: fracao alta de residuos nomeados acima")
print("do teto = selecao de sitio em subunidade isolada alcanca superficie")
print("inacessivel, com numero. Fracao baixa = o modo de falha e especifico")
print("deste caso e a generalizacao cai.")
print("Nenhum arquivo foi alterado.")
print("=" * 78)
