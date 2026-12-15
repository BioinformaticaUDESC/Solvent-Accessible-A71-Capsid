#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V126 - anotacao de virus/receptor a partir dos CIFs + leave-one-virus-out.

SOMENTE LEITURA. Responde ao item 2.3 do parecer do Reviewer #1, que exige
leave-one-virus-out, leave-one-receptor-out e leave-one-study-out.

A anotacao NAO e adivinhada: sai dos campos do proprio mmCIF depositado
(_struct.title, _entity.pdbx_description, organismo de origem, _citation).
O script IMPRIME os campos crus para conferencia antes de usar, e grava um
TSV editavel - se a extracao errar um complexo, corrija o TSV e rode de novo
com ANOTACAO=<arquivo>.

Analises, todas com o modelo treinado FORA do grupo avaliado:
  - leave-one-virus-out
  - leave-one-receptor-out
  - leave-one-study-out (por citacao)
e, dentro de cada uma, cone 45/30 contra a combinacao SASA + radial (item 2.1).

Uso:
  python3 V126_virus_receptor_e_loo.py /home/juan/repo_a71_limpo/data/benchmark/per_residue
"""

import sys, os, glob, csv, re
import numpy as np
from scipy.stats import rankdata

DIR = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/juan/repo_a71_limpo/data/benchmark/per_residue"
REG = os.environ.get("REGISTRO_INCLUSAO",
                     "/home/juan/repo_a71_limpo/data/benchmark/results/V94_inclusao.tsv")
ANOT = os.environ.get("ANOTACAO", "")
DIRS_CIF = ["/home/juan/cif_proveniencia", "/home/juan/abertos/cif_virus",
            "/home/juan/abertos", "/home/juan/cif"]
SAIDA = os.path.expanduser("~/V126_anotacao_virus_receptor.tsv")
B = 5000

print("=" * 78)
print("V126 - anotacao e validacao por grupo")
print("=" * 78)

# ---------------------------------------------------------------------------
# complexos do conjunto primario
# ---------------------------------------------------------------------------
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
pdbs = [os.path.basename(a).split("_")[0].upper() for a in arquivos]
print("complexos: %d" % len(pdbs))

# ---------------------------------------------------------------------------
# 1. anotacao: do CIF, ou do TSV revisado
# ---------------------------------------------------------------------------
anot = {}
if ANOT and os.path.exists(ANOT):
    with open(ANOT, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            anot[r["pdb"].strip().upper()] = r
    print("anotacao lida de %s (revisada por voce)" % ANOT)
else:
    try:
        import gemmi
    except ImportError:
        sys.exit("ERRO: gemmi necessario para ler os CIFs.  pip install gemmi")

    def acha_cif(pdb):
        for d in DIRS_CIF:
            for nome in (pdb, pdb.lower()):
                p = os.path.join(d, "%s.cif" % nome)
                if os.path.exists(p):
                    return p
            for p in glob.glob(os.path.join(d, "*%s*.cif" % pdb.lower())) + \
                     glob.glob(os.path.join(d, "*%s*.cif" % pdb)):
                return p
        return None

    print("\n--- campos crus do mmCIF, para conferencia ---")
    for pdb in pdbs:
        c = acha_cif(pdb)
        if c is None:
            print("\n%s: CIF nao encontrado em %s" % (pdb, DIRS_CIF))
            anot[pdb] = dict(pdb=pdb, virus="?", receptor="?", estudo="?")
            continue
        doc = gemmi.cif.read(c)
        bl = doc.sole_block()
        titulo = (bl.find_value("_struct.title") or "").strip('"\' ')
        cit = (bl.find_value("_citation.title") or "").strip('"\' ')
        pm = (bl.find_value("_citation.pdbx_database_id_PubMed") or "").strip('"\' ')

        descs, orgs = [], []
        for t in bl.find(["_entity.pdbx_description"]):
            descs.append(t[0].strip('"\' '))
        for tag in ("_entity_src_gen.pdbx_gene_src_scientific_name",
                    "_entity_src_nat.pdbx_organism_scientific",
                    "_pdbx_entity_src_syn.organism_scientific"):
            for t in bl.find([tag]):
                o = t[0].strip('"\' ')
                if o and o not in orgs:
                    orgs.append(o)

        # heuristica declarada: entidade viral = a que casa capsid/VP/coat;
        # receptor = a maior entidade que nao casa.
        cap = re.compile(r"capsid|coat|VP[0-9]|polyprotein", re.I)
        virais = [d for d in descs if cap.search(d)]
        outras = [d for d in descs if not cap.search(d) and len(d) > 3]
        org_viral = next((o for o in orgs if re.search(
            r"virus|enterovirus|rhinovirus|coxsackie|echovirus|poliovirus", o, re.I)), "?")
        org_hosp = next((o for o in orgs if o != org_viral), "?")

        print("\n%s  (%s)" % (pdb, os.path.basename(c)))
        print("  titulo    : %s" % titulo[:100])
        print("  entidades : %s" % " | ".join(d[:45] for d in descs[:6]))
        print("  organismos: %s" % " | ".join(orgs[:4]))
        print("  citacao   : %s%s" % (cit[:80], " [PubMed %s]" % pm if pm else ""))
        print("  -> virus=%s | receptor=%s"
              % (org_viral[:40], (outras[0][:40] if outras else "?")))
        anot[pdb] = dict(pdb=pdb, virus=org_viral,
                         receptor=(outras[0] if outras else "?"),
                         estudo=(pm or cit[:60] or "?"),
                         titulo=titulo, entidades=" | ".join(descs))

    with open(SAIDA, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t",
                           fieldnames=["pdb", "virus", "receptor", "estudo",
                                       "titulo", "entidades"])
        w.writeheader()
        for p in pdbs:
            w.writerow({k: anot[p].get(k, "") for k in w.fieldnames})
    print("\nanotacao gravada em %s" % SAIDA)
    print("CONFIRA e corrija se preciso; depois: ANOTACAO=%s python3 %s %s"
          % (SAIDA, os.path.basename(__file__), DIR))

# ---------------------------------------------------------------------------
# 2. dados
# ---------------------------------------------------------------------------
with open(arquivos[0], newline="") as fh:
    cab = next(csv.reader(fh, delimiter="\t"))
for c in ("sasa_1.4", "shell_pct", "cone_45_30", "contato"):
    if c not in cab:
        sys.exit("ERRO: coluna '%s' ausente. Disponiveis: %s" % (c, cab))


def rot(v):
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
for a, pdb in zip(arquivos, pdbs):
    with open(a, newline="") as fh:
        L = list(csv.DictReader(fh, delimiter="\t"))
    X = np.array([[float(r["sasa_1.4"]), float(r["shell_pct"]),
                   float(r["cone_45_30"])] for r in L])
    y = np.array([rot(r["contato"]) for r in L])
    ok = ~(np.isnan(X).any(1) | np.isnan(y))
    dados[pdb] = (X[ok], y[ok])


def auc(s, l):
    l = np.asarray(l)
    p, n = int((l == 1).sum()), int((l == 0).sum())
    if p == 0 or n == 0:
        return np.nan
    r = rankdata(s)
    return (r[l == 1].sum() - p * (p + 1) / 2.0) / (p * n)


def logistica(X, y, l2=1e-3, iters=50):
    X = np.column_stack([np.ones(len(X)), X])
    b = np.zeros(X.shape[1])
    for _ in range(iters):
        p = 1.0 / (1.0 + np.exp(-np.clip(X @ b, -30, 30)))
        W = np.clip(p * (1 - p), 1e-6, None)
        H = X.T @ (X * W[:, None]) + l2 * np.eye(X.shape[1])
        try:
            passo = np.linalg.solve(H, X.T @ (y - p) - l2 * b)
        except np.linalg.LinAlgError:
            break
        b = b + passo
        if np.abs(passo).max() < 1e-8:
            break
    return b


def preve(b, X):
    return np.column_stack([np.ones(len(X)), X]) @ b


# ---------------------------------------------------------------------------
# 3. validacao deixando um GRUPO de fora
# ---------------------------------------------------------------------------
def avalia(chave, rotulo_eixo):
    grupos = {}
    for p in pdbs:
        g = (anot.get(p, {}).get(chave) or "?").strip() or "?"
        grupos.setdefault(g, []).append(p)
    print("\n" + "=" * 78)
    print("%s  —  %d grupos" % (rotulo_eixo, len(grupos)))
    print("=" * 78)
    if len(grupos) < 2:
        print("  menos de 2 grupos; analise impossivel nesta chave.")
        return None
    print("\n%-42s %5s %6s %8s %8s" % ("grupo", "n", "cont", "cone", "SASA+rad"))
    print("-" * 74)
    dcone, dcomb = [], []
    for g, ps in sorted(grupos.items(), key=lambda kv: -len(kv[1])):
        Xa = np.vstack([dados[p][0] for p in ps])
        ya = np.concatenate([dados[p][1] for p in ps])
        fora = [p for p in pdbs if p not in ps]
        if not fora or ya.sum() == 0 or ya.sum() == len(ya):
            print("%-42s %5d %6d   (sem as duas classes ou sem treino)"
                  % (g[:42], len(ya), int(ya.sum())))
            continue
        Xt = np.vstack([dados[p][0] for p in fora])
        yt = np.concatenate([dados[p][1] for p in fora])
        mu, sd = Xt.mean(0), Xt.std(0)
        sd[sd == 0] = 1.0
        a_c = auc(preve(logistica((Xt[:, [2]] - mu[2]) / sd[2], yt),
                        (Xa[:, [2]] - mu[2]) / sd[2]), ya)
        a_m = auc(preve(logistica((Xt[:, [0, 1]] - mu[[0, 1]]) / sd[[0, 1]], yt),
                        (Xa[:, [0, 1]] - mu[[0, 1]]) / sd[[0, 1]]), ya)
        dcone.append(a_c); dcomb.append(a_m)
        print("%-42s %5d %6d %8.3f %8.3f" % (g[:42], len(ya), int(ya.sum()), a_c, a_m))
    if len(dcone) < 2:
        return None
    dcone, dcomb = np.array(dcone), np.array(dcomb)
    print("-" * 74)
    print("%-42s %5s %6s %8.3f %8.3f" % ("media entre grupos", "", "",
                                         dcone.mean(), dcomb.mean()))
    rng = np.random.default_rng(20261215)
    dif = dcone - dcomb
    bs = np.array([dif[rng.integers(0, len(dif), len(dif))].mean() for _ in range(B)])
    lo, hi = np.percentile(bs, 2.5), np.percentile(bs, 97.5)
    print("\n  cone - combinacao: %+.3f  IC95%% (%+.3f, %+.3f)  positivo em %d de %d"
          % (dif.mean(), lo, hi, int((dif > 0).sum()), len(dif)))
    print("  -> %s" % ("o cone supera a combinacao tambem entre grupos" if lo > 0
                       else ("a combinacao supera" if hi < 0
                             else "nao da para afirmar diferenca entre grupos")))
    return dcone.mean()


avalia("virus", "LEAVE-ONE-VIRUS-OUT")
avalia("receptor", "LEAVE-ONE-RECEPTOR-OUT")
avalia("estudo", "LEAVE-ONE-STUDY-OUT")

print("\n" + "=" * 78)
print("A anotacao veio dos campos do mmCIF e esta gravada para conferencia.")
print("Se um complexo estiver mal classificado, corrija o TSV e rode de novo")
print("com ANOTACAO=<arquivo> - os grupos mudam e os numeros tambem.")
print("SOMENTE LEITURA. Nada foi alterado.")
print("=" * 78)
