#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V147 - tabela 4 (Parvoviridae); corrige a leitura de organismo do V146

SOMENTE LEITURA. So escreve em /home/juan/dados_figuras_v32/, sem sobrescrever.

O V146 lia o mmCIF com expressao regular e falhava no formato loop_, onde os
nomes dos campos vem todos juntos antes dos valores: a regex pegava o nome do
campo seguinte como se fosse o valor. Funcionou so nos tres arquivos em formato
simples. Aqui a leitura e feita com gemmi, que entende loop_, e sao coletados
TODOS os organismos do arquivo (o virus e o hospedeiro do receptor aparecem
juntos: 6JCQ devolvia 'Homo sapiens', que e o receptor).

Uso:
  CIF=/home/juan/cif_proveniencia \
  python3 V147_tabela4_parvo.py /home/juan/repo_a71_limpo/data/per_residue
"""

import sys, os, glob, csv
import numpy as np
from scipy.stats import rankdata

V49DIR = sys.argv[1] if len(sys.argv) > 1 else "/home/juan/repo_a71_limpo/data/per_residue"
CIFDIR = os.environ.get("CIF", "/home/juan/cif_proveniencia")
OUT = os.environ.get("SAIDA", "/home/juan/dados_figuras_v32")
LIM = float(os.environ.get("LIMIAR_CONE", "106"))

print("=" * 78)
print("V147 - tabela 4 (Parvoviridae)")
print("=" * 78)
os.makedirs(OUT, exist_ok=True)

try:
    import gemmi
except ImportError:
    sys.exit("ERRO: gemmi nao instalado neste ambiente.\n"
             "  conda activate ppdock   (o V109 usou gemmi nesse ambiente)\n"
             "  ou: pip install gemmi")

TAGS = ["_entity_src_nat.pdbx_organism_scientific",
        "_entity_src_gen.pdbx_gene_src_scientific_name",
        "_entity_src_gen.gene_src_scientific_name",
        "_pdbx_entity_src_syn.organism_scientific",
        "_entity_src_nat.common_name"]


def organismos(pdb):
    """todos os organismos declarados, mais o titulo, lidos com gemmi"""
    for nome in (pdb, pdb.lower(), pdb.upper()):
        for ext in (".cif", ".cif.gz", ".CIF"):
            cam = os.path.join(CIFDIR, nome + ext)
            if not os.path.exists(cam):
                continue
            try:
                bloco = gemmi.cif.read(cam).sole_block()
            except Exception as e:
                return [], "erro ao ler: %s" % e
            vistos = []
            for t in TAGS:
                for v in bloco.find_values(t):
                    v = gemmi.cif.as_string(v).strip()
                    if v and v not in (".", "?") and v not in vistos:
                        vistos.append(v)
            tit = ""
            for v in bloco.find_values("_struct.title"):
                tit = gemmi.cif.as_string(v).strip()
                break
            return vistos, tit
    return [], "(sem cif)"


PARVO = ("parvovir", "adeno-associated", "adeno associated", "aav",
         "dependoparvo", "erythroparvo", "bocavirus", "protoparvo",
         "minute virus", "densovirus")

pdbs = sorted({os.path.basename(a).split("_")[0].upper()
               for a in glob.glob(os.path.join(V49DIR, "*_pegada_V49.tsv"))})
print("\ntabelas V49: %d complexos" % len(pdbs))
print("-" * 78)
anot, parvo = {}, []
for p in pdbs:
    orgs, tit = organismos(p)
    txt = " | ".join(orgs)
    anot[p] = txt
    eh = any(t in (txt + " " + tit).lower() for t in PARVO)
    if eh:
        parvo.append(p)
    print("  %-6s %-52s %s" % (p, (txt or tit or "(vazio)")[:52], "<- PARVO" if eh else ""))

print("\nidentificados como Parvoviridae: %d  %s" % (len(parvo), ", ".join(parvo)))
if os.environ.get("PARVO_LISTA"):
    parvo = [x.strip().upper() for x in os.environ["PARVO_LISTA"].split(",") if x.strip()]
    print("usando PARVO_LISTA: %s" % ", ".join(parvo))
elif len(parvo) != 6:
    print("ATENCAO: o manuscrito diz 6. Confira a lista acima antes de usar a tabela.")

# ------------------------------------------------------------------ tabela 4
print("\ntabela 4 (coluna 'blocking' do pipeline V49)")
print("-" * 78)


def auc(score, label):
    pp, nn = int((label == 1).sum()), int((label == 0).sum())
    if pp == 0 or nn == 0:
        return np.nan
    r = rankdata(score)
    return (r[label == 1].sum() - pp * (pp + 1) / 2.0) / (pp * nn)


linhas = []
for p in parvo:
    arq = glob.glob(os.path.join(V49DIR, "%s_*_pegada_V49.tsv" % p))
    if not arq:
        print("  %-6s sem tabela V49" % p)
        continue
    with open(arq[0], newline="") as fh:
        rs = list(csv.DictReader(fh, delimiter="\t"))
    ccont = next((c for c in rs[0] if c.strip().lower() in
                  ("in_footprint", "contato", "contact")), None)
    if ccont is None:
        print("  %-6s sem coluna de contato: %s" % (p, list(rs[0])))
        continue
    v, y = [], []
    for r in rs:
        try:
            v.append(float(r["blocking"]))
        except (TypeError, ValueError, KeyError):
            continue
        s = str(r[ccont]).strip().lower()
        y.append(1.0 if s in ("1", "true", "yes", "sim", "t", "y") else 0.0)
    v, y = np.array(v), np.array(y)
    if len(v) == 0 or y.sum() == 0:
        print("  %-6s %d residuos, %d contatos - sem positivos" % (p, len(v), int(y.sum())))
        linhas.append([p, anot.get(p, ""), len(v), int(y.sum()), "", "", ""])
        continue
    ret = float((v[y == 1] <= LIM).mean())
    rej = float((v[y == 0] > LIM).mean())
    a = auc(-v, y)
    linhas.append([p, anot.get(p, ""), len(v), int(y.sum()),
                   "%.4f" % ret, "%.4f" % rej, "%.4f" % a])
    print("  %-6s %4d residuos  %3d contatos  retencao %.4f  rejeicao %.4f  AUC %.4f"
          % (p, len(v), int(y.sum()), ret, rej, a))

cam = os.path.join(OUT, "tabela4_parvoviridae.tsv")
if os.path.exists(cam):
    print("\nJA EXISTE, nao sobrescrevi: %s" % cam)
    print("Apague-o se quiser regravar.")
elif linhas:
    with open(cam, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["pdb_id", "organismo", "n_residuos", "n_contatos",
                    "retencao_%g" % LIM, "rejeicao_%g" % LIM, "auc_cone"])
        w.writerows(linhas)
    print("\ngravado: tabela4_parvoviridae.tsv  %d linhas" % len(linhas))
else:
    print("\nnada a gravar.")

print("\nSOMENTE LEITURA.")
print("=" * 78)
