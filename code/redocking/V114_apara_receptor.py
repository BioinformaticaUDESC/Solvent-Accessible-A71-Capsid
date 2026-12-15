#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V114 - apara o receptor do braco montado.

O V109 inclui a cadeia vizinha INTEIRA quando um atomo dela cruza os 40 A.
Isso da 64.037 atomos, dos quais a maior parte esta longe demais para ocluir
qualquer coisa - e e o que estoura a memoria do LightDock.

Aqui ficam so os residuos com algum atomo dentro de RAIO_PATCH da cadeia de
referencia. O cone tem 30 A de alcance, entao tudo que oclui o sitio 22
continua presente; o que sai esta a 40 A ou mais.

NAO apaga nada. Escreve arquivos novos ao lado dos originais e atualiza o
plano e o manifesto.

Uso:
  python3 V114_apara_receptor.py /home/juan/redocking_2026
"""

import sys, os, csv, hashlib
import numpy as np
from scipy.spatial import cKDTree
import gemmi

RAIO_PATCH = 40.0
PDB_VIRAL = "3VBS"
CADEIA_VP1 = "A"

if len(sys.argv) < 2:
    sys.exit(__doc__)
BASE = os.path.abspath(sys.argv[1])
ENTR = os.path.join(BASE, "entradas")
cif = os.path.join(BASE, "bruto", "%s.cif" % PDB_VIRAL)
for p in (ENTR, cif):
    if not os.path.exists(p):
        sys.exit("ERRO: %s ausente. Rode o V109 primeiro." % p)

print("=" * 78)
print("V114 - aparo do receptor montado")
print("=" * 78)


def sha256(c):
    h = hashlib.sha256()
    with open(c, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def limpar(st):
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    for m in st:
        for c in m:
            for r in c:
                if r.name == "MSE":
                    r.name = "MET"; r.het_flag = "A"
                    for a in r:
                        if a.name == "SE":
                            a.name = "SD"; a.element = gemmi.Element("S")
    st.remove_ligands_and_waters()
    st.remove_empty_chains()
    return st


# montagem
st = limpar(gemmi.read_structure(cif))
st_full = gemmi.read_structure(cif)
st_full.setup_entities()
st_full.transform_to_assembly(st_full.assemblies[0].name,
                              gemmi.HowToNameCopiedChain.AddNumber)
st_full = limpar(st_full)
print("montagem: %d cadeias, %d atomos"
      % (len(st_full[0]), sum(len(r) for c in st_full[0] for r in c)))

# cadeia de referencia: a copia que reproduz a cadeia A original
ref_iso = gemmi.read_structure(os.path.join(ENTR, "vp1_isolado.pdb"))
ref_xyz = np.array([[a.pos.x, a.pos.y, a.pos.z]
                    for c in ref_iso[0] for r in c for a in r])
ref_cent = ref_xyz.mean(axis=0)
melhor, melhor_d = None, 1e9
for c in st_full[0]:
    xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in c for a in r])
    if len(xyz) != len(ref_xyz):
        continue
    d = np.linalg.norm(xyz.mean(axis=0) - ref_cent)
    if d < melhor_d:
        melhor, melhor_d = c.name, d
if melhor is None:
    sys.exit("ERRO: cadeia de referencia nao localizada na montagem.")
print("cadeia de referencia: %s (centroide a %.3f A)" % (melhor, melhor_d))

ref_pts = np.array([[a.pos.x, a.pos.y, a.pos.z]
                    for c in st_full[0] if c.name == melhor for r in c for a in r])
arvore = cKDTree(ref_pts)

# aparo: residuo entra se QUALQUER atomo dele estiver dentro do raio
ALFABETO = ("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
            "abcdefghijklmnopqrstuvwxyz123456789")
patch = gemmi.Structure()
patch.spacegroup_hm = "P 1"
mod = gemmi.Model("1")

cadeias_ok, mapa = [], {}
for c in st_full[0]:
    if c.name == melhor:
        continue
    mantidos = []
    for r in c:
        xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
        d, _ = arvore.query(xyz, distance_upper_bound=RAIO_PATCH)
        if np.isfinite(d).any():
            mantidos.append(r)
    if mantidos:
        cadeias_ok.append((c.name, mantidos))

if len(cadeias_ok) + 1 > len(ALFABETO):
    sys.exit("ERRO: %d cadeias, alem do que o PDB comporta." % (len(cadeias_ok) + 1))

# referencia primeiro, como "A"
nova = gemmi.Chain("A")
for r in next(c for c in st_full[0] if c.name == melhor):
    nova.add_residue(r)
mod.add_chain(nova)
mapa[melhor] = "A"
livres = [x for x in ALFABETO if x != "A"]
for i, (nome, residuos) in enumerate(sorted(cadeias_ok)):
    ch = gemmi.Chain(livres[i])
    for r in residuos:
        ch.add_residue(r)
    mod.add_chain(ch)
    mapa[nome] = livres[i]

patch.add_model(mod)
patch.setup_entities()
saida = os.path.join(ENTR, "vp1_montado_aparado.pdb")
patch.write_pdb(saida)

n_at = sum(len(r) for c in patch[0] for r in c)
n_res = sum(1 for c in patch[0] for r in c)
antigo = os.path.join(ENTR, "vp1_montado.pdb")
n_at_ant = sum(1 for l in open(antigo) if l.startswith("ATOM"))
print("\nreceptor aparado: %d cadeias, %d residuos, %d atomos"
      % (len(patch[0]), n_res, n_at))
print("antes: %d atomos  ->  reducao de %.1f%%"
      % (n_at_ant, 100 * (1 - n_at / n_at_ant)))
print("memoria esperada ~%.0f%% da tentativa que estourou" % (100 * n_at / n_at_ant))

with open(os.path.join(ENTR, "patch_cadeias_aparado.tsv"), "w") as fh:
    fh.write("pdb_chain\tassembly_chain\treferencia\n")
    for orig, novo in sorted(mapa.items(), key=lambda kv: kv[1]):
        fh.write("%s\t%s\t%s\n" % (novo, orig, "sim" if orig == melhor else "nao"))

# a cadeia A nao foi tocada: confirmar que a exposicao dela nao mudou
try:
    import freesasa
    def area_A(caminho):
        ar = freesasa.calc(freesasa.Structure(caminho)).residueAreas()
        return sum(x.total for x in ar.get("A", {}).values()), \
               sorted(int(n) for n, x in ar.get("A", {}).items() if x.total > 0)
    a_ant, exp_ant = area_A(antigo)
    a_new, exp_new = area_A(saida)
    print("\nSASA da cadeia A: %.1f -> %.1f A^2  (%+.2f%%)"
          % (a_ant, a_new, 100 * (a_new - a_ant) / a_ant))
    print("residuos expostos: %d -> %d" % (len(exp_ant), len(exp_new)))
    if abs(a_new - a_ant) / a_ant > 0.02:
        print("AVISO: a exposicao da cadeia A mudou mais de 2%. O aparo")
        print("removeu material que a tocava - confira antes de usar.")
    nomes = {r.seqid.num: r.name for c in patch[0] if c.name == "A" for r in c}
    rst = os.path.join(ENTR, "rst_vp1_ref_aparado.list")
    with open(rst, "w") as fh:
        for n in exp_new:
            if n in nomes:
                fh.write("R A.%s.%d\n" % (nomes[n], n))
    print("rst_vp1_ref_aparado.list: %d restraints -> %d swarms com -spr 1"
          % (len(exp_new), len(exp_new)))
except ImportError:
    sys.exit("ERRO: freesasa ausente; nao da para refazer a lista de restraints.")

# novos arquivos de restraint combinados
rst_dat = os.path.join(ENTR, "dat_extracelular.list")
for braco in ("naive", "membrane"):
    alvo = os.path.join(ENTR, "rst_montado_%s_aparado.list" % braco)
    with open(alvo, "w") as fh:
        fh.write(open(rst).read())
        if braco == "membrane":
            fh.write(open(rst_dat).read())
    print("  %s: %d linhas" % (os.path.basename(alvo),
                               sum(1 for _ in open(alvo))))

# plano: apontar as corridas montadas para o receptor aparado
plano = os.path.join(BASE, "plano_runs.tsv")
with open(plano) as fh:
    linhas = [l.rstrip("\n").split("\t") for l in fh]
cab, corpo = linhas[0], linhas[1:]
for l in corpo:
    if l[1] == "montado":
        l[4] = "entradas/vp1_montado_aparado.pdb"
        l[7] = "entradas/rst_montado_%s_aparado.list" % l[2]
with open(plano, "w") as fh:
    for l in [cab] + corpo:
        fh.write("\t".join(l) + "\n")
print("\nplano_runs.tsv atualizado para as 6 corridas montadas")

with open(os.path.join(BASE, "MANIFESTO.tsv"), "a") as fh:
    fh.write("%s\t%s\t%d\t%d\t%s\n"
             % ("entradas/vp1_montado_aparado.pdb",
                "%s montagem, patch %g A aparado por residuo" % (PDB_VIRAL, RAIO_PATCH),
                n_res, n_at, sha256(saida)))
print("MANIFESTO.tsv: linha nova com o hash do receptor aparado")

print("\n" + "=" * 78)
print("Nada foi apagado. vp1_montado.pdb original continua no lugar.")
print("Proximo: bash V110_roda_redocking.sh %s 4" % BASE)
print("=" * 78)
