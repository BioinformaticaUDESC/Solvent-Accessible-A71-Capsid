#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V109 - Preparacao congelada do re-docking VP1-DAT.

Executa o que o pre-registro PREREGISTRO_redocking_VP1_DAT.md especifica,
e nada alem disso.

NAO sobrescreve nada: tudo vai para um diretorio novo e aborta se ele existir.
NAO roda docking. NAO interpreta resultado.

Produz:
  entradas/vp1_isolado.pdb       receptor do braco ISOLADO (3VBS cadeia A)
  entradas/vp1_montado.pdb       receptor do braco MONTADO (cadeia A + vizinhos <= 40 A)
  entradas/dat.pdb               parceiro (8Y2C cadeia A)
  entradas/dat_extracelular.list residuos ativos do braco MEMBRANE
  entradas/borda_montado.list    residuos de borda do patch (artefato potencial)
  MANIFESTO.tsv                  SHA-256, contagens, origem de cada arquivo
  plano_runs.tsv                 as 12 execucoes, com swarms ja calculados

Uso:
  python3 V109_prepara_redocking.py /home/juan/redocking_2026
"""

import sys, os, json, hashlib, urllib.request, subprocess
from scipy.spatial import cKDTree

RAIO_PATCH = 40.0      # A ao redor da cadeia A, no braco MONTADO
ZONA_BORDA = 10.0      # A a partir da borda do patch -> residuo marcado como borda
RASA_MIN = 0.20        # mesmo criterio da campanha focada original
PDB_VIRAL = "3VBS"     # EV-A71 maduro
CADEIA_VP1 = "A"
PDB_DAT = "8Y2C"       # DAT humano, apo, crio-EM 3,16 A
UNIPROT_DAT = "Q01959"  # SLC6A3 humano
SEEDS = [324324, 157326198, 1700895864]

if len(sys.argv) < 2:
    sys.exit(__doc__)
BASE = os.path.abspath(sys.argv[1])
if os.path.exists(BASE):
    sys.exit("ERRO: %s ja existe. Escolha um caminho novo - este script nunca\n"
             "sobrescreve um diretorio de trabalho existente." % BASE)

BRUTO = os.path.join(BASE, "bruto")
ENTR = os.path.join(BASE, "entradas")
for d in (BASE, BRUTO, ENTR):
    os.makedirs(d)

print("=" * 78)
print("V109 - preparacao do re-docking VP1-DAT")
print("=" * 78)
print("destino: %s" % BASE)

try:
    import gemmi
except ImportError:
    sys.exit("ERRO: gemmi nao encontrado.  pip install gemmi")
try:
    import freesasa
except ImportError:
    freesasa = None
    print("AVISO: freesasa ausente; rASA do DAT nao sera calculada.")
    print("       o braco MEMBRANE usara so a anotacao do UniProt.")
import numpy as np


def sha256(caminho):
    h = hashlib.sha256()
    with open(caminho, "rb") as fh:
        for bloco in iter(lambda: fh.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def baixar(url, destino, rotulo):
    if os.path.exists(destino):
        print("  ja existe: %s" % os.path.basename(destino))
        return destino
    print("  baixando %s ..." % rotulo)
    req = urllib.request.Request(url, headers={"User-Agent": "V109/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r, open(destino, "wb") as fh:
        fh.write(r.read())
    print("    %s  (%d bytes)" % (os.path.basename(destino),
                                  os.path.getsize(destino)))
    return destino


# ---------------------------------------------------------------------------
# 1. Download
# ---------------------------------------------------------------------------
print("\n[1] download das estruturas depositadas")
cif_viral = baixar("https://files.rcsb.org/download/%s.cif" % PDB_VIRAL,
                   os.path.join(BRUTO, "%s.cif" % PDB_VIRAL), PDB_VIRAL)
cif_dat = baixar("https://files.rcsb.org/download/%s.cif" % PDB_DAT,
                 os.path.join(BRUTO, "%s.cif" % PDB_DAT), PDB_DAT)


# ---------------------------------------------------------------------------
# 2. Limpeza canonica (mesma regra do preparo do manuscrito)
# ---------------------------------------------------------------------------
def limpar(st):
    """MSE->MET, remove altloc/H/HETATM/aguas, preserva a numeracao original."""
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    for modelo in st:
        for cadeia in modelo:
            for res in cadeia:
                if res.name == "MSE":
                    res.name = "MET"
                    res.het_flag = "A"
                    for at in res:
                        if at.name == "SE":
                            at.name = "SD"
                            at.element = gemmi.Element("S")
    st.remove_ligands_and_waters()
    st.remove_empty_chains()
    return st


def salvar_cadeia(st, cadeia_id, destino, renomear=None):
    novo = gemmi.Structure()
    novo.spacegroup_hm = "P 1"
    novo.cell = gemmi.UnitCell()
    m = gemmi.Model("1")
    achou = False
    for cadeia in st[0]:
        if cadeia.name == cadeia_id:
            c = cadeia.clone()
            if renomear:
                c.name = renomear
            m.add_chain(c)
            achou = True
    if not achou:
        sys.exit("ERRO: cadeia %s ausente em %s. Cadeias presentes: %s\n"
                 "Falhando em vez de prosseguir com o que encontrar."
                 % (cadeia_id, destino, [c.name for c in st[0]]))
    novo.add_model(m)
    novo.setup_entities()
    novo.write_pdb(destino)
    return sum(len(r) for c in novo[0] for r in c), sum(1 for c in novo[0] for r in c)


print("\n[2] preparo das cadeias")
st_viral = limpar(gemmi.read_structure(cif_viral))
vp1_iso = os.path.join(ENTR, "vp1_isolado.pdb")
n_at_vp1, n_res_vp1 = salvar_cadeia(st_viral, CADEIA_VP1, vp1_iso)
print("  vp1_isolado.pdb   %d residuos, %d atomos" % (n_res_vp1, n_at_vp1))

st_dat = limpar(gemmi.read_structure(cif_dat))
cadeias_dat = [c.name for c in st_dat[0]]
cad_dat = "A" if "A" in cadeias_dat else cadeias_dat[0]
dat_pdb = os.path.join(ENTR, "dat.pdb")
# cadeia "0": o alfabeto do patch usa A-Z, a-z e 1-9, entao o parceiro nunca
# colide com o receptor dentro do mesmo PDB de pose.
CAD_DAT_SAIDA = "0"
n_at_dat, n_res_dat = salvar_cadeia(st_dat, cad_dat, dat_pdb,
                                    renomear=CAD_DAT_SAIDA)
print("  dat.pdb           %d residuos, %d atomos  (cadeia %s de %s -> '%s')"
      % (n_res_dat, n_at_dat, cad_dat, PDB_DAT, CAD_DAT_SAIDA))

# conferencia de sanidade: o sitio 22 tem de existir na VP1
res22 = [r for c in gemmi.read_structure(vp1_iso)[0] for r in c if r.seqid.num == 22]
if not res22:
    sys.exit("ERRO: residuo 22 ausente na VP1 preparada. A numeracao original\n"
             "nao foi preservada - abortando, porque toda a analise depende dela.")
print("  sitio 22 presente: %s%d" % (res22[0].name, res22[0].seqid.num))


# ---------------------------------------------------------------------------
# 3. Patch montado: cadeia A + tudo a <= RAIO_PATCH
# ---------------------------------------------------------------------------
print("\n[3] montagem icosaedrica e recorte do patch (%g A)" % RAIO_PATCH)
st_mont = gemmi.read_structure(cif_viral)
st_mont.setup_entities()
if not st_mont.assemblies:
    sys.exit("ERRO: %s nao declara operadores de montagem. Nao vou inventar\n"
             "um referencial de particula." % PDB_VIRAL)
nome_asm = st_mont.assemblies[0].name
st_mont.transform_to_assembly(nome_asm, gemmi.HowToNameCopiedChain.AddNumber)
st_mont = limpar(st_mont)
tot_at = sum(len(r) for c in st_mont[0] for r in c)
print("  montagem '%s': %d cadeias, %d atomos"
      % (nome_asm, len(st_mont[0]), tot_at))

# cadeia de referencia dentro da montagem = a que reproduz a cadeia A original
ref_xyz = np.array([[a.pos.x, a.pos.y, a.pos.z]
                    for c in gemmi.read_structure(vp1_iso)[0] for r in c for a in r])
ref_cent = ref_xyz.mean(axis=0)

melhor, melhor_d = None, 1e9
for cadeia in st_mont[0]:
    xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cadeia for a in r])
    if len(xyz) != len(ref_xyz):
        continue
    d = np.linalg.norm(xyz.mean(axis=0) - ref_cent)
    if d < melhor_d:
        melhor, melhor_d = cadeia.name, d
if melhor is None:
    sys.exit("ERRO: nenhuma cadeia da montagem tem o mesmo numero de atomos da\n"
             "cadeia A preparada. Abortando em vez de escolher por aproximacao.")
print("  cadeia de referencia na montagem: %s  (centroide a %.3f A da original)"
      % (melhor, melhor_d))
if melhor_d > 0.01:
    print("  AVISO: a cadeia escolhida nao coincide com a original;")
    print("         confira antes de usar o braco MONTADO.")

# KD-tree explicita em vez de gemmi.NeighborSearch: sem condicao periodica de
# contorno, que nao faz sentido numa particula montada e que a celula
# cristalografica herdada do deposito reintroduziria em silencio.
ref_pts = np.array([[a.pos.x, a.pos.y, a.pos.z]
                    for c in st_mont[0] if c.name == melhor for r in c for a in r])
arvore_ref = cKDTree(ref_pts)
vizinhas = {melhor}
for cadeia in st_mont[0]:
    if cadeia.name == melhor:
        continue
    pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cadeia for a in r])
    if len(pts) == 0:
        continue
    d, _ = arvore_ref.query(pts, distance_upper_bound=RAIO_PATCH)
    if np.isfinite(d).any():
        vizinhas.add(cadeia.name)
print("  cadeias no patch: %d" % len(vizinhas))

# O PDB so admite um caractere de cadeia, e transform_to_assembly gera nomes
# como "A10". Renomeia para caracteres unicos, com a cadeia de referencia
# fixada em "A", e registra o mapa - sem ele nao ha como saber depois qual
# copia de VP1 e a de referencia, ja que todas as 60 tem a mesma numeracao.
ALFABETO = ("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
            "abcdefghijklmnopqrstuvwxyz"
            "123456789")
outras = sorted(n for n in vizinhas if n != melhor)
if len(outras) + 1 > len(ALFABETO):
    sys.exit("ERRO: %d cadeias no patch, mais do que o formato PDB comporta.\n"
             "Reduza RAIO_PATCH (exige emenda ao pre-registro)." % (len(outras) + 1))
mapa = {melhor: "A"}
livres = [c for c in ALFABETO if c != "A"]
for i, nome in enumerate(outras):
    mapa[nome] = livres[i]

patch = gemmi.Structure()
patch.spacegroup_hm = "P 1"
m = gemmi.Model("1")
for cadeia in st_mont[0]:
    if cadeia.name in vizinhas:
        nova = cadeia.clone()
        nova.name = mapa[cadeia.name]
        m.add_chain(nova)
patch.add_model(m)
patch.setup_entities()
vp1_mont = os.path.join(ENTR, "vp1_montado.pdb")
patch.write_pdb(vp1_mont)
n_at_patch = sum(len(r) for c in patch[0] for r in c)
print("  vp1_montado.pdb   %d cadeias, %d atomos" % (len(patch[0]), n_at_patch))
print("  cadeia de referencia renomeada para 'A' (era %s na montagem)" % melhor)

with open(os.path.join(ENTR, "patch_cadeias.tsv"), "w") as fh:
    fh.write("pdb_chain\tassembly_chain\treferencia\n")
    for orig, novo in sorted(mapa.items(), key=lambda kv: kv[1]):
        fh.write("%s\t%s\t%s\n" % (novo, orig, "sim" if orig == melhor else "nao"))

# residuos de borda: perto do limite do recorte -> superficie artificial
borda = []
for c in patch[0]:
    for r in c:
        xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
        dmin = arvore_ref.query(xyz)[0].min()
        if dmin > RAIO_PATCH - ZONA_BORDA:
            borda.append("%s %d %s" % (c.name, r.seqid.num, r.name))
with open(os.path.join(ENTR, "borda_montado.list"), "w") as fh:
    fh.write("\n".join(borda) + "\n")
print("  residuos de borda marcados: %d  (poses que os tocam serao sinalizadas)"
      % len(borda))


# ---------------------------------------------------------------------------
# 4. Residuos extracelulares do DAT (braco MEMBRANE)
# ---------------------------------------------------------------------------
print("\n[4] anotacao extracelular do DAT (UniProt %s)" % UNIPROT_DAT)
faixas = []
try:
    url = "https://rest.uniprot.org/uniprotkb/%s.json" % UNIPROT_DAT
    req = urllib.request.Request(url, headers={"User-Agent": "V109/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        up = json.load(r)
    for f in up.get("features", []):
        if f.get("type") == "Topological domain" and \
           "extracellular" in f.get("description", "").lower():
            faixas.append((f["location"]["start"]["value"],
                           f["location"]["end"]["value"]))
    print("  dominios extracelulares anotados: %d" % len(faixas))
    for a, b in faixas:
        print("    %d-%d" % (a, b))
except Exception as e:
    print("  AVISO: nao consegui ler o UniProt (%s)." % e)
    print("  O braco MEMBRANE nao pode ser definido sem essa anotacao.")

extra = set()
for a, b in faixas:
    extra.update(range(a, b + 1))

nome_res = {r.seqid.num: r.name
            for c in gemmi.read_structure(dat_pdb)[0] for r in c}
presentes = set(nome_res)
extra &= presentes
print("  extracelulares presentes em %s: %d" % (PDB_DAT, len(extra)))

if freesasa is not None and extra:
    est = freesasa.Structure(dat_pdb)
    res_sasa = freesasa.calc(est).residueAreas()
    ativos = []
    for cad in res_sasa:
        for num, ar in res_sasa[cad].items():
            try:
                n = int(num)
            except ValueError:
                continue
            if n in extra and ar.relativeTotal is not None \
               and ar.relativeTotal >= RASA_MIN:
                ativos.append(n)
    ativos.sort()
    print("  com rASA >= %.2f: %d residuos ativos" % (RASA_MIN, len(ativos)))
else:
    ativos = sorted(extra)
    print("  sem filtro de rASA: %d residuos ativos" % len(ativos))

# formato de restraint do LightDock: Cadeia.NomeResiduo.Numero, precedido de
# "R " para receptor ou "L " para ligante. O DAT entra como LIGANTE.
with open(os.path.join(ENTR, "dat_extracelular.list"), "w") as fh:
    for n in ativos:
        fh.write("L %s.%s.%d\n" % (CAD_DAT_SAIDA, nome_res[n], n))
print("  escrito em dat_extracelular.list no formato  'L %s.XXX.N'"
      % CAD_DAT_SAIDA)
print("  AVISO: confira contra a sintaxe de restraints da sua versao do")
print("  LightDock antes da producao - as tres primeiras linhas sao:")
for n in ativos[:3]:
    print("    L %s.%s.%d" % (CAD_DAT_SAIDA, nome_res[n], n))


# ---------------------------------------------------------------------------
# 5. Swarms proporcionais a area, para igualar densidade de amostragem
# ---------------------------------------------------------------------------
print("\n[5] swarms e restraints de colocacao (emenda de 30/11)")
SWARMS_ISO = 50          # igual a campanha original
rst_ref = os.path.join(ENTR, "rst_vp1_ref.list")
n_rst_ref = 0
if freesasa is not None:
    a_iso = freesasa.calc(freesasa.Structure(vp1_iso)).totalArea()
    calc_patch = freesasa.calc(freesasa.Structure(vp1_mont))
    a_patch = calc_patch.totalArea()
    areas_patch = calc_patch.residueAreas()

    # area EXPOSTA da cadeia de referencia dentro do patch: e sobre ela que a
    # pergunta incide, nao sobre as 39 cadeias vizinhas
    a_ref, expostos = 0.0, []
    for num, ar in areas_patch.get("A", {}).items():
        a_ref += ar.total
        if ar.total > 0.0:
            try:
                expostos.append(int(num))
            except ValueError:
                pass
    expostos.sort()

    print("  SASA VP1 isolada          %10.1f A^2" % a_iso)
    print("  SASA do patch inteiro     %10.1f A^2" % a_patch)
    print("  SASA da cadeia A no patch %10.1f A^2  (%.1f%% do patch)"
          % (a_ref, 100 * a_ref / a_patch))

    SWARMS_MONT = max(1, int(round(SWARMS_ISO * a_ref / a_iso)))
    print("  swarms: isolado %d, montado %d" % (SWARMS_ISO, SWARMS_MONT))
    print("  densidade: isolado %.2f, montado %.2f swarms por 1000 A^2 de"
          % (1000 * SWARMS_ISO / a_iso, 1000 * SWARMS_MONT / a_ref))
    print("  superficie DISPONIVEL da cadeia de referencia")

    # restraints de receptor: limitam a colocacao de swarms a cadeia A.
    # Nao escolhem residuo de VP1 - so dizem em qual cadeia docar.
    nomes_ref = {r.seqid.num: r.name
                 for c in gemmi.read_structure(vp1_mont)[0] if c.name == "A"
                 for r in c}
    with open(rst_ref, "w") as fh:
        for n in expostos:
            if n in nomes_ref:
                fh.write("R A.%s.%d\n" % (nomes_ref[n], n))
                n_rst_ref += 1
    print("  rst_vp1_ref.list: %d residuos expostos da cadeia A" % n_rst_ref)
    print("  (sem isso, ~%d%% dos swarms cairiam nas cadeias vizinhas e o braco"
          % round(100 * (1 - a_ref / a_patch)))
    print("   montado ficaria com MENOS amostragem util que o isolado)")
else:
    SWARMS_MONT = SWARMS_ISO
    sys.exit("ERRO: freesasa ausente. Sem ele nao da para dimensionar os swarms\n"
             "nem definir os restraints de colocacao, e a comparacao entre\n"
             "bracos fica confundida por amostragem. Instale e rode de novo.")

# arquivos de restraint por combinacao
rst_dat = os.path.join(ENTR, "dat_extracelular.list")
combos = {}
for ctx in ("isolado", "montado"):
    for braco in ("naive", "membrane"):
        partes = []
        if ctx == "montado":
            partes.append(rst_ref)
        if braco == "membrane":
            partes.append(rst_dat)
        if not partes:
            combos[(ctx, braco)] = ""
            continue
        alvo = os.path.join(ENTR, "rst_%s_%s.list" % (ctx, braco))
        with open(alvo, "w") as fh:
            for p in partes:
                with open(p) as src:
                    fh.write(src.read())
        combos[(ctx, braco)] = os.path.relpath(alvo, BASE)
        print("  %-28s %d linhas"
              % (os.path.basename(alvo), sum(1 for _ in open(alvo))))


# ---------------------------------------------------------------------------
# 6. Manifesto e plano
# ---------------------------------------------------------------------------
print("\n[6] manifesto")
linhas = [("arquivo", "origem", "residuos", "atomos", "sha256")]
for cam, origem, nres, nat in (
        (vp1_iso, "%s cadeia %s" % (PDB_VIRAL, CADEIA_VP1), n_res_vp1, n_at_vp1),
        (vp1_mont, "%s montagem %s, patch %g A" % (PDB_VIRAL, nome_asm, RAIO_PATCH),
         sum(1 for c in patch[0] for r in c), n_at_patch),
        (dat_pdb, "%s cadeia %s" % (PDB_DAT, cad_dat), n_res_dat, n_at_dat),
        (cif_viral, "RCSB", "", ""),
        (cif_dat, "RCSB", "", "")):
    linhas.append((os.path.relpath(cam, BASE), origem, str(nres), str(nat),
                   sha256(cam)))
with open(os.path.join(BASE, "MANIFESTO.tsv"), "w") as fh:
    for l in linhas:
        fh.write("\t".join(l) + "\n")
for l in linhas[1:]:
    print("  %-28s %s" % (l[0], l[4][:16] + "..."))

plano = [("run_id", "contexto", "braco", "seed", "receptor", "ligante",
          "swarms", "restraints")]
for contexto, receptor, swarms in (("isolado", "entradas/vp1_isolado.pdb", SWARMS_ISO),
                                   ("montado", "entradas/vp1_montado.pdb", SWARMS_MONT)):
    for braco in ("naive", "membrane"):
        for seed in SEEDS:
            plano.append(("%s__%s__%d" % (contexto, braco, seed), contexto, braco,
                          str(seed), receptor, "entradas/dat.pdb", str(swarms),
                          combos[(contexto, braco)]))
with open(os.path.join(BASE, "plano_runs.tsv"), "w") as fh:
    for l in plano:
        fh.write("\t".join(l) + "\n")

print("\n%d execucoes planejadas (2 contextos x 2 bracos x %d seeds)"
      % (len(plano) - 1, len(SEEDS)))
print("\n" + "=" * 78)
print("PREPARACAO PRONTA - nada foi sobrescrito, nenhum docking foi executado")
print("Congele o pre-registro no Zenodo ANTES de rodar o V110.")
print("=" * 78)
