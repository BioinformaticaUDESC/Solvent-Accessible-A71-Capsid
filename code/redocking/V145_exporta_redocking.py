#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V145 - exporta os dados por pose do re-docking (corrige o V143)

SOMENTE LEITURA sobre as corridas. So escreve em /home/juan/dados_figuras_v32/
e nunca sobrescreve.

O QUE FAZ
---------
Braco isolado (6 corridas, 600 poses): para cada pose, a distancia minima entre
qualquer atomo do residuo 22 da cadeia de referencia e qualquer atomo do
parceiro, e o rotulo de contato no corte declarado (4.0 A). Dai saem a contagem
por corrida e o total.

Braco montado: a mesma leitura, mais o raio do centroide do parceiro a partir do
centroide da particula, SE os arquivos de referencia forem encontrados. O
referencial das poses do LightDock nao e o do deposito, entao o raio so e
calculado depois de superpor a cadeia estatica da pose sobre a original
(Kabsch). Sem a estrutura original o script NAO estima o raio - deixa a coluna
vazia e diz o que falta.

O QUE NAO FAZ
-------------
Nao recalcula enriquecimento, IC nem AUC de deslocamento. Esses tres dependem da
definicao exata que o V111 usou, que esta na sua maquina. O script imprime a
contagem bruta de contatos para voce conferir contra o que ja esta no
manuscrito; se a contagem nao bater, nao use as tabelas e me avise.

CORRECAO SOBRE O V142
---------------------
O V142 usava o centroide do arquivo REFERENCIA como centroide da particula.
Isso so estaria certo se REFERENCIA fosse a particula inteira - e no braco
montado o receptor e o PATCH aparado, cujo centroide nao e o da particula. O
raio sairia errado sem avisar. Agora sao duas coisas separadas:

  REFERENCIA=  o receptor estatico como entrou no docking (para a superposicao
               de Kabsch que devolve a pose ao referencial do deposito)
  PARTICULA=   a particula montada inteira, de onde sai o centroide
  CENTROIDE=   alternativa a PARTICULA: "x,y,z" direto

Sem PARTICULA nem CENTROIDE o raio NAO e calculado - coluna vazia, nunca
numero errado.

Uso:
  python3 V143_exporta_redocking.py /home/juan/redocking_2026/runs
  REFERENCIA=<receptor estatico>.pdb PARTICULA=<particula montada>.pdb \
  python3 V143_exporta_redocking.py /home/juan/redocking_2026/runs
"""

import sys, os, glob, csv, re
import numpy as np

RAIZ = sys.argv[1] if len(sys.argv) > 1 else "/home/juan/redocking_2026/runs"
OUT = os.environ.get("SAIDA", "/home/juan/dados_figuras_v32")
REFER = os.environ.get("REFERENCIA", "")
PART = os.environ.get("PARTICULA", "")
CENT = os.environ.get("CENTROIDE", "")
CAD_REF = os.environ.get("CADEIA_REF", "A")
CAD_LIG = os.environ.get("CADEIA_LIG", "0")
RES = int(os.environ.get("RESIDUO", "22"))
CORTE = float(os.environ.get("CORTE", "4.0"))
MIN_CASADOS = int(os.environ.get("MIN_CASADOS", "100"))

print("=" * 78)
print("V145 - exportacao por pose do re-docking")
print("=" * 78)
print("raiz: %s" % RAIZ)
print("cadeia de referencia '%s', parceiro '%s', residuo %d, corte %.1f A"
      % (CAD_REF, CAD_LIG, RES, CORTE))
os.makedirs(OUT, exist_ok=True)


def grava(nome, cab, linhas):
    c = os.path.join(OUT, nome)
    if os.path.exists(c):
        print("  JA EXISTE, nao sobrescrevi: %s" % c)
        return
    with open(c, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cab); w.writerows(linhas)
    print("  gravado: %-36s %5d linhas" % (nome, len(linhas)))


def le_pdb(caminho):
    """devolve (cadeia, nres, nome_atomo, xyz) por atomo, sem hidrogenio"""
    cad, nres, nome, xyz = [], [], [], []
    with open(caminho, errors="ignore") as fh:
        for l in fh:
            if not l.startswith(("ATOM", "HETATM")):
                continue
            el = l[76:78].strip() or l[12:16].strip()[:1]
            if el == "H":
                continue
            try:
                x, y, z = float(l[30:38]), float(l[38:46]), float(l[46:54])
            except ValueError:
                continue
            cad.append(l[21])
            nome.append(l[12:16].strip())
            try:
                nres.append(int(l[22:26]))
            except ValueError:
                nres.append(-999)
            xyz.append((x, y, z))
    return np.array(cad), np.array(nres), np.array(nome), np.array(xyz)


def casa_atomos(cadA, nresA, nomeA, xyzA, selA,
                cadB, nresB, nomeB, xyzB, selB):
    """casa por (numero do residuo, nome do atomo); devolve as duas nuvens na
    mesma ordem. Nao exige contagens iguais - usa a intersecao."""
    ia = {(int(nresA[i]), str(nomeA[i])): i for i in np.flatnonzero(selA)}
    ib = {(int(nresB[i]), str(nomeB[i])): i for i in np.flatnonzero(selB)}
    chaves = sorted(set(ia) & set(ib))
    if not chaves:
        return None, None, 0
    P = xyzA[[ia[k] for k in chaves]]
    Q = xyzB[[ib[k] for k in chaves]]
    return P, Q, len(chaves)


def kabsch(P, Q):
    """rotacao+translacao que leva P sobre Q; devolve (R, t, rmsd)"""
    cp, cq = P.mean(0), Q.mean(0)
    H = (P - cp).T @ (Q - cq)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = cq - R @ cp
    rms = np.sqrt((((R @ P.T).T + t - Q) ** 2).sum(1).mean())
    return R, t, rms


corridas = sorted([d for d in glob.glob(os.path.join(RAIZ, "*")) if os.path.isdir(d)])
print("\ncorridas encontradas: %d" % len(corridas))

ref_cad = ref_nres = ref_xyz = None
centro_particula = None
if REFER and os.path.exists(REFER):
    ref_cad, ref_nres, ref_nome, ref_xyz = le_pdb(REFER)
    print("referencia para Kabsch: %s  (%d atomos)" % (REFER, len(ref_xyz)))
elif REFER:
    print("REFERENCIA nao encontrada: %s" % REFER)
else:
    print("sem REFERENCIA=: o braco montado sai sem raio (coluna vazia).")

if CENT:
    try:
        centro_particula = np.array([float(v) for v in CENT.split(",")])
        print("centroide da particula, dado por CENTROIDE=: %.3f %.3f %.3f"
              % tuple(centro_particula))
    except ValueError:
        sys.exit("ERRO: CENTROIDE= precisa de tres numeros separados por virgula.")
elif PART and os.path.exists(PART):
    _, _, _, pxyz = le_pdb(PART)
    centro_particula = pxyz.mean(0)
    print("centroide da particula, de %s: %.3f %.3f %.3f  (%d atomos)"
          % (PART, *centro_particula, len(pxyz)))
elif PART:
    sys.exit("ERRO: PARTICULA nao encontrada: %s" % PART)

if ref_xyz is not None and centro_particula is None:
    print("AVISO: ha REFERENCIA mas nao ha PARTICULA nem CENTROIDE.")
    print("  O centroide do receptor estatico NAO e o da particula quando o")
    print("  receptor e um patch. O raio fica vazio em vez de sair errado.")

poses_lin, resumo_lin = [], []
for d in corridas:
    nome = os.path.basename(d)
    partes = nome.split("__")
    contexto = partes[0] if partes else ""
    braco = partes[1] if len(partes) > 1 else ""
    seed = partes[2] if len(partes) > 2 else ""
    tops = sorted(glob.glob(os.path.join(d, "**", "top_*.pdb"), recursive=True),
                  key=lambda p: int(re.search(r"top_(\d+)", os.path.basename(p)).group(1))
                  if re.search(r"top_(\d+)", os.path.basename(p)) else 0)
    if not tops:
        print("  %-34s sem top_*.pdb - corrida vazia, registrada como tal" % nome)
        resumo_lin.append([nome, contexto, braco, seed, 0, "", "", "", "vazia"])
        continue
    # poses duplicadas (lgd_top rodado duas vezes): mantem um por numero
    vistos, unicos = set(), []
    for p in tops:
        k = os.path.basename(p)
        if k not in vistos:
            vistos.add(k); unicos.append(p)
    n_contato, dists = 0, []
    aviso = ""
    for p in unicos:
        cad, nres, anome, xyz = le_pdb(p)
        mref = (cad == CAD_REF) & (nres == RES)
        mlig = (cad == CAD_LIG)
        if not mref.any() or not mlig.any():
            aviso = "cadeias %s" % "".join(sorted(set(cad)))[:20]
            continue
        A, B = xyz[mref], xyz[mlig]
        dmin = float(np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)).min())
        ct = int(dmin <= CORTE)
        n_contato += ct
        dists.append(dmin)
        raio = ""
        if contexto.startswith("mont") and ref_xyz is not None and centro_particula is not None:
            P, Q, n_casados = casa_atomos(cad, nres, anome, xyz, cad == CAD_REF,
                                          ref_cad, ref_nres, ref_nome, ref_xyz,
                                          ref_cad == CAD_REF)
            if n_casados < MIN_CASADOS:
                aviso = "so %d atomos casados entre pose e referencia" % n_casados
            else:
                R, t, rms = kabsch(P, Q)
                if rms <= 0.5:
                    Bc = (R @ B.T).T + t
                    raio = "%.3f" % float(np.linalg.norm(Bc.mean(0) - centro_particula))
                    if not aviso:
                        aviso = "Kabsch sobre %d atomos, RMSD %.4f A" % (n_casados, rms)
                else:
                    aviso = "Kabsch RMSD %.3f > 0.5 (sobre %d atomos)" % (rms, n_casados)
        poses_lin.append([nome, contexto, braco, seed,
                          os.path.basename(p).replace(".pdb", ""),
                          "%.4f" % dmin, ct, raio])
    dists = np.array(dists) if dists else np.array([np.nan])
    resumo_lin.append([nome, contexto, braco, seed, len(unicos), n_contato,
                       "%.4f" % np.nanmin(dists), "%.4f" % np.nanmedian(dists),
                       aviso or "ok"])
    print("  %-34s %3d poses  contatos res%d: %d  dist min %.2f A  %s"
          % (nome, len(unicos), RES, n_contato, np.nanmin(dists), aviso or ""))

grava("tabela3a_redocking_poses.tsv",
      ["run_id", "contexto", "braco", "seed", "pose_id",
       "dist_min_res%d_parceiro" % RES, "contato_res%d" % RES, "raio_centroide_parceiro"],
      poses_lin)
grava("tabela3b_redocking_resumo.tsv",
      ["run_id", "contexto", "braco", "seed", "n_poses", "contatos_res%d" % RES,
       "dist_min_A", "dist_mediana_A", "estado"], resumo_lin)

iso = [r for r in resumo_lin if str(r[1]).startswith("isol")]
print("\n" + "=" * 78)
print("CONFERENCIA contra o que ja esta no manuscrito")
print("=" * 78)
print("  braco isolado: %d corridas, %d poses, %d contatos no residuo %d"
      % (len(iso), sum(int(r[4]) for r in iso),
         sum(int(r[5]) for r in iso if str(r[5]).isdigit()), RES))
print("  o manuscrito diz: 6 corridas, 600 poses, 0 contatos.")
print("  se nao bater, NAO use as tabelas e me avise - a diferenca e informacao,")
print("  nao detalhe.")
print("\n  enriquecimento, IC e AUC de deslocamento nao sao recalculados aqui:")
print("  dependem da definicao que o V111 usou. Estao no manuscrito e sao tres")
print("  numeros por corrida - nao precisam de tabela para virar figura.")
print("\nSOMENTE LEITURA sobre as corridas. Nada fora de %s foi alterado." % OUT)
print("=" * 78)
