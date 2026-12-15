#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V141 - inventario das corridas de re-docking, para saber QUAIS poses sao as nossas

SOMENTE LEITURA. Nao altera, nao apaga, nao move nada.

POR QUE
-------
/home/juan/redocking_2026 tem 800 top_*.pdb e 3432 gso_*.out. As corridas que
reportamos sao 6 x 100 = 600 poses no braco isolado e 272 swarms no montado.
A diferenca e de tentativas abortadas (o PC desligou duas vezes) ou de corridas
que nao entraram no relato. Escolher 600 de 800 no chute inventa resultado.

Este script le a estrutura e os registros de cada corrida e imprime o que ha,
com data, contagem e semente quando o arquivo de configuracao a registra.
Nao calcula metrica nenhuma: so diz o que existe e onde.

Uso:
  python3 V141_inventario_redocking.py
  python3 V141_inventario_redocking.py /outro/caminho /mais/um
"""

import sys, os, glob, json, re, time

RAIZES = sys.argv[1:] or [
    "/home/juan/redocking_2026",
    "/home/juan/V128_VP1_DAT_20261210_204734_AZFbI5",
]

print("=" * 78)
print("V141 - inventario das corridas de re-docking")
print("=" * 78)


def quando(p):
    try:
        return time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(p)))
    except OSError:
        return "?"


def conta(d, padrao):
    return len(glob.glob(os.path.join(d, padrao)))


def conta_rec(d, padrao):
    return len(glob.glob(os.path.join(d, "**", padrao), recursive=True))


SEMENTES = (r"--seed[ =]+(\S+)", r"-sg[ =]+(\S+)", r"--seed_points[ =]+(\S+)",
            r'"seed"\s*:\s*(\S+?)[,}]', r'"seed_points"\s*:\s*(\S+?)[,}]')


def procura_sementes(d):
    """le setup.json e qualquer log/sh dentro do diretorio da corrida"""
    achados = {}
    cands = []
    for nome in ("setup.json", "lightdock.info", "run.sh", "comando.txt", "cmd.txt"):
        cands += glob.glob(os.path.join(d, nome))
    cands += glob.glob(os.path.join(d, "*.log"))[:4]
    cands += glob.glob(os.path.join(d, "*.sh"))[:4]
    for c in cands:
        try:
            txt = open(c, errors="ignore").read()[:40000]
        except OSError:
            continue
        for pad in SEMENTES:
            for m in re.findall(pad, txt):
                achados.setdefault(os.path.basename(c), set()).add(m.strip('"'))
    return achados


def restricoes(d):
    out = []
    for f in glob.glob(os.path.join(d, "*.list")) + glob.glob(os.path.join(d, "*restr*")):
        try:
            linhas = [l.strip() for l in open(f, errors="ignore") if l.strip()]
        except OSError:
            continue
        out.append((os.path.basename(f), len(linhas), linhas[:3]))
    return out


total_top = total_gso = 0
for raiz in RAIZES:
    print("\n" + "=" * 78)
    if not os.path.isdir(raiz):
        print("NAO EXISTE: %s" % raiz)
        continue
    print("RAIZ: %s   (%s)" % (raiz, quando(raiz)))
    print("=" * 78)
    tt, tg = conta_rec(raiz, "top_*.pdb"), conta_rec(raiz, "gso_*.out")
    total_top += tt; total_gso += tg
    print("  total recursivo: top_*.pdb=%d   gso_*.out=%d   swarm_*=%d"
          % (tt, tg, len(glob.glob(os.path.join(raiz, "**", "swarm_*"), recursive=True))))

    # subdiretorios de primeiro nivel que parecem corridas
    subs = sorted([d for d in glob.glob(os.path.join(raiz, "*")) if os.path.isdir(d)])
    print("\n  subdiretorios de primeiro nivel: %d" % len(subs))
    print("  %-34s %-16s %7s %7s %7s" % ("nome", "modificado", "top", "gso", "swarms"))
    print("  " + "-" * 74)
    for d in subs:
        nt, ng = conta_rec(d, "top_*.pdb"), conta_rec(d, "gso_*.out")
        ns = len(glob.glob(os.path.join(d, "**", "swarm_*"), recursive=True))
        if nt or ng or ns:
            print("  %-34s %-16s %7d %7d %7d"
                  % (os.path.basename(d)[:34], quando(d), nt, ng, ns))
    soltos_t, soltos_g = conta(raiz, "top_*.pdb"), conta(raiz, "gso_*.out")
    if soltos_t or soltos_g:
        print("  %-34s %-16s %7d %7d %7s"
              % ("(soltos na raiz)", quando(raiz), soltos_t, soltos_g, "-"))

    # configuracao e sementes
    print("\n  configuracao encontrada:")
    alvos = [raiz] + subs
    algum = False
    for d in alvos[:12]:
        s = procura_sementes(d)
        if s:
            algum = True
            print("    %s" % d.replace(raiz, "."))
            for arq, vals in sorted(s.items()):
                print("        %-18s sementes: %s" % (arq, ", ".join(sorted(vals))[:60]))
        r = restricoes(d)
        if r:
            algum = True
            print("    %s  restricoes:" % d.replace(raiz, "."))
            for nome, n, amostra in r:
                print("        %-26s %3d linhas   ex.: %s" % (nome, n, amostra))
    if not algum:
        print("    nenhum setup.json / *.list / log com semente nos 12 primeiros niveis.")

    # arquivos de estrutura na raiz, que identificam o braco
    pdbs = sorted(glob.glob(os.path.join(raiz, "*.pdb")))[:10]
    if pdbs:
        print("\n  PDB na raiz (identificam receptor e ligante):")
        for p in pdbs:
            n = sum(1 for l in open(p, errors="ignore") if l.startswith(("ATOM", "HETATM")))
            cad = sorted({l[21] for l in open(p, errors="ignore")
                          if l.startswith(("ATOM", "HETATM"))})
            print("    %-40s %7d atomos  cadeias: %s"
                  % (os.path.basename(p), n, "".join(cad)[:40]))

print("\n" + "=" * 78)
print("RESUMO: top_*.pdb=%d   gso_*.out=%d   nas raizes examinadas"
      % (total_top, total_gso))
print("=" * 78)
print("""
O que eu preciso identificar antes de exportar qualquer numero:

  BRACO ISOLADO   6 corridas independentes, 100 poses cada = 600 top_*.pdb,
                  cada corrida com a sua semente registrada.
  BRACO MONTADO   272 swarms concluidos, 100 poses retidas na analise.

Se o inventario mostrar mais corridas do que essas, me diga quais entraram no
relato - ou, se nao der para saber, a saida honesta e dizer no artigo quantas
corridas foram executadas ao todo e quantas entraram, em vez de reportar 6 de 8
sem criterio. Isso e decisao sua, nao minha.

ATENCAO: a sua home tem outro projeto com a mesma numeracao V1xx (os .tar.gz
RAC1_*). Este script nao toca em nada fora das raizes passadas por argumento.
""")
