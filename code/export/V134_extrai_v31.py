#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V134 - extrai o texto do V31 (.docx) para texto puro, para eu poder editar linha a linha

SOMENTE LEITURA sobre o .docx. Nao altera, nao sobrescreve e nao regrava o original.
A saida vai para um arquivo NOVO; se ja existir, o script aborta em vez de sobrescrever.

Uso:
  python3 V134_extrai_v31.py /caminho/para/Manuscript_Proteins_V31.docx
  python3 V134_extrai_v31.py /caminho/para/V31.docx --bloco 2     # imprime so o bloco 2

Sem --bloco: grava o .md e imprime o indice de secoes com tamanho, para voce escolher
o que colar. Com --bloco N: imprime aquele pedaco pronto para copiar.
"""

import sys, os, re, zipfile, html

if len(sys.argv) < 2:
    sys.exit(__doc__)
DOCX = sys.argv[1]
BLOCO = None
if "--bloco" in sys.argv:
    try:
        BLOCO = int(sys.argv[sys.argv.index("--bloco") + 1])
    except (IndexError, ValueError):
        sys.exit("ERRO: --bloco precisa de um numero")

if not os.path.exists(DOCX):
    sys.exit("ERRO: nao achei %s" % DOCX)
if not zipfile.is_zipfile(DOCX):
    sys.exit("ERRO: %s nao e um .docx (nao e zip). Se for .doc antigo, me avise." % DOCX)

SAIDA = os.path.splitext(DOCX)[0] + "_extraido_V134.md"

NS = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def texto_do_docx(caminho):
    """le word/document.xml e devolve uma lista de (estilo, texto) por paragrafo"""
    import xml.etree.ElementTree as ET
    with zipfile.ZipFile(caminho) as z:
        nomes = z.namelist()
        if "word/document.xml" not in nomes:
            sys.exit("ERRO: word/document.xml ausente. Conteudo: %s" % nomes[:20])
        xml = z.read("word/document.xml")
    raiz = ET.fromstring(xml)
    paras = []
    corpo = raiz.find(NS + "body")
    if corpo is None:
        sys.exit("ERRO: corpo do documento nao encontrado.")
    for p in corpo.iter(NS + "p"):
        estilo = ""
        ppr = p.find(NS + "pPr")
        if ppr is not None:
            st = ppr.find(NS + "pStyle")
            if st is not None:
                estilo = st.get(NS + "val") or ""
        partes = []
        for t in p.iter(NS + "t"):
            partes.append(t.text or "")
        # quebras de linha dentro do paragrafo
        txt = "".join(partes).strip()
        paras.append((estilo, txt))
    # tabelas: marca onde estao, sem tentar reconstruir o layout
    n_tab = len(list(corpo.iter(NS + "tbl")))
    return paras, n_tab


paras, n_tab = texto_do_docx(DOCX)
nao_vazios = [(e, t) for e, t in paras if t]
print("=" * 78)
print("V134 - extracao do V31")
print("=" * 78)
print("arquivo:     %s" % DOCX)
print("tamanho:     %.1f MB" % (os.path.getsize(DOCX) / 1e6))
print("paragrafos:  %d (%d com texto)" % (len(paras), len(nao_vazios)))
print("tabelas:     %d (nao reconstruidas; aparecem como marcador)" % n_tab)

# monta o markdown, tratando estilos de titulo
linhas = []
for estilo, txt in paras:
    if not txt:
        continue
    e = estilo.lower()
    if e.startswith("heading") or e in ("title", "subtitle"):
        nivel = 1
        m = re.search(r"(\d+)", e)
        if m:
            nivel = min(int(m.group(1)), 6)
        linhas.append("#" * nivel + " " + txt)
    else:
        linhas.append(txt)
md = "\n\n".join(linhas) + "\n"

# indice de secoes: titulos reais, ou linhas curtas que parecem cabecalho
idx = []
for i, l in enumerate(linhas):
    if l.startswith("#"):
        idx.append((i, l.lstrip("# ").strip()))
if not idx:
    PADROES = (r"^abstract$", r"^introduction$", r"^results?$", r"^discussion$",
               r"^methods?$", r"^materials and methods$", r"^conclusions?$",
               r"^references$", r"^acknowledg", r"^supplementary", r"^table \d",
               r"^figure \d", r"^data availability", r"^author contributions")
    for i, l in enumerate(linhas):
        s = l.strip().lower().rstrip(":")
        if len(l) < 70 and any(re.match(p, s) for p in PADROES):
            idx.append((i, l.strip()))

if idx:
    print("\nsecoes detectadas:")
    for i, (li, nome) in enumerate(idx):
        fim = idx[i + 1][0] if i + 1 < len(idx) else len(linhas)
        chars = sum(len(x) for x in linhas[li:fim])
        print("  %2d  %-46s %7d caracteres" % (i + 1, nome[:46], chars))
else:
    print("\nnenhum cabecalho detectado - o documento nao usa estilos de titulo.")

# blocos de ~12000 caracteres para colar em pedacos
BLOCOS, atual, tam = [], [], 0
for l in linhas:
    if tam + len(l) > 12000 and atual:
        BLOCOS.append(atual); atual, tam = [], 0
    atual.append(l); tam += len(l)
if atual:
    BLOCOS.append(atual)

if BLOCO is not None:
    if not (1 <= BLOCO <= len(BLOCOS)):
        sys.exit("ERRO: bloco %d nao existe. Ha %d blocos." % (BLOCO, len(BLOCOS)))
    print("\n" + "=" * 78)
    print("BLOCO %d de %d - copie daqui para baixo" % (BLOCO, len(BLOCOS)))
    print("=" * 78 + "\n")
    print("\n\n".join(BLOCOS[BLOCO - 1]))
    raise SystemExit(0)

print("\nblocos para colar: %d (cada um ~12 mil caracteres)" % len(BLOCOS))
print("  veja um com:  python3 V134_extrai_v31.py '%s' --bloco 1" % DOCX)

if os.path.exists(SAIDA):
    print("\nAVISO: %s ja existe. NAO sobrescrevi." % SAIDA)
    print("Apague ou renomeie se quiser gerar de novo.")
else:
    with open(SAIDA, "w", encoding="utf-8") as fh:
        fh.write(md)
    print("\ngravado: %s  (%.1f kB)" % (SAIDA, len(md.encode("utf-8")) / 1e3))
    print("Pode anexar esse .md no chat - e texto puro, leve.")

print("\nO .docx original nao foi tocado.")
print("=" * 78)
