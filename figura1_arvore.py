#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
figura1_arvore.py  -  Figura 1 do artigo

Arvore filogenomica da ordem, colapsada em genero, com a composicao de habitat
de cada genero ao lado e barra de escala. Rotulos em ingles, como o manuscrito.

LAYOUT EM TRES COLUNAS
  arvore | rotulos | barras de habitat
  A coluna do meio e um eixo invisivel so para os nomes. Com isso o rotulo nao
  invade o painel das barras nem estica a figura, que foi o que estragou a
  primeira versao.

  O nome proposto sai em italico por mathtext, dentro do MESMO objeto de texto
  que o codigo do GTDB: na primeira versao eram dois textos, e a posicao do
  segundo era calculada antes de o layout fechar, de modo que um escrevia por
  cima do outro.

  Genero de uma especie so nao vira cunha: a cunha degeneraria num risco
  vertical. Fica o ramo terminal simples.

HABITAT
  Quatro classes nomeadas mais "outros", cada uma com preenchimento E hachura,
  para a figura sobreviver em escala de cinza e a daltonismo. Largura da
  divisao igual ao numero de especies, com grade fraca atras, porque as barras
  ficam longe do eixo.

SUPORTE
  Circulo cheio no no do genero quando 100/100, vazio quando bem sustentado sem
  ser 100/100, nada abaixo disso. Vem da arvore principal; a concordancia das
  outras tres e assunto do texto e da legenda.

SAIDAS
    20_figuras/figura1_arvore.pdf               o entregavel, vetorial
    20_figuras/.conferencia/figura1_arvore.png  copia de trabalho, so para olhar

COMO RODAR
    python3 figura1_arvore.py

Precisa de matplotlib e numpy.
"""

import os, sys, csv, re
from collections import defaultdict, Counter

try:
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Rectangle
except ImportError as e:
    sys.exit("Falta %s.  pip install matplotlib numpy" % e.name)

JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
LARGURA_POL = 7.2
BASE, MENOR, MENORZINHO = 9, 8, 7

NOMES = {"JAMCUS01": "Duriniplasma", "JAJYEA01": "Gimliplasma",
         "JAJZYH01": "Baliniplasma", "JAKAAX01": "Gloiniplasma",
         "JAKIWV01": "Elrondiplasma", "Lutacidiplasma": "Lutacidiplasma"}

#          chave no final_tips.tsv      rotulo da chave        cor        hachura
HABITAT = [("acid mine / tailings",      "acid mine drainage",  "#2b2b2b", ""),
           ("soil",                      "soil",                "#8c8c8c", "//"),
           ("peat / bog / fen",          "peat, bog or fen",    "#cfcfcf", "xx"),
           ("hot spring / geothermal",   "hot spring",          "#5e5e5e", "..")]
OUTROS = ("other or not stated", "#ffffff", "\\\\")
EXTERNO_ROT = "12 genomes, 10 other orders"
ESCALA_ROT = "substitutions per site"
EIXO_ROT = "species"

def achar_raiz():
    cands, d = [], os.path.abspath(os.getcwd())
    while True:
        cands += [d, os.path.join(d, "UBA184")]
        p = os.path.dirname(d)
        if p == d:
            break
        d = p
    casa = os.path.expanduser("~")
    for base in (os.path.join(casa, "Downloads"), casa, "/media", "/mnt", "/run/media"):
        if not os.path.isdir(base):
            continue
        cands.append(os.path.join(base, "UBA184"))
        try:
            for n1 in sorted(os.listdir(base))[:40]:
                p1 = os.path.join(base, n1)
                if os.path.isdir(p1):
                    cands.append(os.path.join(p1, "UBA184"))
                    try:
                        for n2 in sorted(os.listdir(p1))[:40]:
                            cands.append(os.path.join(p1, n2, "UBA184"))
                    except OSError:
                        pass
        except OSError:
            pass
    seen = set()
    for c in cands:
        c = os.path.abspath(c)
        if c in seen:
            continue
        seen.add(c)
        if os.path.isdir(os.path.join(c, "10_arvore_final")):
            return c
    sys.exit("Nao achei a pasta UBA184 com 10_arvore_final dentro.")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)
SAIDA = os.path.join(RAIZ, "20_figuras")
try:
    os.makedirs(os.path.join(SAIDA, ".conferencia"), exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "20_figuras")
    os.makedirs(os.path.join(SAIDA, ".conferencia"), exist_ok=True)
    print("   aviso: gravando fora do projeto")
print("saida:", SAIDA)

# --------------------------------------------------------------- Newick
def ler_newick(s):
    s = s.strip().rstrip(";"); i = 0
    def no():
        nonlocal i
        kids = []
        if s[i] == "(":
            i += 1
            while True:
                kids.append(no())
                if s[i] == ",":
                    i += 1
                else:
                    i += 1; break
        m = re.match(r"([^,():]*)(?::([-\d.eE+]+))?", s[i:])
        rot, c = m.group(1), m.group(2); i += m.end()
        return {"rot": rot, "bl": float(c) if c else 0.0, "kids": kids, "pai": None}
    r = no()
    def liga(n):
        for k in n["kids"]:
            k["pai"] = n; liga(k)
    liga(r)
    return r

def folhas(n):
    return [n["rot"]] if not n["kids"] else [x for k in n["kids"] for x in folhas(k)]

def achar_no(n, alvo):
    if set(folhas(n)) == alvo:
        return n
    for k in n["kids"]:
        if alvo <= set(folhas(k)):
            r = achar_no(k, alvo)
            if r is not None:
                return r
    return None

def reenraiza(arv, no_alvo):
    """nova raiz no meio do ramo acima de no_alvo, por lista de adjacencia"""
    if no_alvo["pai"] is None:
        return arv
    adj = defaultdict(list)
    def liga(n):
        for k in n["kids"]:
            adj[id(n)].append((k, k["bl"]))
            adj[id(k)].append((n, k["bl"]))
            liga(k)
    liga(arv)
    def constroi(n, veio, bl):
        viz = [(v, l) for v, l in adj[id(n)] if v is not veio]
        if len(viz) == 1 and n["kids"]:
            v, l = viz[0]
            return constroi(v, n, bl + l)
        novo = {"rot": n["rot"], "bl": bl, "kids": [], "pai": None}
        for v, l in viz:
            f = constroi(v, n, l); f["pai"] = novo; novo["kids"].append(f)
        return novo
    meio = no_alvo["bl"] / 2.0
    raiz = {"rot": "", "bl": 0.0, "kids": [], "pai": None}
    a = constroi(no_alvo, no_alvo["pai"], meio)
    b = constroi(no_alvo["pai"], no_alvo, meio)
    a["pai"] = raiz; b["pai"] = raiz; raiz["kids"] = [a, b]
    return raiz

with open(os.path.join(RAIZ, "10_arvore_final", "final.treefile")) as fh:
    ARV = ler_newick(fh.read())
with open(os.path.join(RAIZ, "10_arvore_final", "final_tips.tsv")) as fh:
    tips = list(csv.DictReader(fh, delimiter="\t"))
INGRUPO = {r["tip"] for r in tips if r["gtdb_species"] != "outgroup"}
EXTERNO = {r["tip"] for r in tips if r["gtdb_species"] == "outgroup"}
GEN = {r["tip"]: r["gtdb_genus"] for r in tips if r["tip"] in INGRUPO}
AMB = {r["tip"]: r["main_environment"] for r in tips if r["tip"] in INGRUPO}
ESP = {r["tip"]: r["gtdb_species"] for r in tips if r["tip"] in INGRUPO}
ponta_de = {v: k for k, v in ESP.items()}
fora = ponta_de.get(JUNTAR[1])
TODAS_ING = set(INGRUPO)
if fora:
    for d in (GEN, AMB, ESP):
        d.pop(fora, None)
    INGRUPO.discard(fora)
print("   pontas: %d do grupo interno (apos a juncao), %d externas"
      % (len(INGRUPO), len(EXTERNO)))

no_ing = achar_no(ARV, TODAS_ING)
if no_ing is None:
    sys.exit("O grupo interno nao forma clado na arvore.")
ARV = reenraiza(ARV, no_ing)

# --------------------------------------------------------------- colapso
def suporte(rot):
    m = re.match(r"^([\d.]+)/([\d.]+)$", (rot or "").strip())
    return (float(m.group(1)), float(m.group(2))) if m else (None, None)

def monta(n):
    fs = folhas(n)
    if fs and set(fs) <= EXTERNO:
        return [{"tipo": "externo", "no": n, "n": len(fs)}]
    gens = {GEN[f] for f in fs if f in GEN}
    if len(gens) == 1 and not (set(fs) & EXTERNO):
        return [{"tipo": "genero", "genero": gens.pop(), "no": n,
                 "pontas": [f for f in fs if f in INGRUPO]}]
    out = []
    for k in n["kids"]:
        out += monta(k)
    return out

CUNHAS = monta(ARV)
print("   cunhas: %s" % ", ".join(c.get("genero", "externos") for c in CUNHAS))

def dist_raiz(n):
    d, p = 0.0, n
    while p["pai"] is not None:
        d += p["bl"]; p = p["pai"]
    return d
def max_ponta(n):
    return dist_raiz(n) if not n["kids"] else max(max_ponta(k) for k in n["kids"])

for c in CUNHAS:
    c["x0"] = dist_raiz(c["no"])
    c["x1"] = max_ponta(c["no"])
    c["sh"], c["ufb"] = suporte(c["no"]["rot"])
    c["nsp"] = len(c["pontas"]) if c["tipo"] == "genero" else c["n"]
for i, c in enumerate(CUNHAS):
    c["y"] = len(CUNHAS) - 1 - i

def y_de(n):
    for c in CUNHAS:
        if c["no"] is n:
            return c["y"]
    return float(np.mean([y_de(k) for k in n["kids"]]))

segmentos = []
def anda(n):
    if any(c["no"] is n for c in CUNHAS):
        return
    yk = [y_de(k) for k in n["kids"]]
    xn = dist_raiz(n)
    segmentos.append(("v", xn, min(yk), max(yk)))
    for k, y in zip(n["kids"], yk):
        segmentos.append(("h", xn, dist_raiz(k), y))
        anda(k)
anda(ARV)

# --------------------------------------------------------------- desenho
plt.rcParams.update({
    "font.size": BASE, "axes.labelsize": BASE, "xtick.labelsize": MENORZINHO,
    "ytick.labelsize": MENORZINHO, "legend.fontsize": MENOR,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.direction": "out", "savefig.dpi": 600, "savefig.bbox": "tight",
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans",
    "mathtext.fontset": "dejavusans",
})
nlin = len(CUNHAS)
alt = max(2.8, 0.40 * nlin + 1.1)
fig, (axT, axL, axB) = plt.subplots(
    1, 3, figsize=(LARGURA_POL, alt),
    gridspec_kw={"width_ratios": [2.3, 1.5, 1.2], "wspace": 0.04},
    layout="constrained")

for tipo, a, b, *resto in segmentos:
    if tipo == "v":
        axT.plot([a, a], [b, resto[0]], color="black", lw=0.8, solid_capstyle="round")
    else:
        axT.plot([a, b], [resto[0], resto[0]], color="black", lw=0.8, solid_capstyle="round")

ALT = 0.34
for c in CUNHAS:
    y = c["y"]
    if c["nsp"] > 1 and c["x1"] > c["x0"]:
        cor = "#d9d9d9" if c["tipo"] == "externo" else "#f2f2f2"
        axT.add_patch(Polygon([[c["x0"], y], [c["x1"], y - ALT], [c["x1"], y + ALT]],
                              closed=True, facecolor=cor, edgecolor="black", lw=0.7))
    if c["tipo"] == "genero" and c["sh"] is not None:
        cheio = c["sh"] >= 99.95 and c["ufb"] >= 99.95
        bom = c["sh"] >= 80 and c["ufb"] >= 95
        if cheio or bom:
            axT.plot([c["x0"]], [y], marker="o", ms=3.2,
                     mfc="black" if cheio else "white", mec="black", mew=0.7,
                     zorder=5, clip_on=False)

xmax = max(c["x1"] for c in CUNHAS)
axT.set_xlim(-0.015 * xmax, xmax * 1.02)
for s in ("top", "right", "left", "bottom"):
    axT.spines[s].set_visible(False)
axT.set_xticks([]); axT.set_yticks([])

passo = 10 ** np.floor(np.log10(xmax / 4))
esc = passo
for mult in (1, 2, 5, 10):
    if passo * mult <= xmax / 3:
        esc = passo * mult
ybar = -1.00
axT.plot([0, esc], [ybar, ybar], color="black", lw=1.0, clip_on=False)
axT.text(esc / 2, ybar - 0.22, "%g %s" % (esc, ESCALA_ROT),
         ha="center", va="top", fontsize=MENORZINHO)

# --- coluna dos rotulos
for c in CUNHAS:
    if c["tipo"] == "externo":
        txt = EXTERNO_ROT
    else:
        g = c["genero"]; nome = NOMES.get(g)
        if nome and nome != g:
            txt = r"$\mathit{%s}$ (%s)" % (nome, g)
        elif nome:
            txt = r"$\mathit{%s}$" % nome
        else:
            txt = g
    axL.text(0.01, c["y"], txt, va="center", ha="left", fontsize=BASE)
axL.set_xlim(0, 1)
for s in ("top", "right", "left", "bottom"):
    axL.spines[s].set_visible(False)
axL.set_xticks([]); axL.set_yticks([])

# --- barras de habitat
nmax = max(c["nsp"] for c in CUNHAS if c["tipo"] == "genero")
p = next((x for x in (1, 2, 5, 10, 20) if nmax / x <= 6), 20)
ticks = list(range(0, nmax + 1, p))
for t in ticks[1:]:
    axB.axvline(t, color="#dddddd", lw=0.5, zorder=0)
for c in CUNHAS:
    if c["tipo"] == "externo":
        continue
    cont = Counter(AMB[t] for t in c["pontas"])
    esq = 0
    for k, _, cor, hat in HABITAT:
        v = cont.pop(k, 0)
        if v:
            axB.add_patch(Rectangle((esq, c["y"] - ALT), v, 2 * ALT, facecolor=cor,
                                    edgecolor="black", lw=0.5, hatch=hat, zorder=2))
            esq += v
    v = sum(cont.values())
    if v:
        axB.add_patch(Rectangle((esq, c["y"] - ALT), v, 2 * ALT, facecolor=OUTROS[1],
                                edgecolor="black", lw=0.5, hatch=OUTROS[2], zorder=2))
axB.set_xlim(0, nmax * 1.03)
axB.set_xticks(ticks)
axB.set_xlabel(EIXO_ROT)
axB.set_yticks([])
for s in ("top", "right", "left"):
    axB.spines[s].set_visible(False)

for a in (axT, axL, axB):
    a.set_ylim(-1.45, nlin - 0.35)

# chave das hachuras, fora da area de dados, sob a figura inteira
from matplotlib.patches import Patch
chaves = [Patch(facecolor=cor, edgecolor="black", lw=0.5, hatch=hat, label=rot)
          for _, rot, cor, hat in HABITAT]
chaves.append(Patch(facecolor=OUTROS[1], edgecolor="black", lw=0.5,
                    hatch=OUTROS[2], label=OUTROS[0]))
fig.legend(handles=chaves, loc="outside lower center", ncols=3, frameon=False,
           fontsize=MENOR, handlelength=1.6, handleheight=1.0,
           columnspacing=1.4, borderaxespad=0.2)

pdf = os.path.join(SAIDA, "figura1_arvore.pdf")
png = os.path.join(SAIDA, ".conferencia", "figura1_arvore.png")
fig.savefig(pdf)
fig.savefig(png, dpi=300)
print("\nentregavel: %s" % pdf)
print("copia para conferir: %s" % png)

# --------------------------------------------------------------- conferencia
ren = fig.canvas.get_renderer()
try:
    larg = fig.get_tightbbox(ren).width
except Exception:
    larg = fig.get_size_inches()[0]
print("largura salva: %.2f pol (alvo %.2f)" % (larg, LARGURA_POL))
textos = [t for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip()]
cx = []
for t in textos:
    try:
        cx.append((t, t.get_window_extent(ren)))
    except Exception:
        pass
col = []
for i in range(len(cx)):
    for j in range(i + 1, len(cx)):
        if cx[i][1].overlaps(cx[j][1]):
            col.append((cx[i][0].get_text()[:24], cx[j][0].get_text()[:24]))
fator = larg / fig.get_size_inches()[0]
peq = [(t.get_text()[:24], round(t.get_fontsize() * fator, 1))
       for t in textos if t.get_fontsize() * fator < 7 - 1e-6]
print("textos sobrepostos: %d %s" % (len(col), col[:5] if col else ""))
print("textos sob 7 pt:    %d %s" % (len(peq), peq[:5] if peq else ""))
if larg > LARGURA_POL + 0.05:
    print("ATENCAO: mais larga que a pagina; encurte rotulos ou mude width_ratios")
print("\nTERMINOU")
