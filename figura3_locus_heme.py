#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
figura3_locus_heme.py  -  Figura 3 do artigo: o arranjo do locus do heme

Uma linha por genero, na ordem da arvore, mostrando como os seis genes estao
dispostos no genoma. O leitor ve hemA e hemB encostados numa linha e
separados por dois genes noutra, e e isso que a figura existe para mostrar.

POR QUE ESTA FUNCIONA E A DO NUO NAO FUNCIONOU
  Aquela desenhava cinco arranjos identicos: documentava o metodo e nao
  mostrava resultado. Esta e construida sobre um contraste que existe nos
  dados, entao a diferenca entre as linhas E a figura.

A COR CARREGA O ARGUMENTO
  A cor de cada gene vem da sua posicao no arranjo ANCESTRAL, nao da sua
  posicao na via. Assim a linha ancestral sai como um degrade da esquerda
  para a direita, e as linhas rearranjadas aparecem com o degrade embaralhado.
  Da para ver o rearranjo antes de ler qualquer rotulo.

SEM SETAS, DE PROPOSITO
  protein_map.tsv nao traz a fita, so a posicao. Desenhar setas apontando
  todas para o mesmo lado afirmaria uma orientacao que eu nao medi, entao uso
  caixas e a legenda diz que a fita nao esta representada.

O QUE E DESENHADO
  Para cada genero, o genoma representativo da particao dominante, escolhido
  entre eles pelo maior N50 em genes. Os genes do heme sao caixas coloridas e
  rotuladas; os genes entre eles, caixas cinza estreitas sem rotulo, para que
  o espacamento seja o real. Blocos em contigs diferentes ou separados por
  mais de GAP_MAX genes vem separados por //.

ENTRADAS
    08_genomica/protein_map.tsv, ko_hits.tsv.gz, genome_features.tsv
    10_arvore_final/ a arvore e final_tips.tsv

SAIDAS
    20_figuras/figura3_locus_heme.pdf
    20_figuras/.conferencia/figura3_locus_heme.png

COMO RODAR
    python3 figura3_locus_heme.py
"""

import os, sys, csv, gzip, glob
from collections import defaultdict, Counter

try:
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, Patch
except ImportError as e:
    sys.exit("Falta %s.  pip install matplotlib numpy" % e.name)

HEME = ["K02492", "K01698", "K01749", "K01719", "K01599", "K01772"]
CURTO = {"K02492": "hemA", "K01698": "hemB", "K01749": "hemC",
         "K01719": "hemD", "K01599": "hemE", "K01772": "hemH"}
ANCESTRAL = ["hemA", "hemC", "hemD", "hemB", "hemE", "hemH"]

# CONFIRA ESTE MAPA ANTES DE USAR O PDF.  Deduzi do numero de especies de cada
# genero e do que o manuscrito ja diz; nao e dado medido.  Um nome errado aqui
# vai direto para a figura.  Quem nao esta na lista fica com o codigo do GTDB,
# que e o certo para genero ainda sem nome.
NOMES = {
    "JAJYEA01": "Gimliplasma",     # 5 especies, todas de mina
    "JAKAAX01": "Gloiniplasma",    # 2 especies, todas de mina
    "JAJZYH01": "Baliniplasma",    # 1 especie, de mina
    "JAMCUS01": "Duriniplasma",    # 1 especie, fora do ramo de mina
    "JAKIWV01": "Elrondiplasma",   # 4 especies, solo e turfa
}

# cinzas na ordem ancestral: a linha ancestral sai como um degrade e a
# rearranjada quebra o degrade
NIVEIS = ["#1a1a1a", "#454545", "#6b6b6b", "#8f8f8f", "#b0b0b0", "#cfcfcf"]
GAP_MAX = 8
MIN_HEME = 5
LARGURA_POL = 7.2
BASE, MENOR, MENORZINHO = 9, 8, 7
VAO = 2.0          # unidades de gene entre blocos
JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")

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
        if all(os.path.isdir(os.path.join(c, a)) for a in ("08_genomica", "10_arvore_final")):
            return c
    sys.exit("Nao achei a pasta UBA184.")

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

def arq(*p):
    f = os.path.join(RAIZ, *p)
    if not os.path.exists(f):
        sys.exit("Falta o arquivo: %s" % f)
    return f

# --------------------------------------------------------------- entradas
print("\n== lendo as entradas")
with open(arq("10_arvore_final", "final_tips.tsv")) as fh:
    todas = list(csv.DictReader(fh, delimiter="\t"))
col_tip = next((c for c in ("tip", "tip_label", "label", "genome") if c in todas[0]), None)
SP_DE_PONTA = {r[col_tip]: r["gtdb_species"] for r in todas
               if r["gtdb_species"] != "outgroup"}
a, b = JUNTAR
SP_DE_PONTA = {k: (a if v == b else v) for k, v in SP_DE_PONTA.items()}
with open(arq("08_genomica", "genome_features.tsv")) as fh:
    gf = list(csv.DictReader(fh, delimiter="\t"))
genomas = defaultdict(list)
for r in gf:
    genomas[r["species"]].append(r["genome"])
if b in genomas:
    genomas[a] = sorted(set(genomas[a]) | set(genomas.pop(b)))
ESPECIES = sorted(set(SP_DE_PONTA.values()) & set(genomas))
ESP_DE = {g: s for s in ESPECIES for g in genomas[s]}
def genero(sp):
    t = sp.replace("s__", "").split()
    return t[0] if t else sp

pos_de, prot_nome = {}, defaultdict(set)
idx_contig = defaultdict(set)        # (genoma, contig) -> {indices}
genes_contig = defaultdict(Counter)
with open(arq("08_genomica", "protein_map.tsv")) as fh:
    for linha in fh:
        c = linha.rstrip("\n").split("\t")
        if len(c) < 2 or c[0].lower() in ("genome", "genoma", "accession"):
            continue
        g, p = c[0], c[1]
        if "_" not in p:
            continue
        contig, _, idx = p.rpartition("_")
        try:
            i = int(idx)
        except ValueError:
            continue
        pos_de[(g, p)] = (contig, i)
        prot_nome[p].add((g, p))
        idx_contig[(g, contig)].add(i)
        genes_contig[g][contig] += 1
print("   proteinas posicionadas: %d" % len(pos_de))

with gzip.open(arq("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    r0 = next(csv.reader(fh, delimiter="\t"))
C_PROT = "protein" if "protein" in r0 else next(
    (c for c in ("unique_id", "target", "query") if c in r0), None)
ko_prot = defaultdict(lambda: defaultdict(set))
with gzip.open(arq("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            if float(r.get("ratio", 1.0)) < 1.0:
                continue
        except (TypeError, ValueError):
            pass
        g = r.get("genome"); p = r[C_PROT]
        if g and (g, p) in pos_de:
            ko_prot[r["ko"]][g].add(p)
        else:
            for gg, pp in prot_nome.get(p, ()):
                if gg in ESP_DE:
                    ko_prot[r["ko"]][gg].add(pp)

# ---- ordem dos generos pela arvore
cand = []
for pad in ("*.treefile", "*.contree", "*.nwk", "*.tree", "*.newick"):
    cand += glob.glob(os.path.join(RAIZ, "10_arvore_final", pad))
ORDEM_GEN = []
if cand:
    ARV = sorted(cand, key=os.path.getsize)[-1]
    txt = open(ARV).read().strip().rstrip(";")
    pos = [0]
    def no():
        kids = []
        if txt[pos[0]] == "(":
            pos[0] += 1
            while True:
                kids.append(no())
                if txt[pos[0]] == ",":
                    pos[0] += 1
                else:
                    break
            pos[0] += 1
        i = pos[0]
        while pos[0] < len(txt) and txt[pos[0]] not in ",():":
            pos[0] += 1
        rot = txt[i:pos[0]].strip().strip("'\"")
        if pos[0] < len(txt) and txt[pos[0]] == ":":
            pos[0] += 1
            while pos[0] < len(txt) and (txt[pos[0]].isdigit() or txt[pos[0]] in ".eE-+"):
                pos[0] += 1
        return {"kids": kids, "nome": rot}
    T = no()
    def pp(n):
        if not n["kids"]:
            return [n["nome"]]
        o = []
        for k in n["kids"]:
            o += pp(k)
        return o
    for t in pp(T):
        sp = SP_DE_PONTA.get(t)
        if sp:
            ge = genero(sp)
            if ge not in ORDEM_GEN:
                ORDEM_GEN.append(ge)
    print("   ordem dos generos pela arvore: %s" % ", ".join(ORDEM_GEN))
else:
    print("   aviso: arvore nao encontrada; ordenando por nome")

# --------------------------------------------------------------- blocos
def blocos_de(g):
    por = defaultdict(list)
    for ko in HEME:
        for p in ko_prot.get(ko, {}).get(g, ()):
            c, i = pos_de[(g, p)]
            por[c].append((i, ko))
    bl = []
    for c, lst in por.items():
        lst.sort()
        ini = 0
        for j in range(1, len(lst) + 1):
            if j == len(lst) or lst[j][0] - lst[j - 1][0] > GAP_MAX:
                bl.append((c, lst[ini:j])); ini = j
    bl.sort(key=lambda x: -len(set(k for _, k in x[1])))
    return bl

def assinatura(bl):
    ps = []
    for c, lst in bl:
        ks = sorted(set(CURTO[k] for _, k in lst))
        ps.append(",".join(ks))
    return " | ".join(sorted(ps))

def n50(g):
    tam = sorted(genes_contig[g].values(), reverse=True)
    tot = sum(tam); acc = 0
    for t in tam:
        acc += t
        if acc >= tot / 2:
            return t
    return 0

print("\n== escolhendo um representante por genero")
porgen = defaultdict(list)
for g in sorted(ESP_DE):
    bl = blocos_de(g)
    nk = len(set(k for _, lst in bl for _, k in lst))
    if nk >= MIN_HEME:
        porgen[genero(ESP_DE[g])].append((g, bl, assinatura(bl)))
linhas_fig = []
for ge in (ORDEM_GEN or sorted(porgen)):
    if ge not in porgen:
        continue
    sel = porgen[ge]
    dom, nd = Counter(s for _, _, s in sel).most_common(1)[0]
    cands = [(g, bl) for g, bl, s in sel if s == dom]
    rep, bl = max(cands, key=lambda x: n50(x[0]))
    print("   %-16s %3d genomas, %2d com a particao dominante -> %s (n50 %d)"
          % (ge, len(sel), nd, rep, n50(rep)))
    print("        %s" % dom)
    linhas_fig.append(dict(gen=ge, rep=rep, bl=bl, nd=nd, nt=len(sel)))
if not linhas_fig:
    sys.exit("Nenhum genero com %d ou mais genes do heme." % MIN_HEME)

# --------------------------------------------------------------- desenho
plt.rcParams.update({
    "font.size": BASE, "axes.labelsize": BASE, "xtick.labelsize": MENORZINHO,
    "ytick.labelsize": MENORZINHO, "legend.fontsize": MENOR,
    "savefig.dpi": 600, "savefig.bbox": "tight", "pdf.fonttype": 42,
    "ps.fonttype": 42, "font.family": "DejaVu Sans",
    "mathtext.fontset": "dejavusans",
})
COR = dict(zip(ANCESTRAL, NIVEIS))

def monta(bl, g):
    """Orienta cada bloco contra a ordem ancestral e ordena os blocos pela
    posicao ancestral do seu primeiro gene.

    Sem isso a figura mente: um contig montado no sentido inverso desenha o
    arranjo ancestral de tras para frente, e o leitor ve um rearranjo que nao
    existe.  O sentido do contig e arbitrario, a ordem relativa dos genes nao.
    """
    prep = []
    for c, lst in bl:
        anc = [ANCESTRAL.index(CURTO[k]) for _, k in lst]
        flip = False
        if len(lst) > 1 and len(set(anc)) > 1:
            r = float(np.corrcoef(range(len(lst)), anc)[0, 1])
            flip = (r == r and r < 0)
        prep.append((c, lst, flip, min(anc) if anc else 99))
    prep.sort(key=lambda p: p[3])
    pecas, x = [], 0.0
    for si, (c, lst, flip, _) in enumerate(prep):
        if si:
            pecas.append(("vao", x, VAO)); x += VAO
        i0, i1 = lst[0][0], lst[-1][0]
        onde = {i: CURTO[k] for i, k in lst}
        rng = range(i1, i0 - 1, -1) if flip else range(i0, i1 + 1)
        for i in rng:
            if i in onde:
                pecas.append(("gene", x, onde[i])); x += 1.0
            elif i in idx_contig[(g, c)]:
                pecas.append(("outro", x, None)); x += 1.0
    return pecas, x

montadas = [(d, ) + monta(d["bl"], d["rep"]) for d in linhas_fig]
largura_max = max(w for _, _, w in montadas)
n = len(montadas)
alt = 0.46 * n + 1.15
fig, ax = plt.subplots(figsize=(LARGURA_POL, alt), layout="constrained")

# Shows: Gene arrangement of the heme locus, one row per genus in tree order,
# boxes are genes along the chromosome. The ancestral order hemA-hemC-hemD-
# hemB-hemE-hemH is kept by Lutacidiplasma and three other genera; three
# genera carry hemA next to hemB instead.
# Methods:
# 1. Genes placed on contigs by their Prodigal index; genes on one contig no
#    more than eight positions apart form one block.
# 2. For each genus, the commonest partition of the six genes across blocks,
#    drawn from the genome with the largest gene-N50 among those sharing it.
# 3. Coloured boxes are the six heme genes, grey boxes the genes lying between
#    them, so the spacing shown is the real one.
# 4. Colour runs along the ancestral order, so a rearranged row breaks the
#    gradient.
# 5. Strand is not shown: the protein table records position but not
#    orientation.
# 6. The count at the right is the genomes sharing the drawn partition out of
#    those carrying at least five of the six genes.

for yi, (d, pecas, larg) in enumerate(montadas):
    y = n - 1 - yi
    for tipo, x0, val in pecas:
        if tipo == "vao":
            ax.plot([x0 + val / 2], [y], marker=r"$/\!/$", ms=7,
                    color="#8a8a8a", clip_on=False)
            continue
        if tipo == "outro":
            ax.add_patch(Rectangle((x0 + 0.12, y - 0.13), 0.76, 0.26,
                                   facecolor="white", edgecolor="#9a9a9a",
                                   lw=0.5, zorder=2))
            continue
        ax.add_patch(Rectangle((x0 + 0.06, y - 0.25), 0.88, 0.50,
                               facecolor=COR[val], edgecolor="#2a2a2a",
                               lw=0.6, zorder=3))
        ax.text(x0 + 0.5, y, val, ha="center", va="center", fontsize=MENORZINHO,
                color="white" if ANCESTRAL.index(val) < 3 else "#1a1a1a",
                zorder=4)
    ax.text(largura_max + 1.0, y, "%d/%d" % (d["nd"], d["nt"]), ha="left",
            va="center", fontsize=MENORZINHO, color="#5a5a5a")

ax.set_xlim(-0.5, largura_max + 2.6)
ax.set_ylim(-0.7, n - 0.3)
def rotulo(ge):
    nome = NOMES.get(ge)
    if nome:
        return r"$\mathit{%s}$" % nome
    if ge == "Lutacidiplasma":
        return r"$\mathit{Lutacidiplasma}$"
    return ge          # genero ainda sem nome: codigo do GTDB, em redondo
ax.set_yticks(range(n))
ax.set_yticklabels([rotulo(d["gen"]) for d, _, _ in montadas][::-1],
                   fontsize=MENOR)
ax.set_xticks([]); ax.tick_params(axis="y", length=0)
for s in ax.spines.values():
    s.set_visible(False)

chaves = [Patch(facecolor=COR[g], edgecolor="#2a2a2a", lw=0.6, label=g)
          for g in ANCESTRAL]
chaves.append(Patch(facecolor="white", edgecolor="#9a9a9a", lw=0.5,
                    label="other genes"))
fig.legend(handles=chaves, loc="outside lower center", ncols=7, frameon=False,
           fontsize=MENORZINHO, handlelength=1.1, handleheight=0.9,
           handletextpad=0.35, columnspacing=1.1, borderaxespad=0.2)

pdf = os.path.join(SAIDA, "figura3_locus_heme.pdf")
png = os.path.join(SAIDA, ".conferencia", "figura3_locus_heme.png")
fig.savefig(pdf); fig.savefig(png, dpi=300)
print("\nentregavel: %s" % pdf)
print("copia para conferir: %s" % png)

fig.canvas.draw()          # sem isto as posicoes dos rotulos de eixo saem
                           # erradas e a checagem acusa sobreposicao que nao
                           # existe; foi o que aconteceu na primeira versao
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
col = [(cx[i][0].get_text()[:18], cx[j][0].get_text()[:18])
       for i in range(len(cx)) for j in range(i + 1, len(cx))
       if cx[i][1].overlaps(cx[j][1])]
# a figura salva com %.2f pol sera impressa com LARGURA_POL, entao o texto
# cresce por LARGURA_POL/larg.  Na primeira versao eu inverti esta razao e o
# script acusou 6,9 pt onde o real era 7,07.
fator = LARGURA_POL / larg if larg else 1.0
peq = [(t.get_text()[:18], round(t.get_fontsize() * fator, 1))
       for t in textos if t.get_fontsize() * fator < 7 - 1e-6]
print("textos sobrepostos: %d %s" % (len(col), col[:6] if col else ""))
print("textos sob 7 pt:    %d %s" % (len(peq), peq[:6] if peq else ""))
print("\nTERMINOU")
