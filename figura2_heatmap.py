#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
figura2_heatmap.py  -  Figura 2 do artigo

Presenca dos 21 genes robustos em cada uma das 80 especies, as especies
ordenadas por hábitat. O que se ve e o bloco: as especies de mina tem a via do
heme e as demais nao, e da para ver quais especies fogem do bloco.

POR QUE HEATMAP E NAO BARRA
  Prevalencia por grupo e uma media, e media esconde quais especies tem o gene.
  As versoes anteriores, com quatro grupos e depois com dois, mostravam a mesma
  media de formas diferentes. O heatmap mostra cada especie, e com ela a
  heterogeneidade dentro de cada habitat, que e o que decide se o padrao e um
  bloco limpo ou um punhado de excecoes.

TRES ESTADOS, NAO DOIS
  Razao entre a pontuacao do melhor acerto e o limiar do KO: presente >= 1,
  duvida de 0,5 a 1, ausente abaixo de 0,5. A especie fica com o estado da
  maioria dos seus genomas; empate conta como duvida. A duvida e um estado
  proprio na figura porque e ela que carrega metade dos resultados deste
  artigo: o fosfato e a Nuo vivem nessa faixa.

AS DUAS FAIXAS DE CIMA
  habitat, em blocos contiguos, e se a especie e ou nao do genero mais rico
  (Lutacidiplasma). A segunda existe porque Lutacidiplasma e o unico genero em
  que o habitat varia: dentro de cada bloco de habitat da para comparar as
  Lutacidiplasma com as demais, que e o contraste em que o habitat muda sem o
  genero mudar.

AS LINHAS VERTICAIS
  Grossas separam habitat; finas separam genero dentro de cada habitat. As
  finas respondem a pergunta que o revisor faz olhando o mosaico do solo: as
  especies de solo que tem a via do heme sao de um genero so, ou estao
  espalhadas?

SEM TEXTO SOBRE OS DADOS
  Nada escrito dentro das celulas; a chave de cores fica embaixo e o resto vai
  na legenda do manuscrito.

ENTRADAS
    14_juncao/verificacao_limiar_80.tsv     de onde saem os 21 genes
    09_limiar/scores.tsv                    razoes da re-busca sem limiar
    08_genomica/ko_hits.tsv.gz, ko_names.tsv, genome_features.tsv
    10_arvore_final/final_tips.tsv

SAIDAS
    20_figuras/figura2_heatmap.pdf                o entregavel, vetorial
    20_figuras/.conferencia/figura2_heatmap.png   copia de trabalho

COMO RODAR
    python3 figura2_heatmap.py
"""

import os, sys, csv, gzip, re
from collections import defaultdict, Counter

try:
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Patch, Rectangle
except ImportError as e:
    sys.exit("Falta %s.  pip install matplotlib numpy" % e.name)

JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
LARGURA_POL = 7.2
BASE, MENOR, MENORZINHO = 9, 8, 7
RAZAO_SIM, RAZAO_DUV = 1.00, 0.50
ALT_LINHA = 0.145          # polegadas por linha de gene
NOME_GENERO_MAIOR = "Lutacidiplasma"

CORES = ["#f4f4f4", "#b9b9b9", "#1f1f1f"]      # ausente, duvida, presente
ESTADOS = ["absent", "uncertain", "present"]

SISTEMA = [
 ("Heme biosynthesis", ["K02492", "K01698", "K01749", "K01719", "K01599", "K01772"]),
 ("Arsenic transport", ["K03325"]),
 ("Phosphate uptake", ["K08176"]),
 ("Sulfur oxidation", ["K28385", "K28387"]),
 ("Oxidative stress", ["K03782", "K13993"]),
 ("Energy conservation", ["K01535", "K12140"]),
]
CURTO = {
 "K02492": "glutamyl-tRNA reductase", "K01698": "porphobilinogen synthase",
 "K01749": "hydroxymethylbilane synthase", "K01719": "uroporphyrinogen-III synthase",
 "K01599": "uroporphyrinogen decarboxylase", "K01772": "ferrochelatase",
 "K03325": "arsenite transporter Acr3", "K08176": "phosphate transporter, MFS",
 "K28385": "sHdr-like subunit", "K28387": "sHdr-like subunit",
 "K03782": "catalase-peroxidase KatG", "K13993": "HSP20 family protein",
 "K01535": "H+-transporting ATPase", "K12140": "hydrogenase-4 component E",
 "K00389": "inner membrane protein YidH", "K04113": "benzoyl-CoA reductase subunit B",
 "K15777": "4,5-DOPA dioxygenase", "K24217": "L-amino acid N-acyltransferase",
 "K09780": "uncharacterized protein", "K07006": "uncharacterized protein",
 "K07220": "uncharacterized protein",
}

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
        if all(os.path.isdir(os.path.join(c, a)) for a in ("08_genomica", "14_juncao")):
            return c
    sys.exit("Nao achei a pasta UBA184 com 08_genomica e 14_juncao dentro.")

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
    tips = [r for r in csv.DictReader(fh, delimiter="\t") if r["gtdb_species"] != "outgroup"]
AMB = {r["gtdb_species"]: r["main_environment"] for r in tips}
with open(arq("08_genomica", "genome_features.tsv")) as fh:
    gfeat = list(csv.DictReader(fh, delimiter="\t"))
genomas = defaultdict(list)
for r in gfeat:
    genomas[r["species"]].append(r["genome"])
a, b = JUNTAR
if b in genomas:
    genomas[a] = sorted(set(genomas[a]) | set(genomas.pop(b)))
    AMB.pop(b, None)
ESPECIES = [s for s in AMB if s in genomas]
print("   especies: %d" % len(ESPECIES))

razao = defaultdict(float)
with gzip.open(arq("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            v = float(r["ratio"])
        except (TypeError, ValueError):
            v = 1.0
        k = (r["ko"], r["genome"])
        if v > razao[k]:
            razao[k] = v
sc = os.path.join(RAIZ, "09_limiar", "scores.tsv")
if os.path.exists(sc):
    with open(sc) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                v = float(r["ratio"])
            except (TypeError, ValueError):
                continue
            k = (r["ko"], r["genome"])
            if v > razao[k]:
                razao[k] = v
else:
    print("   aviso: 09_limiar/scores.tsv nao encontrado; a chamada fica a bruta")

ROBUSTOS = []
with open(arq("14_juncao", "verificacao_limiar_80.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if (r.get("resiste_nas_duas") or "").strip() == "True":
            ROBUSTOS.append(r["ko"])
print("   genes robustos: %d" % len(ROBUSTOS))
if not ROBUSTOS:
    sys.exit("Nenhum gene marcado como resistente em verificacao_limiar_80.tsv.")

def estado(ko, sp):
    c = Counter()
    for g in genomas[sp]:
        v = razao.get((ko, g), 0.0)
        c["sim" if v >= RAZAO_SIM else ("duv" if v >= RAZAO_DUV else "nao")] += 1
    m = max(c.values()); venc = [k for k, x in c.items() if x == m]
    k = venc[0] if len(venc) == 1 else "duv"
    return {"nao": 0, "duv": 1, "sim": 2}[k]

# --------------------------------------------------------- grupos de habitat
rotulos = sorted(set(AMB[s] for s in ESPECIES))
def classe(r):
    rl = r.lower()
    if "mine" in rl or "acid" in rl or "tailing" in rl: return 0
    if rl.strip() == "soil": return 1
    if "peat" in rl or "bog" in rl or "fen" in rl: return 2
    return 3
GRUPOS = ["mine", "soil", "peat", "other"]
print("\n== habitat")
for r in rotulos:
    print("   %-28s -> %s" % (r, GRUPOS[classe(r)]))
grupo_de = {s: classe(AMB[s]) for s in ESPECIES}
n_grupo = Counter(grupo_de.values())
print("   contagem: " + ", ".join("%s %d" % (GRUPOS[i], n_grupo.get(i, 0)) for i in range(4)))
if n_grupo.get(0, 0) == 0:
    sys.exit("Nenhuma especie caiu no grupo de mina; confira os rotulos acima.")

def genero(sp):
    t = sp.replace("s__", "").split()
    return t[0] if t else sp
cont_gen = Counter(genero(s) for s in ESPECIES)
GEN_MAIOR = cont_gen.most_common(1)[0][0]
print("\n   genero mais rico: %s com %d especies  -> rotulado %s na figura"
      % (GEN_MAIOR, cont_gen[GEN_MAIOR], NOME_GENERO_MAIOR))

# o genero maior vai por ultimo dentro de cada bloco de habitat, para a faixa
# sair contigua em cada bloco
ordem = sorted(ESPECIES, key=lambda s: (grupo_de[s], genero(s) == GEN_MAIOR,
                                        genero(s), s))

# --------------------------------------------------------- matriz
usados, blocos = set(), []
dif = {}
sp_mina = [s for s in ESPECIES if grupo_de[s] == 0]
sp_resto = [s for s in ESPECIES if grupo_de[s] != 0]
est = {ko: {s: estado(ko, s) for s in ESPECIES} for ko in ROBUSTOS}
for ko in ROBUSTOS:
    pm = sum(1 for s in sp_mina if est[ko][s] == 2) / len(sp_mina)
    pr = sum(1 for s in sp_resto if est[ko][s] == 2) / len(sp_resto)
    dif[ko] = pm - pr
for nome, kos in SISTEMA:
    sel = sorted([k for k in kos if k in est and dif[k] > 0], key=lambda k: -dif[k])
    if sel:
        blocos.append((nome, sel)); usados |= set(sel)
outros = sorted([k for k in ROBUSTOS if k not in usados and dif[k] > 0],
                key=lambda k: -dif[k])
if outros:
    blocos.append(("Other, uncharacterized", outros)); usados |= set(outros)
menos = sorted([k for k in ROBUSTOS if k not in usados], key=lambda k: dif[k])
if menos:
    blocos.append(("Depleted in mine species", menos))
print("   blocos: %s" % ", ".join("%s %d" % (n, len(k)) for n, k in blocos))

linhas, rot_gene, cab = [], [], []
for nome, kos in blocos:
    if linhas:
        cab.append((len(linhas), nome)); linhas.append(None); rot_gene.append("")
    else:
        cab.append((0, nome))
    for ko in kos:
        linhas.append([est[ko][s] for s in ordem])
        rot_gene.append("%s  %s" % (ko, CURTO.get(ko, "")))
# o primeiro cabecalho precisa de uma linha em branco acima dele
linhas.insert(0, None); rot_gene.insert(0, "")
cab = [(y + 1 if y else 0, n) for y, n in cab]

M = np.ma.masked_invalid(np.array(
    [[np.nan] * len(ordem) if l is None else l for l in linhas], dtype=float))
nlin = M.shape[0]

# --------------------------------------------------------------- desenho
plt.rcParams.update({
    "font.size": BASE, "axes.labelsize": BASE, "xtick.labelsize": MENORZINHO,
    "ytick.labelsize": MENORZINHO, "legend.fontsize": MENOR,
    "axes.linewidth": 0.5, "savefig.dpi": 600, "savefig.bbox": "tight",
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans",
    "mathtext.fontset": "dejavusans",
})
alt = ALT_LINHA * nlin + 0.95
fig = plt.figure(figsize=(LARGURA_POL, alt), layout="constrained")
gs = fig.add_gridspec(3, 1, height_ratios=[0.8, 0.8, nlin], hspace=0.04)
axh = fig.add_subplot(gs[0]); axl = fig.add_subplot(gs[1]); ax = fig.add_subplot(gs[2])

cmap = ListedColormap(CORES); cmap.set_bad(alpha=0.0)
ax.imshow(M, cmap=cmap, norm=BoundaryNorm([-0.5, 0.5, 1.5, 2.5], 3),
          aspect="auto", interpolation="nearest")

# Shows: Heatmap, 21 genes down, 80 species across ordered by habitat, cells
# absent / uncertain / present. Mine species carry the haem pathway and the
# other habitats mostly do not.
# Methods:
# 1. Presence from the threshold-free re-search: score over the KO threshold,
#    present at 1.0 or more, uncertain from 0.5 to 1.0, absent below 0.5.
# 2. A species takes the state of the majority of its genomes; a tie counts as
#    uncertain.
# 3. Genes are the 21 that keep a false discovery rate under 5% whether
#    uncertain calls count as present or as missing.
# 4. Species are ordered by habitat, and within each habitat by genus, with the
#    most species-rich genus last so its strip is contiguous.
# 5. Genes are grouped by the system they belong to and sorted within a group
#    by the mine-minus-rest difference in prevalence.

lim = []
for i in range(1, 4):
    n = n_grupo.get(i - 1, 0)
    lim.append((lim[-1] if lim else 0) + n)
# fronteiras de genero: finas, e so no mapa e na faixa do genero, para nao
# picotar a faixa de habitat, que e um bloco so por grupo
lim_gen = [j for j in range(1, len(ordem))
           if genero(ordem[j]) != genero(ordem[j - 1]) and j not in lim]
for x in lim_gen:
    for a_ in (ax, axl):
        a_.axvline(x - 0.5, color="white", lw=0.45, zorder=4)
print("   fronteiras de genero dentro dos blocos: %d" % len(lim_gen))
for x in lim:
    for a_ in (ax, axh, axl):
        a_.axvline(x - 0.5, color="white", lw=1.6, zorder=5)
ax.set_yticks([i for i, r in enumerate(rot_gene) if r])
ax.set_yticklabels([r for r in rot_gene if r], fontsize=MENORZINHO)
ax.set_xticks([]); ax.tick_params(axis="y", length=0)
for s in ax.spines.values():
    s.set_visible(False)
for y, nome in cab:
    ax.text(-0.3, y, nome, ha="left", va="center", fontsize=MENOR,
            fontweight="bold", zorder=6)

# faixa de habitat
cinza = ["#2f2f2f", "#9e9e9e", "#cfcfcf", "#e2e2e2"]
hach = ["", "///", "...", "\\\\\\"]
ini = 0
for i in range(4):
    n = n_grupo.get(i, 0)
    if not n:
        continue
    axh.add_patch(Rectangle((ini - 0.5, 0), n, 1, facecolor=cinza[i],
                            edgecolor="#3a3a3a", lw=0.5, hatch=hach[i] or None))
    axh.text(ini - 0.5 + n / 2, 1.5, "%s (%d)" % (GRUPOS[i], n), ha="center",
             va="bottom", fontsize=MENORZINHO, clip_on=False)
    ini += n
axh.set_xlim(-0.5, len(ordem) - 0.5); axh.set_ylim(0, 1)
axh.set_ylabel("habitat", rotation=0, ha="right", va="center", fontsize=MENORZINHO)

# faixa do genero mais rico
for j, s in enumerate(ordem):
    if genero(s) == GEN_MAIOR:
        axl.add_patch(Rectangle((j - 0.5, 0), 1, 1, facecolor="#1f1f1f", lw=0))
axl.set_xlim(-0.5, len(ordem) - 0.5); axl.set_ylim(0, 1)
axl.set_ylabel(NOME_GENERO_MAIOR, rotation=0, ha="right", va="center",
               fontsize=MENORZINHO, style="italic")
for a_ in (axh, axl):
    a_.set_xticks([]); a_.set_yticks([])
    for s in a_.spines.values():
        s.set_visible(False)

chaves = [Patch(facecolor=CORES[2], edgecolor="#9a9a9a", lw=0.4, label="present"),
          Patch(facecolor=CORES[1], edgecolor="#9a9a9a", lw=0.4, label="uncertain"),
          Patch(facecolor=CORES[0], edgecolor="#9a9a9a", lw=0.4, label="absent")]
fig.legend(handles=chaves, loc="outside lower center", ncols=3, frameon=False,
           fontsize=MENOR, handlelength=1.1, handleheight=1.0,
           handletextpad=0.4, columnspacing=1.6, borderaxespad=0.2)

pdf = os.path.join(SAIDA, "figura2_heatmap.pdf")
png = os.path.join(SAIDA, ".conferencia", "figura2_heatmap.png")
fig.savefig(pdf); fig.savefig(png, dpi=300)
print("\nentregavel: %s" % pdf)
print("copia para conferir: %s" % png)

print("\n   gene      mina       resto      diferenca")
for nome, kos in blocos:
    print("   -- %s" % nome)
    for ko in kos:
        km = sum(1 for s in sp_mina if est[ko][s] == 2)
        dm = sum(1 for s in sp_mina if est[ko][s] == 1)
        kr = sum(1 for s in sp_resto if est[ko][s] == 2)
        dr = sum(1 for s in sp_resto if est[ko][s] == 1)
        print("   %-8s %2d+%2d?/%2d  %2d+%2d?/%2d  %+6.2f  %s"
              % (ko, km, dm, len(sp_mina), kr, dr, len(sp_resto), dif[ko],
                 CURTO.get(ko, "")[:26]))

ren = fig.canvas.get_renderer()
try:
    larg = fig.get_tightbbox(ren).width
except Exception:
    larg = fig.get_size_inches()[0]
print("\nlargura salva: %.2f pol (alvo %.2f)" % (larg, LARGURA_POL))
print("celula: %.2f mm de largura" % (larg * 25.4 * 0.62 / len(ordem)))
textos = [t for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip()]
cx = []
for t in textos:
    try:
        cx.append((t, t.get_window_extent(ren)))
    except Exception:
        pass
col = [(cx[i][0].get_text()[:22], cx[j][0].get_text()[:22])
       for i in range(len(cx)) for j in range(i + 1, len(cx)) if cx[i][1].overlaps(cx[j][1])]
fator = larg / fig.get_size_inches()[0]
peq = [(t.get_text()[:22], round(t.get_fontsize() * fator, 1))
       for t in textos if t.get_fontsize() * fator < 7 - 1e-6]
print("textos sobrepostos: %d %s" % (len(col), col[:5] if col else ""))
print("textos sob 7 pt:    %d %s" % (len(peq), peq[:5] if peq else ""))
print("\nTERMINOU")
