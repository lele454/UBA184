#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
particao_heme_uba184.py  -  o locus do heme se partiu, ou o contig quebrou?

Em Gimliplasma os seis genes estao sempre em tres contigs, no maximo tres no
mesmo, em 36 de 40 genomas. Em Lutacidiplasma os seis ficam juntos. Falta
decidir entre duas explicacoes.

O TESTE QUE DECIDE: A BORDA
  Se um sub-bloco termina na PONTA de um contig, a montagem pode ter cortado
  ali e nao se pode concluir nada. Se ele termina no MEIO de um contig, com
  dezenas de outros genes depois, entao aquele e o fim do agrupamento de
  verdade: o gene seguinte existe, foi sequenciado, e nao e do heme.

  Essa e a unica pergunta que separa biologia de montagem, e ela se responde
  gene a gene. Nada mais no resultado anterior separa as duas: um corte de
  contig tambem produz sub-blocos contiguos na ordem ancestral, entao olhar
  se os grupos sao intervalos da ordem nao serve de teste.

A CONSISTENCIA DA PARTICAO
  Quebra de montagem e aleatoria: daria 6/0 num genoma, 5/1 noutro, 4/2
  noutro. A mesma particao repetida em dezenas de genomas de qualidades
  diferentes nao sai disso. O script conta quantas particoes distintas
  existem por genero e o quanto a mais comum domina.

SAIDAS
    25_particao/

COMO RODAR
    python3 particao_heme_uba184.py
"""

import os, sys, csv, gzip
from collections import defaultdict, Counter

HEME = ["K02492", "K01698", "K01749", "K01719", "K01599", "K01772"]
CURTO = {"K02492": "hemA", "K01698": "hemB", "K01749": "hemC",
         "K01719": "hemD", "K01599": "hemE", "K01772": "hemH"}
GAP_MAX = 8
MARGEM = 5          # genes de folga para a borda contar como interna
MIN_HEME = 5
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
SAIDA = os.path.join(RAIZ, "25_particao")
try:
    os.makedirs(SAIDA, exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "25_particao")
    os.makedirs(SAIDA, exist_ok=True)
    print("   aviso: gravando fora do projeto")
print("saida:", SAIDA)

def arq(*p):
    f = os.path.join(RAIZ, *p)
    if not os.path.exists(f):
        sys.exit("Falta o arquivo: %s" % f)
    return f

def escreve(nome, cabec, linhas):
    with open(os.path.join(SAIDA, nome), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cabec)
        for l in linhas:
            w.writerow(l)
    print("   escrito: %s  (%d linhas)" % (nome, len(linhas)))

# --------------------------------------------------------------- entradas
print("\n== lendo as entradas")
with open(arq("10_arvore_final", "final_tips.tsv")) as fh:
    tips = [r for r in csv.DictReader(fh, delimiter="\t") if r["gtdb_species"] != "outgroup"]
AMB = {r["gtdb_species"]: r["main_environment"] for r in tips}
with open(arq("08_genomica", "genome_features.tsv")) as fh:
    gf = list(csv.DictReader(fh, delimiter="\t"))
genomas = defaultdict(list)
for r in gf:
    genomas[r["species"]].append(r["genome"])
a, b = JUNTAR
if b in genomas:
    genomas[a] = sorted(set(genomas[a]) | set(genomas.pop(b)))
    AMB.pop(b, None)
ESPECIES = sorted(s for s in AMB if s in genomas)
ESP_DE = {g: s for s in ESPECIES for g in genomas[s]}
TODOS_GEN = sorted(ESP_DE)
def classe(r):
    rl = (r or "").lower()
    if "mine" in rl or "acid" in rl or "tailing" in rl: return "mine"
    if rl.strip() == "soil": return "soil"
    if "peat" in rl or "bog" in rl or "fen" in rl: return "peat"
    return "other"
GRUPO = {s: classe(AMB[s]) for s in ESPECIES}
def genero(sp):
    t = sp.replace("s__", "").split()
    return t[0] if t else sp

pos_de, prot_nome = {}, defaultdict(set)
lim = defaultdict(lambda: [10**9, -1])   # (genoma, contig) -> [min, max]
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
        l = lim[(g, contig)]
        if i < l[0]: l[0] = i
        if i > l[1]: l[1] = i
print("   proteinas posicionadas: %d   contigs: %d" % (len(pos_de), len(lim)))

with gzip.open(arq("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    r0 = next(csv.reader(fh, delimiter="\t"))
C_PROT = "protein" if "protein" in r0 else next(
    (c for c in ("unique_id", "target", "query") if c in r0), None)
if not C_PROT:
    sys.exit("Nao achei a coluna da proteina.  Colunas: %s" % ", ".join(r0))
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

# --------------------------------------------------------------- particao
def grupos_do_genoma(g):
    """lista de sub-blocos: (contig, [(idx, ko)...]) ja ordenados"""
    por = defaultdict(list)
    for ko in HEME:
        for p in ko_prot.get(ko, {}).get(g, ()):
            c, i = pos_de[(g, p)]
            por[c].append((i, ko))
    blocos = []
    for c, lst in por.items():
        lst.sort()
        ini = 0
        for j in range(1, len(lst) + 1):
            if j == len(lst) or lst[j][0] - lst[j - 1][0] > GAP_MAX:
                blocos.append((c, lst[ini:j]))
                ini = j
    return blocos

def assinatura(blocos):
    partes = []
    for c, lst in blocos:
        kos = []
        for _, ko in lst:
            if CURTO[ko] not in kos:
                kos.append(CURTO[ko])
        partes.append(",".join(sorted(kos)))
    return " | ".join(sorted(partes))

print("\n== medindo")
dados, linhas = {}, []
for g in TODOS_GEN:
    bl = grupos_do_genoma(g)
    nk = len(set(ko for _, lst in bl for _, ko in lst))
    if nk < MIN_HEME:
        continue
    bordas = []   # (interna_esq, interna_dir, folga_esq, folga_dir)
    for c, lst in bl:
        lo, hi = lim[(g, c)]
        fe = lst[0][0] - lo
        fd = hi - lst[-1][0]
        bordas.append((fe >= MARGEM, fd >= MARGEM, fe, fd))
    # um genoma so conta como PARTIDO se nenhum bloco sozinho contem todos os
    # genes presentes.  Uma copia extra de um gene noutro lugar faz um segundo
    # bloco sem que o locus tenha se partido, e contar isso como particao foi
    # o erro da primeira versao.
    maior = max((len(set(ko for _, ko in lst)) for _, lst in bl), default=0)
    dados[g] = dict(sp=ESP_DE[g], gen=genero(ESP_DE[g]), gr=GRUPO[ESP_DE[g]],
                    nk=nk, nb=len(bl), sig=assinatura(bl), bordas=bordas,
                    maior=maior, inteiro=(maior == nk), bl=bl)
    for (c, lst), bo in zip(bl, bordas):
        kos = []
        for _, ko in lst:
            if CURTO[ko] not in kos:
                kos.append(CURTO[ko])
        linhas.append([g, ESP_DE[g], genero(ESP_DE[g]), GRUPO[ESP_DE[g]], c,
                       " ".join(kos), len(kos), lst[-1][0] - lst[0][0],
                       bo[2], bo[3], "sim" if bo[0] else "nao",
                       "sim" if bo[1] else "nao"])
escreve("sub_blocos.tsv",
        ["genoma", "especie", "genero", "grupo", "contig", "genes", "n_genes",
         "span", "folga_esq", "folga_dir", "borda_esq_interna",
         "borda_dir_interna"], linhas)
print("   genomas com >= %d genes do heme: %d" % (MIN_HEME, len(dados)))

# ============================================== 1. consistencia
print("\n" + "=" * 70)
print("1. A MESMA PARTICAO SE REPETE?")
print("=" * 70)
linhas = []
for ge in sorted(set(d["gen"] for d in dados.values())):
    sel = [d for d in dados.values() if d["gen"] == ge]
    c = Counter(d["sig"] for d in sel)
    dom, nd = c.most_common(1)[0]
    int_ = sum(1 for d in sel if d["inteiro"])
    print("\n   %s  (%d genomas, %d particoes distintas)" % (ge, len(sel), len(c)))
    print("      com TODOS os genes presentes num bloco so: %d (%.0f%%)"
          % (int_, 100 * int_ / len(sel)))
    for s, k in c.most_common(4):
        print("      %3d (%3.0f%%)  %s" % (k, 100 * k / len(sel), s))
    linhas.append([ge, len(sel), int_, len(c), nd,
                   "%.0f" % (100 * nd / len(sel)), dom])
escreve("particoes.tsv",
        ["genero", "n_genomas", "n_inteiros", "n_particoes", "n_dominante",
         "pct_dominante", "particao_dominante"], linhas)

# ============================================== 2. as bordas
print("\n" + "=" * 70)
print("2. AS BORDAS DOS SUB-BLOCOS SAO PONTA DE CONTIG OU MEIO?")
print("=" * 70)
print("   interna = pelo menos %d genes de folga ate a ponta do contig\n" % MARGEM)
print("   %-16s %5s %7s %9s %9s %9s"
      % ("genero", "gen", "bordas", "internas", "de ponta", "% interna"))
linhas = []
for ge in sorted(set(d["gen"] for d in dados.values())):
    sel = [d for d in dados.values() if d["gen"] == ge]
    tot = inter = 0
    for d in sel:
        for be, bd, _, _ in d["bordas"]:
            tot += 2; inter += int(be) + int(bd)
    print("   %-16s %5d %7d %9d %9d %8.0f%%"
          % (ge[:16], len(sel), tot, inter, tot - inter,
             100 * inter / tot if tot else 0))
    linhas.append([ge, len(sel), tot, inter, tot - inter,
                   "%.0f" % (100 * inter / tot) if tot else ""])
escreve("bordas.tsv",
        ["genero", "n_genomas", "n_bordas", "internas", "de_ponta", "pct_interna"],
        linhas)

# ============================================== 3. os genomas partidos
print("\n" + "=" * 70)
print("3. GENOMAS COM O LOCUS PARTIDO: AS DUAS BORDAS DO CORTE SAO INTERNAS?")
print("=" * 70)
print("   um corte com as duas bordas internas nao pode ser quebra de contig\n")
linhas = []
print("   %-16s %6s %10s %10s %10s"
      % ("genero", "gen", "partidos", "corte int.", "% dos part."))
for ge in sorted(set(d["gen"] for d in dados.values())):
    sel = [d for d in dados.values() if d["gen"] == ge and not d["inteiro"]]
    if not sel:
        continue
    bons = 0
    for d in sel:
        # um corte e "interno dos dois lados" se existem dois sub-blocos cujas
        # bordas voltadas uma para a outra estao as duas no meio de seus contigs
        if sum(int(be) + int(bd) for be, bd, _, _ in d["bordas"]) >= 2 * d["nb"] - 1:
            bons += 1
    print("   %-16s %6d %10d %10d %9.0f%%"
          % (ge[:16], len([d for d in dados.values() if d["gen"] == ge]),
             len(sel), bons, 100 * bons / len(sel)))
    linhas.append([ge, len(sel), bons, "%.0f" % (100 * bons / len(sel))])
escreve("cortes_internos.tsv",
        ["genero", "n_partidos", "corte_interno", "pct"], linhas)

# ============================================== 4. vizinhancas
print("\n" + "=" * 70)
print("4. QUAIS GENES FICAM VIZINHOS EM CADA GENERO")
print("=" * 70)
print("   Uma quebra de contig DESTROI vizinhanca; nunca cria. Se dois genes")
print("   aparecem vizinhos num genero e separados noutro, so rearranjo")
print("   explica, e esse argumento nao depende de montagem nenhuma.\n")
viz, ngen = defaultdict(Counter), Counter()
for g, d in dados.items():
    ngen[d["gen"]] += 1
    pares = set()
    for c, lst in d["bl"]:
        seq = []
        for _, ko in lst:
            if not seq or seq[-1] != ko:
                seq.append(ko)
        for i in range(len(seq) - 1):
            pares.add(tuple(sorted((CURTO[seq[i]], CURTO[seq[i + 1]]))))
    for p in pares:
        viz[d["gen"]][p] += 1
linhas = []
for ge in sorted(viz):
    print("   %s (n=%d)" % (ge, ngen[ge]))
    for p, n in viz[ge].most_common(6):
        print("      %-12s %3d  (%3.0f%%)" % ("-".join(p), n, 100 * n / ngen[ge]))
        linhas.append([ge, ngen[ge], "-".join(p), n, "%.0f" % (100 * n / ngen[ge])])
escreve("vizinhancas.tsv",
        ["genero", "n_genomas", "par", "n", "pct"], linhas)

REF = "Lutacidiplasma"
if REF in viz and ngen[REF]:
    print("\n   pares frequentes num genero e raros em %s:" % REF)
    achou = False
    for ge in sorted(viz):
        if ge == REF or ngen[ge] < 3:
            continue
        for p, n in viz[ge].most_common():
            fa, fb = n / ngen[ge], viz[REF][p] / ngen[REF]
            if fa >= 0.6 and fb <= 0.2:
                print("      %-16s %-12s  %3.0f%% contra %3.0f%% em %s"
                      % (ge[:16], "-".join(p), 100 * fa, 100 * fb, REF))
                achou = True
    if not achou:
        print("      nenhum; as vizinhancas sao as mesmas em todo lugar.")

# ============================================== veredito
print("\n" + "=" * 70)
print("VEREDITO POR GENERO")
print("=" * 70)
for ge in sorted(set(d["gen"] for d in dados.values())):
    sel = [d for d in dados.values() if d["gen"] == ge]
    part = [d for d in sel if not d["inteiro"]]
    if not part:
        print("\n   %-16s locus inteiro em todos os %d genomas" % (ge, len(sel)))
        continue
    c = Counter(d["sig"] for d in sel)
    dom, nd = c.most_common(1)[0]
    tot = sum(2 * d["nb"] for d in part)
    inter = sum(int(be) + int(bd) for d in part for be, bd, _, _ in d["bordas"])
    pct_i = 100 * inter / tot if tot else 0
    pct_d = 100 * nd / len(sel)
    print("\n   %s: %d de %d genomas com o locus partido" % (ge, len(part), len(sel)))
    print("      particao dominante em %.0f%%: %s" % (pct_d, dom))
    print("      bordas internas: %.0f%%" % pct_i)
    if pct_i >= 70 and pct_d >= 60:
        print("      -> PARTICAO REAL: o corte cai no meio dos contigs e e o mesmo")
        print("         na maioria dos genomas.  Montagem nao explica.")
    elif pct_i < 40:
        print("      -> as bordas sao quase todas ponta de contig: MONTAGEM.")
    else:
        print("      -> INCONCLUSIVO; nem as bordas nem a consistencia decidem.")
print("\nTERMINOU")
