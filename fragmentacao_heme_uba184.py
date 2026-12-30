#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fragmentacao_heme_uba184.py  -  Gimliplasma dispersou o locus, ou o MAG quebrou?

As quatro Gimliplasma tem os seis genes do heme e nenhuma tem o bloco. Em
Lutacidiplasma presenca e bloco andam juntos. Ou o locus se dispersou em
Gimliplasma, ou os contigs dela sao curtos demais para mostrar um bloco de
seis genes. O teste de sintenia exige mesmo contig, entao fragmentacao destroi
bloco sem que nada de biologico tenha acontecido.

O TESTE DECISIVO NAO E O N50
  E em quantos contigs os genes caem. Se os seis estao em seis contigs
  diferentes, foi a montagem. Se estao no mesmo contig e longe um do outro,
  foi dispersao de verdade. Essa pergunta se responde genoma a genoma e nao
  precisa de nenhuma estatistica.

O CONTROLE PAREADO
  Para cada genoma, o mesmo calculo de bloco sobre a ATP sintase do tipo A/V,
  que e um operon conhecido e esta em praticamente todos. E o controle ideal
  porque e o MESMO genoma e a MESMA montagem: se um genoma mostra o bloco da
  ATP sintase e nao mostra o do heme, a montagem dele sabe mostrar operon, e a
  ausencia do bloco do heme e biologia.

  Um genoma que falha nos dois nao decide nada, e o script conta esses a
  parte em vez de somar com os demais.

N50 EM GENES
  Nao tenho o comprimento dos contigs, so a posicao dos genes, entao calculo
  o N50 contado em genes: o tamanho de contig, em numero de genes, tal que
  metade dos genes do genoma esta em contigs daquele tamanho ou maiores. Para
  sintenia e a escala que importa, mais do que o N50 em bases.

SAIDAS
    24_fragmentacao/

COMO RODAR
    python3 fragmentacao_heme_uba184.py
"""

import os, sys, csv, gzip, re
from collections import defaultdict, Counter

HEME = ["K02492", "K01698", "K01749", "K01719", "K01599", "K01772"]
CURTO_HEME = {"K02492": "hemA", "K01698": "hemB", "K01749": "hemC",
              "K01719": "hemD", "K01599": "hemE", "K01772": "hemH"}
GAP_MAX = 8
MIN_PRESENTES = 4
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
SAIDA = os.path.join(RAIZ, "24_fragmentacao")
try:
    os.makedirs(SAIDA, exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "24_fragmentacao")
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

def mediana(v):
    v = sorted(x for x in v if x == x)
    if not v:
        return float("nan")
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0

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
print("   especies: %d   genomas: %d" % (len(ESPECIES), len(TODOS_GEN)))

pos_de, prot_nome = {}, defaultdict(set)
genes_contig = defaultdict(Counter)       # genoma -> contig -> n genes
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
        genes_contig[g][contig] += 1
print("   proteinas posicionadas: %d" % len(pos_de))

with gzip.open(arq("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    r0 = next(csv.reader(fh, delimiter="\t"))
C_PROT = "protein" if "protein" in r0 else None
if not C_PROT:
    for cand in ("unique_id", "target", "query"):
        if cand in r0:
            C_PROT = cand; break
if not C_PROT:
    sys.exit("Nao achei a coluna da proteina em ko_hits.  Colunas: %s" % ", ".join(r0))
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
print("   KOs localizados: %d" % len(ko_prot))

with open(arq("08_genomica", "ko_names.tsv")) as fh:
    linhas = list(csv.reader(fh, delimiter="\t"))
ic = {c: i for i, c in enumerate(linhas[0])}
DEF = {r[ic["ko"]]: r[ic["definition"]] for r in linhas[1:] if r}
rx = re.compile(r"(V-type|A-type|V/A-type).{0,40}(ATPase|ATP synthase).{0,40}subunit", re.I)
ATP = sorted(k for k, d in DEF.items()
             if rx.search(d or "") and len(ko_prot.get(k, {})) >= 10)[:8]
print("\n   controle pareado: ATP sintase A/V, %d subunidades" % len(ATP))
for k in ATP:
    print("      %s  %s" % (k, (DEF.get(k) or "")[:56]))
if len(ATP) < 4:
    sys.exit("Subunidades insuficientes para o controle pareado; pare aqui.")

# --------------------------------------------------------------- medidas
def n50_genes(g):
    tam = sorted(genes_contig[g].values(), reverse=True)
    tot = sum(tam); acc = 0
    for t in tam:
        acc += t
        if acc >= tot / 2:
            return t
    return 0

def detalhe(conj, g):
    """devolve (n_presentes, n_contigs_usados, maior_bloco, max_num_contig)"""
    pontos = defaultdict(list)
    kos_vistos = set()
    for ko in conj:
        for p in ko_prot.get(ko, {}).get(g, ()):
            c, i = pos_de[(g, p)]
            pontos[c].append((i, ko)); kos_vistos.add(ko)
    if not kos_vistos:
        return 0, 0, 0, 0
    melhor, maxc = 0, 0
    for c, lst in pontos.items():
        lst.sort()
        kos_c = len(set(ko for _, ko in lst))
        maxc = max(maxc, kos_c)
        ini = 0
        for j in range(1, len(lst) + 1):
            if j == len(lst) or lst[j][0] - lst[j - 1][0] > GAP_MAX:
                melhor = max(melhor, len(set(ko for _, ko in lst[ini:j])))
                ini = j
    # contigs que carregam pelo menos um gene do conjunto
    ncont = len([c for c in pontos if pontos[c]])
    return len(kos_vistos), ncont, melhor, maxc

print("\n== medindo")
linhas, tab = [], {}
for g in TODOS_GEN:
    s = ESP_DE[g]
    nh, ch, bh, mh = detalhe(HEME, g)
    na, ca, ba, ma = detalhe(ATP, g)
    tab[g] = dict(sp=s, gen=genero(s), gr=GRUPO[s], ncont=len(genes_contig[g]),
                  n50=n50_genes(g), ngenes=sum(genes_contig[g].values()),
                  nh=nh, ch=ch, bh=bh, mh=mh, na=na, ca=ca, ba=ba)
    linhas.append([g, s, genero(s), GRUPO[s], len(genes_contig[g]), n50_genes(g),
                   sum(genes_contig[g].values()), nh, ch, mh, bh, na, ba,
                   "%.3f" % (bh / nh) if nh else "", "%.3f" % (ba / na) if na else ""])
escreve("fragmentacao_por_genoma.tsv",
        ["genoma", "especie", "genero", "grupo", "n_contigs", "n50_genes",
         "n_genes", "heme_presentes", "heme_contigs", "heme_max_num_contig",
         "heme_bloco", "atp_presentes", "atp_bloco", "frac_heme", "frac_atp"], linhas)

# ============================================== 1. em quantos contigs?
print("\n" + "=" * 70)
print("1. OS GENES DO HEME CAEM EM QUANTOS CONTIGS?")
print("=" * 70)
print("   so os genomas com >= 5 dos 6 genes presentes\n")
print("   %-16s %4s %8s %9s %9s %9s"
      % ("genero", "gen", "1 contig", "2 contigs", "3+", "mediana"))
linhas = []
for ge in sorted(set(t["gen"] for t in tab.values())):
    sel = [t for t in tab.values() if t["gen"] == ge and t["nh"] >= 5]
    if not sel:
        continue
    c1 = sum(1 for t in sel if t["ch"] == 1)
    c2 = sum(1 for t in sel if t["ch"] == 2)
    c3 = sum(1 for t in sel if t["ch"] >= 3)
    print("   %-16s %4d %8d %9d %9d %9.1f"
          % (ge[:16], len(sel), c1, c2, c3, mediana([t["ch"] for t in sel])))
    linhas.append([ge, len(sel), c1, c2, c3, "%.1f" % mediana([t["ch"] for t in sel])])
escreve("contigs_do_heme.tsv",
        ["genero", "n_genomas", "um_contig", "dois_contigs", "tres_ou_mais",
         "mediana_contigs"], linhas)
print("\n   leitura: muitos contigs = montagem.  Um contig e sem bloco = dispersao.")

# ============================================== 2. controle pareado
print("\n" + "=" * 70)
print("2. CONTROLE PAREADO: MESMO GENOMA, OPERON CONHECIDO CONTRA O HEME")
print("=" * 70)
print("   so os genomas com >= %d de cada conjunto\n" % MIN_PRESENTES)
print("   %-16s %4s %9s %9s %10s %9s"
      % ("genero", "gen", "n50 genes", "contigs", "bloco ATP", "bloco heme"))
linhas = []
for ge in sorted(set(t["gen"] for t in tab.values())):
    sel = [t for t in tab.values() if t["gen"] == ge
           and t["nh"] >= MIN_PRESENTES and t["na"] >= MIN_PRESENTES]
    if not sel:
        continue
    fa = mediana([t["ba"] / t["na"] for t in sel])
    fh_ = mediana([t["bh"] / t["nh"] for t in sel])
    print("   %-16s %4d %9.0f %9.0f %10.2f %9.2f"
          % (ge[:16], len(sel), mediana([t["n50"] for t in sel]),
             mediana([t["ncont"] for t in sel]), fa, fh_))
    linhas.append([ge, len(sel), "%.0f" % mediana([t["n50"] for t in sel]),
                   "%.0f" % mediana([t["ncont"] for t in sel]),
                   "%.3f" % fa, "%.3f" % fh_])
escreve("controle_pareado.tsv",
        ["genero", "n_genomas", "n50_genes", "n_contigs", "bloco_atp", "bloco_heme"],
        linhas)

decide = [t for t in tab.values()
          if t["nh"] >= MIN_PRESENTES and t["na"] >= MIN_PRESENTES]
mostra_atp = [t for t in decide if t["ba"] / t["na"] >= 0.8]
sem_heme = [t for t in mostra_atp if t["bh"] / t["nh"] < 0.5]
print("\n   genomas que servem para decidir: %d" % len(decide))
print("   deles, mostram o bloco da ATP sintase: %d" % len(mostra_atp))
print("   e desses, NAO mostram o do heme: %d" % len(sem_heme))
print("\n   esses %d sao a evidencia direta: a montagem sabe mostrar operon," % len(sem_heme))
print("   e mesmo assim o heme nao esta agrupado neles.")
if sem_heme:
    c = Counter(t["gen"] for t in sem_heme)
    print("   por genero: %s" % ", ".join("%s %d" % (k, v) for k, v in c.most_common()))
naodecide = [t for t in decide if t["ba"] / t["na"] < 0.8]
print("\n   genomas que falham nos dois conjuntos (nao decidem nada): %d" % len(naodecide))
if naodecide:
    c = Counter(t["gen"] for t in naodecide)
    print("   por genero: %s" % ", ".join("%s %d" % (k, v) for k, v in c.most_common()))

# ============================================== 3. Gimliplasma genoma a genoma
print("\n" + "=" * 70)
print("3. OS GENEROS SEM BLOCO, GENOMA A GENOMA")
print("=" * 70)
suspeitos = []
for ge in sorted(set(t["gen"] for t in tab.values())):
    sel = [t for t in tab.values() if t["gen"] == ge and t["nh"] >= 5]
    if sel and all(t["bh"] < 5 for t in sel):
        suspeitos.append(ge)
if not suspeitos:
    print("   nenhum genero tem os genes e perde o bloco em todos os genomas.")
else:
    print("   generos com >= 5 genes presentes e nenhum bloco: %s" % ", ".join(suspeitos))
for ge in suspeitos:
    print("\n   -- %s" % ge)
    print("   %-22s %7s %7s %7s %7s %8s %8s"
          % ("genoma", "contigs", "n50", "heme n", "contigs", "max/ctg", "ATP"))
    for g in sorted(t for t in TODOS_GEN if tab[t]["gen"] == ge):
        t = tab[g]
        print("   %-22s %7d %7d %7d %7d %8d %8s"
              % (g[:22], t["ncont"], t["n50"], t["nh"], t["ch"], t["mh"],
                 "%.2f" % (t["ba"] / t["na"]) if t["na"] else "-"))

# ============================================== 4. veredito
print("\n" + "=" * 70)
print("VEREDITO")
print("=" * 70)
ref = [t for t in tab.values() if t["gen"] == "Lutacidiplasma" and t["nh"] >= 5]
print("   referencia Lutacidiplasma (n=%d): n50 %.0f genes, %.0f contigs,"
      % (len(ref), mediana([t["n50"] for t in ref]), mediana([t["ncont"] for t in ref])))
print("      genes do heme em %.1f contig(s), maior bloco %.1f"
      % (mediana([t["ch"] for t in ref]), mediana([t["bh"] for t in ref])))
for ge in suspeitos:
    sel = [t for t in tab.values() if t["gen"] == ge and t["nh"] >= 5]
    if not sel:
        continue
    n50m = mediana([t["n50"] for t in sel]); chm = mediana([t["ch"] for t in sel])
    mhm = mediana([t["mh"] for t in sel])
    atp = [t["ba"] / t["na"] for t in sel if t["na"] >= MIN_PRESENTES]
    print("\n   %s (n=%d): n50 %.0f genes, heme em %.1f contig(s), max %.1f no mesmo"
          % (ge, len(sel), n50m, chm, mhm))
    if atp:
        print("      bloco da ATP sintase nos mesmos genomas: %.2f" % mediana(atp))
    if chm >= 3:
        print("      -> os genes estao espalhados por varios contigs: MONTAGEM.")
        print("         nao da para dizer se o locus se dispersou.")
    elif atp and mediana(atp) >= 0.8:
        print("      -> poucos contigs e a ATP sintase agrupa nos mesmos genomas:")
        print("         DISPERSAO REAL, a montagem nao explica.")
    else:
        print("      -> nem uma coisa nem outra; inconclusivo para este genero.")
print("\nTERMINOU")
