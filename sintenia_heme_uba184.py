#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sintenia_heme_uba184.py  -  a via do heme e um locus?

Vinte das 44 Lutacidiplasma fora de mina tem ZERO dos seis genes da via, e
nao quatro ou cinco. Isso sugere uma delecao so, nao seis perdas
independentes.  Se os seis genes forem contiguos, a frase do artigo deixa de
ser "a via e mais comum nas minas" e passa a ser "um locus foi perdido nas
linhagens fora da mina", que e muito mais forte.

TRES PERGUNTAS
  A. os seis genes ficam juntos nos genomas que os tem?
  B. em que ordem, e ela e a mesma em todos?
  C. nos genomas sem nenhum dos seis, os genes que ladeiam o bloco ficaram
     vizinhos um do outro?  Se ficaram, o bloco foi excisado inteiro.

O NULO
  Nao uso lista de controle escrita a mao, que e onde eu erraria. O nulo sao
  1000 conjuntos de seis KOs sorteados dos proprios dados, cada um casado em
  prevalencia com um dos seis genes do heme. Assim a comparacao ja nasce
  controlada para quao comum cada gene e, que e o que mais enviesa este tipo
  de teste.

  Ha ainda um controle positivo: os KOs da ATP sintase do tipo A/V,
  encontrados pela definicao no catalogo e nao por ID decorado. O script
  imprime quais achou, para voce conferir antes de acreditar no resto.

A PARTE C E EXPLORATORIA
  Em MAG, dois genes podem estar em contigs diferentes por quebra de montagem
  e nao por biologia. O script so conta pares que caem no mesmo contig, e diz
  em quantos genomas nao pode decidir. Se os flancos nao forem conservados,
  ele diz isso em vez de inventar um resultado.

ENTRADAS
    08_genomica/protein_map.tsv, ko_hits.tsv.gz, ko_names.tsv,
                genome_features.tsv
    10_arvore_final/final_tips.tsv

SAIDAS
    23_sintenia_heme/

COMO RODAR
    python3 sintenia_heme_uba184.py
"""

import os, sys, csv, gzip, re, random
from collections import defaultdict, Counter

try:
    import numpy as np
except ImportError:
    sys.exit("Falta numpy.  pip install numpy")

HEME = ["K02492", "K01698", "K01749", "K01719", "K01599", "K01772"]
NOME_HEME = {"K02492": "hemA glutamyl-tRNA reductase",
             "K01698": "hemB porphobilinogen synthase",
             "K01749": "hemC hydroxymethylbilane synthase",
             "K01719": "hemD uroporphyrinogen-III synthase",
             "K01599": "hemE uroporphyrinogen decarboxylase",
             "K01772": "hemH ferrochelatase"}
GAP_MAX = 8
NNULO = 1000
TOL_PREV = 0.10
MIN_PRESENTES = 4
JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
random.seed(20261230)
np.random.seed(20261230)

# --------------------------------------------------------------- pasta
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
SAIDA = os.path.join(RAIZ, "23_sintenia_heme")
try:
    os.makedirs(SAIDA, exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "23_sintenia_heme")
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
print("   especies: %d   genomas: %d" % (len(ESPECIES), len(TODOS_GEN)))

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
GEN_MAIOR = Counter(genero(s) for s in ESPECIES).most_common(1)[0][0]
print("   mina %d especies | genero mais rico: %s"
      % (sum(1 for s in ESPECIES if GRUPO[s] == "mine"), GEN_MAIOR))

# ---- protein_map: genoma / proteina / unique_id, sem cabecalho
print("\n== posicoes das proteinas")
pos_de = {}        # (genoma, proteina) -> (contig, indice)
prot_de_uid = defaultdict(set)   # unique_id -> {(genoma, proteina)}
prot_nome = defaultdict(set)     # proteina  -> {(genoma, proteina)}
n = 0
with open(arq("08_genomica", "protein_map.tsv")) as fh:
    for linha in fh:
        c = linha.rstrip("\n").split("\t")
        if len(c) < 2 or c[0].lower() in ("genome", "genoma", "accession"):
            continue
        g, p = c[0], c[1]
        uid = c[2] if len(c) >= 3 else p
        if "_" not in p:
            continue
        contig, _, idx = p.rpartition("_")
        try:
            i = int(idx)
        except ValueError:
            continue
        pos_de[(g, p)] = (contig, i)
        prot_de_uid[uid].add((g, p))
        prot_nome[p].add((g, p))
        n += 1
print("   linhas lidas: %d   proteinas posicionadas: %d" % (n, len(pos_de)))
if len(pos_de) < 100000:
    sys.exit("Poucas proteinas posicionadas; confira o formato de protein_map.tsv.")

# ---- ko_hits: qual coluna identifica a proteina?
with gzip.open(arq("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    r0 = next(csv.reader(fh, delimiter="\t"))
print("   colunas de ko_hits: %s" % ", ".join(r0))
C_PROT = None
for cand in ("protein", "unique_id", "target", "query", "prot", "id", "uid"):
    for c in r0:
        if c.strip().lower() == cand:
            C_PROT = c; break
    if C_PROT:
        break
if not C_PROT:
    sys.exit("Nao achei a coluna da proteina em ko_hits.tsv.gz.  Colunas: %s"
             % ", ".join(r0))
print("   coluna da proteina: %s" % C_PROT)

ko_prot = defaultdict(lambda: defaultdict(set))   # ko -> genoma -> {proteina}
prev = Counter()                                  # ko -> n de genomas
with gzip.open(arq("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            if float(r.get("ratio", 1.0)) < 1.0:
                continue
        except (TypeError, ValueError):
            pass
        ko = r["ko"]; nome = r[C_PROT]
        g = r.get("genome")
        alvos = prot_de_uid.get(nome) or prot_nome.get(nome) or set()
        if g:
            alvos = {(gg, pp) for gg, pp in alvos if gg == g} or alvos
        for gg, pp in alvos:
            if gg in ESP_DE:
                ko_prot[ko][gg].add(pp)
for ko in ko_prot:
    prev[ko] = len(ko_prot[ko])
print("   KOs com proteina localizada: %d" % len(ko_prot))

faltam = [k for k in HEME if prev.get(k, 0) == 0]
if faltam:
    sys.exit("Sem acertos localizados para %s; pare aqui." % ", ".join(faltam))
print("\n   prevalencia dos genes do heme (genomas de %d):" % len(TODOS_GEN))
for k in HEME:
    print("      %s  %-38s %3d" % (k, NOME_HEME[k], prev.get(k, 0)))

# --------------------------------------------------------------- blocos
def maior_bloco(conj, g):
    """maior cadeia de genes do conjunto no mesmo contig, vizinhos a <= GAP_MAX"""
    pontos = []
    for ko in conj:
        for p in ko_prot.get(ko, {}).get(g, ()):
            c, i = pos_de[(g, p)]
            pontos.append((c, i, ko))
    if not pontos:
        return 0, 0, None, []
    melhor = (0, 0, None, [])
    porcontig = defaultdict(list)
    for c, i, ko in pontos:
        porcontig[c].append((i, ko))
    for c, lst in porcontig.items():
        lst.sort()
        ini = 0
        for j in range(1, len(lst) + 1):
            if j == len(lst) or lst[j][0] - lst[j - 1][0] > GAP_MAX:
                trecho = lst[ini:j]
                kos = []
                for _, ko in trecho:
                    if ko not in kos:
                        kos.append(ko)
                if len(kos) > melhor[0]:
                    melhor = (len(kos), trecho[-1][0] - trecho[0][0], c, trecho)
                ini = j
    return melhor

def estatistica(conj):
    """media de bloco/presentes nos genomas com >= MIN_PRESENTES do conjunto"""
    fr = []
    for g in TODOS_GEN:
        k = sum(1 for ko in conj if ko_prot.get(ko, {}).get(g))
        if k >= MIN_PRESENTES:
            b = maior_bloco(conj, g)[0]
            fr.append(b / k)
    return (sum(fr) / len(fr) if fr else 0.0), len(fr)

print("\n" + "=" * 68)
print("A. OS SEIS GENES FICAM JUNTOS?")
print("=" * 68)
obs, n_obs = estatistica(HEME)
print("   genomas com >= %d dos 6: %d" % (MIN_PRESENTES, n_obs))
print("   fracao media do conjunto que cai num bloco so: %.3f" % obs)

# nulo casado em prevalencia
todos_ko = [k for k in ko_prot if k not in HEME and prev[k] >= 3]
porprev = sorted(todos_ko, key=lambda k: prev[k])
pv = [prev[k] for k in porprev]
def sorteia_casado(p):
    lo, hi = p * (1 - TOL_PREV), p * (1 + TOL_PREV)
    i0 = np.searchsorted(pv, lo, "left"); i1 = np.searchsorted(pv, hi, "right")
    if i1 <= i0:
        i0, i1 = max(0, i0 - 25), min(len(porprev), i0 + 25)
    return porprev[random.randrange(i0, max(i0 + 1, i1))]

print("   nulo: %d conjuntos de 6 KOs casados em prevalencia (+-%.0f%%)"
      % (NNULO, 100 * TOL_PREV))
nulo = []
for t in range(NNULO):
    conj = []
    for k in HEME:
        for _ in range(20):
            c = sorteia_casado(prev[k])
            if c not in conj:
                conj.append(c); break
    if len(conj) == 6:
        nulo.append(estatistica(conj)[0])
    if (t + 1) % 200 == 0:
        print("      %d / %d" % (t + 1, NNULO))
nulo = np.array(nulo)
p = (np.sum(nulo >= obs) + 1) / (len(nulo) + 1)
print("\n   nulo: mediana %.3f, q95 %.3f, max %.3f"
      % (float(np.median(nulo)), float(np.percentile(nulo, 95)), float(nulo.max())))
print("   observado %.3f   P = %.4f" % (obs, p))

# controle positivo: ATP sintase A/V, achada pela definicao
with open(arq("08_genomica", "ko_names.tsv")) as fh:
    linhas = list(csv.reader(fh, delimiter="\t"))
ic = {c: i for i, c in enumerate(linhas[0])}
DEF = {r[ic["ko"]]: r[ic["definition"]] for r in linhas[1:] if r}
rx = re.compile(r"(V-type|A-type|V/A-type).{0,40}(ATPase|ATP synthase).{0,40}subunit", re.I)
ATP = sorted(k for k, d in DEF.items() if rx.search(d or "") and prev.get(k, 0) >= 10)[:8]
print("\n   -- controle positivo: ATP sintase do tipo A/V")
if len(ATP) >= 4:
    for k in ATP:
        print("      %s  %s" % (k, (DEF.get(k) or "")[:58]))
    oa, na = estatistica(ATP)
    print("      genomas com >= %d: %d   fracao num bloco so: %.3f"
          % (MIN_PRESENTES, na, oa))
    if oa < 0.7:
        print("      ATENCAO: o controle positivo deveria dar perto de 1. Desconfie.")
else:
    print("      nao achei subunidades suficientes pela definicao; controle pulado")

escreve("bloco_heme_por_genoma.tsv",
        ["genoma", "especie", "grupo", "genero", "n_dos_6", "maior_bloco",
         "span_genes", "contig", "ordem"],
        [[g, ESP_DE[g], GRUPO[ESP_DE[g]], genero(ESP_DE[g]),
          sum(1 for ko in HEME if ko_prot.get(ko, {}).get(g)),
          maior_bloco(HEME, g)[0], maior_bloco(HEME, g)[1],
          maior_bloco(HEME, g)[2] or "",
          " ".join(ko for _, ko in maior_bloco(HEME, g)[3])] for g in TODOS_GEN])

# --------------------------------------------------------------- B. ordem
print("\n" + "=" * 68)
print("B. A ORDEM DOS GENES NO BLOCO")
print("=" * 68)
ordens = Counter()
for g in TODOS_GEN:
    b = maior_bloco(HEME, g)
    if b[0] >= 5:
        seq = []
        for _, ko in b[3]:
            if ko not in seq:
                seq.append(ko)
        ordens[tuple(seq)] += 1
        ordens[tuple(reversed(seq))] += 0
if not ordens:
    print("   nenhum genoma com 5 ou mais do conjunto num bloco so")
else:
    # junta cada ordem com a sua inversa, que e a mesma operon lida ao contrario
    vistos, juntos = set(), Counter()
    for o, c in ordens.items():
        if o in vistos:
            continue
        inv = tuple(reversed(o))
        juntos[o] = c + (ordens.get(inv, 0) if inv != o else 0)
        vistos.add(o); vistos.add(inv)
    print("   %d arranjos distintos entre os genomas com >= 5 no bloco" % len(juntos))
    for o, c in juntos.most_common(6):
        print("      %3d genomas: %s" % (c, " ".join(NOME_HEME[k].split()[0] for k in o)))

# --------------------------------------------------------------- C. flancos
print("\n" + "=" * 68)
print("C. OS FLANCOS FICARAM VIZINHOS NOS GENOMAS SEM A VIA?")
print("=" * 68)
print("   exploratorio: em MAG um par pode cair em contigs diferentes por")
print("   quebra de montagem, entao so conto pares no mesmo contig.")

ko_em = defaultdict(dict)   # genoma -> (contig, i) -> ko
for ko in ko_prot:
    for g, ps in ko_prot[ko].items():
        for pp in ps:
            ko_em[g][pos_de[(g, pp)]] = ko

com_bloco = [g for g in TODOS_GEN if maior_bloco(HEME, g)[0] >= 5]
sem_nada = [g for g in TODOS_GEN if not any(ko_prot.get(ko, {}).get(g) for ko in HEME)]
print("\n   genomas com bloco de >= 5: %d    sem nenhum dos 6: %d"
      % (len(com_bloco), len(sem_nada)))

esq, dir_ = Counter(), Counter()
for g in com_bloco:
    b = maior_bloco(HEME, g)
    c = b[2]; idx = [i for i, _ in b[3]]
    for passo, alvo in ((-1, esq), (1, dir_)):
        i = (min(idx) if passo < 0 else max(idx)) + passo
        for _ in range(4):
            ko = ko_em[g].get((c, i))
            if ko and ko not in HEME:
                alvo[ko] += 1; break
            i += passo
print("\n   KOs mais vistos a esquerda do bloco:")
for k, c in esq.most_common(4):
    print("      %3d/%d  %s  %s" % (c, len(com_bloco), k, (DEF.get(k) or "")[:48]))
print("   KOs mais vistos a direita do bloco:")
for k, c in dir_.most_common(4):
    print("      %3d/%d  %s  %s" % (c, len(com_bloco), k, (DEF.get(k) or "")[:48]))

if not esq or not dir_:
    print("\n   flancos nao conservados; a parte C nao conclui nada.")
else:
    fe, fd = esq.most_common(1)[0], dir_.most_common(1)[0]
    print("\n   par de flanco mais comum: %s e %s (%d e %d de %d genomas com bloco)"
          % (fe[0], fd[0], fe[1], fd[1], len(com_bloco)))
    if min(fe[1], fd[1]) < 0.5 * len(com_bloco):
        print("   mas cada um aparece em menos de metade: flanco pouco conservado,")
        print("   entao leia o que vem abaixo com reserva.")
    linhas, juntos_n, longe_n, indeciso = [], 0, 0, 0
    for rot, lista in (("com_bloco", com_bloco), ("sem_via", sem_nada)):
        for g in lista:
            pe = [pos_de[(g, p)] for p in ko_prot.get(fe[0], {}).get(g, ())]
            pd = [pos_de[(g, p)] for p in ko_prot.get(fd[0], {}).get(g, ())]
            d = None
            for ce, ie in pe:
                for cd, id_ in pd:
                    if ce == cd:
                        dd = abs(ie - id_)
                        d = dd if d is None else min(d, dd)
            linhas.append([g, ESP_DE[g], GRUPO[ESP_DE[g]], rot,
                           len(pe), len(pd), "" if d is None else d])
            if rot == "sem_via":
                if d is None:
                    indeciso += 1
                elif d <= 2:
                    juntos_n += 1
                else:
                    longe_n += 1
    escreve("flancos.tsv", ["genoma", "especie", "grupo", "classe",
                            "n_flanco_esq", "n_flanco_dir", "distancia"], linhas)
    dec = juntos_n + longe_n
    print("\n   nos %d genomas sem nenhum gene da via:" % len(sem_nada))
    print("      flancos vizinhos (<= 2 genes): %d" % juntos_n)
    print("      flancos distantes:             %d" % longe_n)
    print("      indecidivel (contigs diferentes ou flanco ausente): %d" % indeciso)
    if dec:
        print("\n   dos %d decidiveis, %.0f%% tem os flancos vizinhos."
              % (dec, 100 * juntos_n / dec))
        if juntos_n > longe_n:
            print("   isso e o que se espera de uma excisao limpa do bloco.")
        else:
            print("   isso NAO e o padrao de uma excisao limpa; a via provavelmente")
            print("   se perdeu de outro jeito, ou o locus nao e conservado.")
    else:
        print("\n   nenhum genoma decidivel; a parte C nao conclui nada.")

# --------------------------------------------------------------- resumo
print("\n" + "=" * 68)
print("RESUMO POR GRUPO E GENERO")
print("=" * 68)
linhas = []
print("   %-16s %-10s %5s %7s %9s" % ("genero", "grupo", "sp", "via 6/6", "bloco>=5"))
chave = defaultdict(list)
for s in ESPECIES:
    chave[(genero(s), GRUPO[s])].append(s)
for (ge, gr), ss in sorted(chave.items()):
    inteiras = 0; blocos = 0
    for s in ss:
        gg = genomas[s]
        if any(sum(1 for ko in HEME if ko_prot.get(ko, {}).get(g)) == 6 for g in gg):
            inteiras += 1
        if any(maior_bloco(HEME, g)[0] >= 5 for g in gg):
            blocos += 1
    print("   %-16s %-10s %5d %7d %9d" % (ge[:16], gr, len(ss), inteiras, blocos))
    linhas.append([ge, gr, len(ss), inteiras, blocos])
escreve("resumo_heme_por_genero.tsv",
        ["genero", "grupo", "n_especies", "com_via_completa", "com_bloco"], linhas)
print("\nTERMINOU")
