#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
genes_heme_uba184.py  -  o hemB de Gimliplasma e o mesmo gene, ou um paralogo?

A topologia matou as duas explicacoes simples do rearranjo: um evento com
reversao exata em Gloiniplasma, ou tres eventos independentes produzindo a
MESMA adjacencia hemA-hemB. Quando as duas saidas sao implausiveis, a premissa
costuma estar errada.

A PREMISSA SOB SUSPEITA
  Que o gene chamado hemB ao lado de hemA em Gimliplasma seja o ortologo do
  hemB que ocupa a posicao ancestral nos demais. Se for um PARALOGO, nada se
  moveu: uma copia antiga foi perdida e outra ficou noutro lugar, e o
  "rearranjo" e um artefato de anotacao por KO, que nao distingue parologos.

OS SEIS GENES, NAO SO O SUSPEITO
  Rodo a arvore dos seis. Os que nao mudaram de posicao sao o controle: se
  TODOS mostrarem Gimliplasma fora do lugar, o problema e da linhagem inteira
  ou do metodo, nao daquele gene. Se so o hemB (e talvez o hemC) sair fora, a
  parologia fica de pe. Sem esse controle a resposta nao vale nada.

DUAS ETAPAS, A PRIMEIRA RAPIDA
  1. identidade par a par a partir do alinhamento: para cada gene, o quanto
     cada genero difere de Lutacidiplasma. Se o hemB de Gimliplasma for muito
     mais divergente que o seu hemA, ja e sinal. Sai em segundos apos o MAFFT.
  2. arvore de cada gene com IQ-TREE, e a monofilia de cada genero nela.
     Demora; pule com --so-identidade.

ENTRADAS
    08_genomica/unique.faa, protein_map.tsv, ko_hits.tsv.gz, genome_features.tsv
    10_arvore_final/final_tips.tsv

SAIDAS
    27_genes_heme/

COMO RODAR
    python3 genes_heme_uba184.py                  tudo
    python3 genes_heme_uba184.py --so-identidade  so a etapa 1
"""

import os, sys, csv, gzip, glob, shutil, subprocess
from collections import defaultdict, Counter

try:
    import numpy as np
except ImportError:
    sys.exit("Falta numpy.  pip install numpy")

HEME = ["K02492", "K01698", "K01749", "K01719", "K01599", "K01772"]
CURTO = {"K02492": "hemA", "K01698": "hemB", "K01749": "hemC",
         "K01719": "hemD", "K01599": "hemE", "K01772": "hemH"}
NOMES = {"JAJYEA01": "Gimliplasma", "JAKAAX01": "Gloiniplasma",
         "JAJZYH01": "Baliniplasma", "JAMCUS01": "Duriniplasma",
         "JAKIWV01": "Elrondiplasma"}
REF = "Lutacidiplasma"
JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
SO_ID = "--so-identidade" in sys.argv
LINHAS = int(next((sys.argv[i + 1] for i, a in enumerate(sys.argv)
                   if a == "--threads"), "4"))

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
SAIDA = os.path.join(RAIZ, "27_genes_heme")
try:
    os.makedirs(SAIDA, exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "27_genes_heme")
    os.makedirs(SAIDA, exist_ok=True)
    print("   aviso: gravando fora do projeto")
print("saida:", SAIDA)

def arq(*p):
    f = os.path.join(RAIZ, *p)
    if not os.path.exists(f):
        sys.exit("Falta o arquivo: %s" % f)
    return f

def roda_mesmo(p, teste):
    """Achar o binario nao e ter a ferramenta: o diamond do base deste
    notebook existe e nao roda, por libstdc++ velha.  Entao testo antes."""
    try:
        r = subprocess.run([p] + teste, stdout=subprocess.DEVNULL,
                           stderr=subprocess.PIPE, timeout=60)
    except Exception:
        return False, "nao executou"
    err = r.stderr.decode(errors="replace")
    for marca in ("GLIBC", "error while loading", "cannot open shared object",
                  "No such file or directory"):
        if marca in err:
            return False, err.strip().splitlines()[0][:90]
    if r.returncode == 127:
        return False, "codigo 127"
    return True, ""

def acha_prog(nomes, flag, teste):
    """caminho que voce passar, depois PATH, depois os ambientes conda.
    Cada candidato so vale se de fato rodar."""
    cands = []
    for i, a in enumerate(sys.argv):
        if a == flag and i + 1 < len(sys.argv):
            p = sys.argv[i + 1]
            if not os.path.exists(p):
                sys.exit("Nao existe: %s" % p)
            cands.append(p)
    for n in nomes:
        p = shutil.which(n)
        if p:
            cands.append(p)
    casa = os.path.expanduser("~")
    pads = []
    for cd in ("miniconda3", "anaconda3", "mambaforge", "miniforge3", "conda",
               "micromamba"):
        pads += [os.path.join(casa, cd, "envs", "*", "bin"),
                 os.path.join(casa, cd, "bin")]
    pads += [os.path.join(casa, ".local", "bin"), "/opt/*/bin", "/usr/local/bin"]
    for n in nomes:
        for pad in pads:
            for p in sorted(glob.glob(os.path.join(pad, n))):
                if os.access(p, os.X_OK):
                    cands.append(p)
    vistos = set()
    for p in cands:
        rp = os.path.realpath(p)
        if rp in vistos:
            continue
        vistos.add(rp)
        ok, porque = roda_mesmo(p, teste)
        if ok:
            return p
        print("   (pulei %s: %s)" % (p, porque))
    return None

DIAMOND = acha_prog(["diamond"], "--diamond", ["version"])
MAFFT = acha_prog(["mafft"], "--mafft", ["--version"])
IQ = acha_prog(["iqtree3", "iqtree2", "iqtree"], "--iqtree", ["--version"])
print("\n   diamond: %s" % (DIAMOND or "nao encontrado"))
print("   mafft:   %s" % (MAFFT or "nao encontrado"))
print("   iqtree:  %s" % (IQ or "nao encontrado"))
if not DIAMOND and not MAFFT:
    sys.exit("A etapa 1 precisa de diamond OU mafft. Passe o caminho com\n"
             "  --diamond /caminho/diamond   ou   --mafft /caminho/mafft")
if (not MAFFT or not IQ) and not SO_ID:
    print("   sem mafft e/ou iqtree: rodo so a etapa 1")
    SO_ID = True

# --------------------------------------------------------------- entradas
print("\n== lendo as entradas")
with open(arq("10_arvore_final", "final_tips.tsv")) as fh:
    todas = list(csv.DictReader(fh, delimiter="\t"))
AMB = {r["gtdb_species"]: r["main_environment"] for r in todas
       if r["gtdb_species"] != "outgroup"}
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
def genero(sp):
    t = sp.replace("s__", "").split()
    return t[0] if t else sp
GEN_DE = {g: genero(ESP_DE[g]) for g in ESP_DE}
print("   genomas: %d   generos: %d" % (len(ESP_DE), len(set(GEN_DE.values()))))

uid_de = {}
with open(arq("08_genomica", "protein_map.tsv")) as fh:
    for linha in fh:
        c = linha.rstrip("\n").split("\t")
        if len(c) < 3 or c[0].lower() in ("genome", "genoma", "accession"):
            continue
        uid_de[(c[0], c[1])] = c[2]
print("   protein_map: %d entradas" % len(uid_de))

# melhor acerto de cada KO em cada genoma, e as copias extras
alvos = defaultdict(list)     # ko -> [(genoma, proteina, score)]
with gzip.open(arq("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["ko"] not in CURTO:
            continue
        try:
            if float(r.get("ratio", 1.0)) < 1.0:
                continue
            sc = float(r.get("score", 0.0))
        except (TypeError, ValueError):
            sc = 0.0
        g = r.get("genome"); p = r.get("protein")
        if g in ESP_DE and p:
            alvos[r["ko"]].append((g, p, sc))
for ko in HEME:
    print("   %s %s: %d proteinas em %d genomas"
          % (ko, CURTO[ko], len(alvos[ko]), len(set(g for g, _, _ in alvos[ko]))))

precisa = set()
for ko in HEME:
    for g, p, _ in alvos[ko]:
        u = uid_de.get((g, p))
        if u:
            precisa.add(u)
print("   sequencias a buscar: %d" % len(precisa))

faa = os.path.join(RAIZ, "08_genomica", "unique.faa")
if not os.path.exists(faa):
    cand = glob.glob(os.path.join(RAIZ, "08_genomica", "*.faa"))
    if not cand:
        sys.exit("Nao achei unique.faa em 08_genomica.")
    faa = sorted(cand, key=os.path.getsize)[-1]
print("   fasta: %s" % os.path.basename(faa))
SEQ, nome, buf = {}, None, []
with open(faa) as fh:
    for linha in fh:
        if linha.startswith(">"):
            if nome in precisa:
                SEQ[nome] = "".join(buf)
            nome = linha[1:].split()[0]; buf = []
        else:
            buf.append(linha.strip())
if nome in precisa:
    SEQ[nome] = "".join(buf)
print("   sequencias lidas: %d de %d" % (len(SEQ), len(precisa)))
if len(SEQ) < 0.8 * len(precisa):
    sys.exit("Faltaram sequencias demais; confira se unique.faa casa com protein_map.")

def limpo(s):
    return "".join(ch if ch.isalnum() else "_" for ch in s)

# --------------------------------------------------------------- etapa 1
print("\n" + "=" * 70)
print("PREPARANDO AS SEQUENCIAS")
print("=" * 70)
GEN_DE_ROT, ARQS = {}, {}
for ko in HEME:
    gene = CURTO[ko]
    porgen = defaultdict(list)
    for g, p, sc in alvos[ko]:
        u = uid_de.get((g, p))
        if u and u in SEQ:
            porgen[g].append((sc, p, SEQ[u]))
    regs = []
    for g, lst in porgen.items():
        lst.sort(reverse=True)
        for k, (sc, p, s) in enumerate(lst):
            rot = "%s__%s%s" % (limpo(NOMES.get(GEN_DE[g], GEN_DE[g])),
                                limpo(g), "" if k == 0 else "_c%d" % (k + 1))
            regs.append((rot, s))
            GEN_DE_ROT[rot] = NOMES.get(GEN_DE[g], GEN_DE[g])
    fa = os.path.join(SAIDA, "%s.faa" % gene)
    with open(fa, "w") as fh:
        for rot, s in regs:
            fh.write(">%s\n%s\n" % (rot, s))
    ARQS[gene] = (fa, [r for r, _ in regs])
    extras = sum(1 for r, _ in regs if "_c" in r.rsplit("__", 1)[-1])
    print("   %-5s %4d sequencias (%d copias extras)" % (gene, len(regs), extras))

ref_nome = NOMES.get(REF, REF)
tab = {}

def ident_diamond():
    """identidade a partir do alinhamento par a par do DIAMOND.

    Uso o DIAMOND em vez do MAFFT aqui porque ele ja esta no pipeline deste
    projeto (foi com ele que saiu o AAI) e porque a etapa 1 nao precisa de um
    alinhamento multiplo: precisa so da identidade entre pares.
    """
    print("   identidade por DIAMOND --very-sensitive, cobertura minima 50%\n")
    for ko in HEME:
        gene = CURTO[ko]
        fa, _ = ARQS[gene]
        out = os.path.join(SAIDA, "%s.pid.tsv" % gene)
        if not os.path.exists(out) or os.path.getsize(out) == 0:
            db = os.path.join(SAIDA, gene)
            subprocess.run([DIAMOND, "makedb", "--in", fa, "-d", db, "--quiet"],
                           stderr=subprocess.DEVNULL)
            r = subprocess.run([DIAMOND, "blastp", "-q", fa, "-d", db + ".dmnd",
                                "-o", out, "--very-sensitive", "--quiet",
                                "--max-target-seqs", "2000", "-p", str(LINHAS),
                                "--outfmt", "6", "qseqid", "sseqid", "pident",
                                "qcovhsp"], stderr=subprocess.PIPE)
            if r.returncode != 0:
                print("      %s: diamond falhou: %s"
                      % (gene, r.stderr.decode()[:160]))
                continue
        vals = defaultdict(list)
        with open(out) as fh:
            for linha in fh:
                c = linha.rstrip("\n").split("\t")
                if len(c) < 4 or c[0] == c[1]:
                    continue
                try:
                    pid, cov = float(c[2]), float(c[3])
                except ValueError:
                    continue
                if cov < 50:
                    continue
                ga, gb = GEN_DE_ROT.get(c[0]), GEN_DE_ROT.get(c[1])
                if ga and gb == ref_nome and ga != ref_nome:
                    vals[ga].append(pid)
        for ge, v in vals.items():
            tab[(ge, gene)] = float(np.median(v)) / 100.0
        print("      %-5s %d generos comparados com %s" % (gene, len(vals), ref_nome))

def ident_mafft():
    print("   identidade por alinhamento multiplo do MAFFT\n")
    for ko in HEME:
        gene = CURTO[ko]
        fa, _ = ARQS[gene]
        al = os.path.join(SAIDA, "%s.aln" % gene)
        if not os.path.exists(al) or os.path.getsize(al) == 0:
            with open(al, "w") as saida_:
                r = subprocess.run([MAFFT, "--auto", "--quiet", "--thread",
                                    str(LINHAS), fa], stdout=saida_,
                                   stderr=subprocess.PIPE)
            if r.returncode != 0:
                print("      %s: mafft falhou" % gene); continue
        rots, seqs, cur = [], [], []
        with open(al) as fh:
            for linha in fh:
                if linha.startswith(">"):
                    if cur:
                        seqs.append("".join(cur))
                    rots.append(linha[1:].strip()); cur = []
                else:
                    cur.append(linha.strip())
        if cur:
            seqs.append("".join(cur))
        M = np.array([list(s.upper()) for s in seqs])
        idx_ref = [i for i, r in enumerate(rots) if GEN_DE_ROT.get(r) == ref_nome]
        for ge in set(GEN_DE_ROT.get(r) for r in rots):
            if not ge or ge == ref_nome:
                continue
            idx = [i for i, r in enumerate(rots) if GEN_DE_ROT.get(r) == ge]
            v = []
            for i in idx:
                for j in idx_ref:
                    ok = (M[i] != "-") & (M[j] != "-")
                    if ok.sum() >= 50:
                        v.append(float((M[i][ok] == M[j][ok]).mean()))
            if v:
                tab[(ge, gene)] = float(np.median(v))
        print("      %-5s alinhado, %d x %d" % ((gene,) + M.shape))

print("\n" + "=" * 70)
print("ETAPA 1: IDENTIDADE CONTRA %s" % ref_nome.upper())
print("=" * 70)
if DIAMOND:
    ident_diamond()
if not tab and MAFFT:
    if DIAMOND:
        print("\n   o diamond nao produziu nada; caindo para o mafft")
    ident_mafft()
if not tab:
    sys.exit("\nNem diamond nem mafft produziram identidade.  Sem isso nao ha\n"
             "etapa 1, e uma tabela vazia nao e um resultado.")
print("\n   %-16s %s" % ("genero", "  ".join("%-6s" % CURTO[k] for k in HEME)))
linhas = []
for ge in sorted(set(g for g, _ in tab)):
    cel = []
    for ko in HEME:
        v = tab.get((ge, CURTO[ko]))
        cel.append("%5.1f " % (100 * v) if v is not None else "  -   ")
    print("   %-16s %s" % (ge[:16], " ".join(cel)))
    linhas.append([ge] + ["%.1f" % (100 * tab[(ge, CURTO[k])])
                          if (ge, CURTO[k]) in tab else "" for k in HEME])

# cada gene dividido pela mediana da propria linha: e assim que um gene fora
# do lugar aparece.  Sem normalizar, hemB parece alto em todo mundo so porque
# porfobilinogenio sintase e uma proteina conservada.
print("\n   o mesmo, dividido pela mediana da propria linha")
print("   (um gene bem abaixo de 1,00 na sua linha e o sinal de parologia)\n")
print("   %-16s %s" % ("genero", "  ".join("%-6s" % CURTO[k] for k in HEME)))
for ge in sorted(set(g for g, _ in tab)):
    v = [tab[(ge, CURTO[k])] for k in HEME if (ge, CURTO[k]) in tab]
    if len(v) < 3:
        continue
    med = float(np.median(v))
    cel = []
    for ko in HEME:
        x = tab.get((ge, CURTO[ko]))
        cel.append("%5.2f " % (x / med) if x is not None and med else "  -   ")
    print("   %-16s %s" % (ge[:16], " ".join(cel)))
with open(os.path.join(SAIDA, "identidade.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genero"] + [CURTO[k] for k in HEME])
    for l in linhas:
        w.writerow(l)
print("\n   escrito: identidade.tsv")
print("\n   leitura: compare cada linha consigo mesma. Se num genero o hemB")
print("   cair muito abaixo dos outros cinco genes, aquele hemB provavelmente")
print("   nao e o mesmo gene. Se a linha inteira cair junto, e so distancia")
print("   filogenetica e nao diz nada sobre parologia.")

if SO_ID:
    print("\n   (etapa 2 pulada)")
    print("\nTERMINOU")
    sys.exit(0)

# --------------------------------------------------------------- etapa 2
print("\n" + "=" * 70)
print("ETAPA 2: ARVORE DE CADA GENE")
print("=" * 70)
for ko in HEME:
    gene = CURTO[ko]
    fa, _ = ARQS[gene]
    al = os.path.join(SAIDA, "%s.aln" % gene)
    # o alinhamento pode nao existir: quando a etapa 1 sai pelo DIAMOND o
    # mafft nunca roda.  Na primeira versao a etapa 2 so pulava, em silencio.
    if not os.path.exists(al) or os.path.getsize(al) == 0:
        print("   %s: alinhando com mafft..." % gene)
        with open(al, "w") as saida_:
            r = subprocess.run([MAFFT, "--auto", "--quiet", "--thread",
                                str(LINHAS), fa], stdout=saida_,
                               stderr=subprocess.PIPE)
        if r.returncode != 0:
            print("      mafft falhou: %s" % r.stderr.decode()[:160])
            continue
    tre = al + ".treefile"
    if os.path.exists(tre):
        print("   %s: arvore ja existia" % gene); continue
    print("   %s: rodando iqtree..." % gene)
    r = subprocess.run([IQ, "-s", al, "-m", "LG+F+G4", "-B", "1000",
                        "-T", str(LINHAS), "--quiet", "-redo"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print("      falhou: %s" % r.stdout.decode()[-300:])

def le_newick(txt):
    txt = txt.strip().rstrip(";")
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
    return no()

feitas = [CURTO[k] for k in HEME
          if os.path.exists(os.path.join(SAIDA, "%s.aln.treefile" % CURTO[k]))]
if not feitas:
    sys.exit("\nNenhuma arvore foi construida.  Tabela vazia nao e resultado:\n"
             "confira as mensagens do mafft e do iqtree acima.")
print("\n   arvores prontas: %s" % ", ".join(feitas))
print("\n   monofilia de cada genero em cada arvore de gene\n")
print("   %-16s %s" % ("genero", "  ".join("%-6s" % CURTO[k] for k in HEME)))
mono = {}
for ko in HEME:
    gene = CURTO[ko]
    tre = os.path.join(SAIDA, "%s.aln.treefile" % gene)
    if not os.path.exists(tre):
        continue
    T = le_newick(open(tre).read())
    nos = []
    def junta(n):
        for k in n["kids"]:
            junta(k)
        nos.append(n)
    junta(T)
    def pp(n):
        if not n["kids"]:
            return [n["nome"]]
        o = []
        for k in n["kids"]:
            o += pp(k)
        return o
    conj = {id(n): frozenset(pp(n)) for n in nos}
    pontas = pp(T)
    porgen = defaultdict(set)
    for p in pontas:
        porgen[p.split("__")[0]].add(p)
    for ge, s in porgen.items():
        mono[(ge, gene)] = any(conj[id(n)] == s for n in nos) or len(s) == 1
linhas = []
for ge in sorted(set(g for g, _ in mono)):
    cel = []
    for ko in HEME:
        v = mono.get((ge, CURTO[ko]))
        cel.append("%-6s" % ("sim" if v else ("NAO" if v is False else "-")))
    print("   %-16s %s" % (ge[:16], " ".join(cel)))
    linhas.append([ge] + ["sim" if mono.get((ge, CURTO[k])) else
                          ("nao" if (ge, CURTO[k]) in mono else "") for k in HEME])
with open(os.path.join(SAIDA, "monofilia_genes.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genero"] + [CURTO[k] for k in HEME])
    for l in linhas:
        w.writerow(l)
print("\n   escrito: monofilia_genes.tsv")
print("\n   leitura: um genero nao-monofiletico em UM gene, e monofiletico nos")
print("   outros cinco, e o padrao de parologia naquele gene. Nao-monofiletico")
print("   em todos aponta para o alinhamento ou para a propria linhagem.")
print("   As arvores estao em %s, para olhar as que destoarem." % SAIDA)
print("\nTERMINOU")
