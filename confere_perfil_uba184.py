#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
confere_perfil_uba184.py  (versao corrigida)

Conserta tres defeitos da versao anterior:

1. CATALOGO. A busca por um arquivo chamado ko_list achava o primeiro que
   aparecesse - inclusive um subconjunto de 76 KOs de outro projeto. Agora
   todos os candidatos sao listados com o tamanho, e so e aceito um catalogo
   com pelo menos MIN_CATALOGO entradas.

2. MAPA DE PROTEINAS. O protein_map.tsv e genoma / proteina / id_unico, sem
   cabecalho. A versao anterior lia na ordem trocada e ainda descartava a
   primeira linha de dados, o que fazia todo acerto do hmmsearch ser jogado
   fora em silencio. Agora o mapa e montado nas duas direcoes, e o nome que
   vier do hmmsearch e procurado em ambas.

3. CONTROLE POSITIVO. Um gene presente em 64 especies voltou como ausente e
   isso virou tabela. Agora, antes de escrever qualquer coisa, a re-busca tem
   de recuperar os genes que ja eram conhecidos acima do limiar. Se nao
   recuperar, o script PARA e diz que o mapeamento esta errado.

COMO RODAR
    python3 confere_perfil_uba184.py
    python3 confere_perfil_uba184.py --kofam /caminho/do/kofam

A pasta do KOfam deve ter o ko_list e a pasta profiles dentro.
Apaga o cache da busca antiga sozinho quando o conjunto de perfis muda.
"""

import os, sys, csv, gzip, re, zipfile, subprocess, shutil, glob
from collections import defaultdict, Counter

JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
AMB_MINA = "acid mine / tailings"
RAZAO_SIM, RAZAO_DUV = 1.00, 0.50
MIN_CATALOGO = 5000          # abaixo disso nao e o catalogo do KOfam
RECUPERA_MIN = 0.80          # fracao dos genes conhecidos que a re-busca deve reencontrar

CRITICOS = {
 "Oxidase terminal: citocromo c oxidase aa3":
   ["K02274","K02275","K02276","K02277"],
 "Oxidase terminal: citocromo bd":
   ["K00425","K00426","K22501"],
 "Oxidase terminal: citocromo bo3 e cbb3":
   ["K02297","K02298","K02299","K02300","K00404","K00405","K00406","K00407"],
 "Complexo III (bc1)":
   ["K00411","K00412","K00413"],
 "Complexo I: modulo catalitico":
   ["K00330","K00331","K00332","K00333","K00334","K00335","K00336","K00337",
    "K00338","K00339"],
 "Arquelo: filamento e motor":
   ["K07325","K07326","K07327","K07328","K07329","K07330","K07331","K07332",
    "K07333","K07991"],
 "Flagelo bacteriano (controle negativo)":
   ["K02406","K02556","K02557"],
 "Quimiotaxia":
   ["K03406","K03407","K03408","K03409","K03410","K03411","K03412","K03413",
    "K03414","K03415","K11355"],
 "Hidrogenase de NiFe":
   ["K06281","K06282","K00436","K00437","K05922","K05927","K18005","K18006",
    "K18007","K14126","K14127","K14128"],
 "Hidrogenase de FeFe":
   ["K00532","K00533","K00534","K17997"],
 "Maturacao de hidrogenase (Hyp)":
   ["K04651","K04652","K04653","K04654","K04655","K04656"],
 "Hidrogenase-4 / formato-hidrogenliase":
   ["K12136","K12137","K12138","K12139","K12140","K12141","K12142","K12143",
    "K12144"],
 "Enxofre: sistema Sox":
   ["K17222","K17223","K17224","K17225","K17226","K17227"],
 "Enxofre: reducao dissimilatoria (Dsr)":
   ["K11180","K11181","K16952"],
 "Enxofre: Apr e Sat":
   ["K00394","K00395","K00958"],
 "Enxofre: sHdr e Sqr":
   ["K28385","K28386","K28387","K17218"],
 "ATP sintase tipo F (controle negativo)":
   ["K02111","K02112","K02113","K02114","K02115"],
 "ATP sintase de arqueia (controle positivo)":
   ["K02117","K02118","K02119","K02120","K02123"],
}
PAL_HIDROGENASE = re.compile(r"(?<![A-Za-z])hydrogenase", re.I)

KOFAM_ARG = None
for i, a in enumerate(sys.argv):
    if a == "--kofam" and i + 1 < len(sys.argv):
        KOFAM_ARG = os.path.abspath(os.path.expanduser(sys.argv[i + 1]))

# --------------------------------------------------------------- pasta
def achar_raiz():
    alvos = ("08_genomica", "10_arvore_final")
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
        if all(os.path.isdir(os.path.join(c, a)) for a in alvos):
            return c
    sys.exit("Nao achei a pasta UBA184 (com 08_genomica e 10_arvore_final dentro).")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)

def escolher_saida():
    for base, fora in ((RAIZ, False), (os.path.abspath(os.getcwd()), True)):
        alvo = os.path.join(base, "16_confere_perfil")
        try:
            os.makedirs(os.path.join(alvo, ".parcial"), exist_ok=True)
            t = os.path.join(alvo, ".teste")
            open(t, "w").write("ok"); os.remove(t)
            if fora:
                print("   aviso: gravando fora do projeto, que nao aceita escrita")
            return alvo
        except OSError as e:
            print("   nao da para gravar em %s (%s)" % (alvo, e.strerror or e))
    sys.exit("Nao consegui gravar em lugar nenhum.")

SAIDA = escolher_saida()
PARCIAL = os.path.join(SAIDA, ".parcial")
print("saida:", SAIDA)

def caminho(*p):
    f = os.path.join(RAIZ, *p)
    if not os.path.exists(f):
        sys.exit("Falta o arquivo: %s" % f)
    return f

def conta_entradas(ko_list):
    abrir = gzip.open if ko_list.endswith(".gz") else open
    try:
        with abrir(ko_list, "rt") as fh:
            return max(0, sum(1 for _ in fh) - 1)
    except OSError:
        return 0

# --------------------------------------------------------------- KOfam
print("\n== procurando o KOfam")
cands = []
if KOFAM_ARG:
    cands.append(KOFAM_ARG)
bases = [RAIZ, os.path.dirname(RAIZ), os.path.expanduser("~"),
         os.path.join(os.path.expanduser("~"), "Downloads"),
         os.path.join(os.path.expanduser("~"), "db"),
         os.path.join(os.path.expanduser("~"), "bancos")]
vistos = set()
for base in bases:
    if not base or not os.path.isdir(base) or base in vistos:
        continue
    vistos.add(base)
    prof0 = base.rstrip(os.sep).count(os.sep)
    for raiz, subdirs, arqs in os.walk(base):
        if raiz.count(os.sep) - prof0 > 6:
            subdirs[:] = []
            continue
        subdirs[:] = [s for s in subdirs if not s.startswith(".")]
        if "ko_list" in arqs or "ko_list.gz" in arqs:
            cands.append(raiz)
KOFAM, melhores = None, []
for c in dict.fromkeys(cands):
    kl = next((os.path.join(c, n) for n in ("ko_list", "ko_list.gz")
               if os.path.exists(os.path.join(c, n))), None)
    if not kl:
        continue
    n = conta_entradas(kl)
    pf = os.path.join(c, "profiles")
    nh = len(glob.glob(os.path.join(pf, "K*.hmm"))) if os.path.isdir(pf) else 0
    melhores.append((n, nh, c))
    print("   candidato: %-58s %6d KOs, %6d perfis" % (c, n, nh))
melhores.sort(reverse=True)
for n, nh, c in melhores:
    if n >= MIN_CATALOGO:
        KOFAM = c
        break
if KOFAM:
    print("   usando: %s" % KOFAM)
else:
    print("   NENHUM catalogo com pelo menos %d entradas." % MIN_CATALOGO)
    print("   Se o KOfam completo estiver em outro lugar, rode de novo com:")
    print("      python3 confere_perfil_uba184.py --kofam /caminho/do/kofam")

CATALOGO, LIMIAR, DEFINICAO = set(), {}, {}
if KOFAM:
    kl = next(os.path.join(KOFAM, n) for n in ("ko_list", "ko_list.gz")
              if os.path.exists(os.path.join(KOFAM, n)))
    abrir = gzip.open if kl.endswith(".gz") else open
    with abrir(kl, "rt") as fh:
        rd = csv.reader(fh, delimiter="\t")
        cab = next(rd)
        it = cab.index("threshold") if "threshold" in cab else 1
        for r in rd:
            if not r:
                continue
            CATALOGO.add(r[0]); DEFINICAO[r[0]] = r[-1]
            try:
                LIMIAR[r[0]] = float(r[it])
            except (ValueError, IndexError):
                pass
    print("   catalogo: %d KOs (%d com limiar)" % (len(CATALOGO), len(LIMIAR)))

# --------------------------------------------------------------- dados
print("\n== lendo as entradas do projeto")
with open(caminho("10_arvore_final", "final_tips.tsv")) as fh:
    tips = [r for r in csv.DictReader(fh, delimiter="\t") if r["gtdb_species"] != "outgroup"]
GEN = {r["gtdb_species"]: r["gtdb_genus"] for r in tips}
AMB = {r["gtdb_species"]: r["main_environment"] for r in tips}
with open(caminho("08_genomica", "genome_features.tsv")) as fh:
    gfeat = list(csv.DictReader(fh, delimiter="\t"))
genomas = defaultdict(list)
for r in gfeat:
    genomas[r["species"]].append(r["genome"])
a, b = JUNTAR
if b in genomas:
    genomas[a] = sorted(set(genomas[a]) | set(genomas.pop(b)))
    GEN.pop(b, None); AMB.pop(b, None)
ESPECIES = [s for s in GEN if s in genomas]
with open(caminho("08_genomica", "ko_names.tsv")) as fh:
    linhas = list(csv.reader(fh, delimiter="\t"))
ic = {c: i for i, c in enumerate(linhas[0])}
ENCONTRADOS = {r[ic["ko"]]: r[ic["definition"]] for r in linhas[1:] if r}
LIMIAR_ENC = {}
for r in linhas[1:]:
    if r:
        try:
            LIMIAR_ENC[r[ic["ko"]]] = float(r[ic["threshold"]])
        except (ValueError, KeyError, IndexError):
            pass
tem = defaultdict(set)
with gzip.open(caminho("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        tem[r["ko"]].add(r["genome"])
print("   especies: %d | genomas: %d | KOs encontrados: %d"
      % (len(ESPECIES), len(gfeat), len(ENCONTRADOS)))
DEF = dict(ENCONTRADOS); DEF.update(DEFINICAO)       # a definicao de onde houver
LIM = dict(LIMIAR_ENC); LIM.update(LIMIAR)

def presente(ko, sp):
    gl = genomas[sp]
    return sum(1 for g in gl if g in tem[ko]) * 2 >= len(gl)

GENEROS = sorted(set(GEN.values()))
esp_do_genero = defaultdict(list)
for s in ESPECIES:
    esp_do_genero[GEN[s]].append(s)
consultados = sorted({k for kos in CRITICOS.values() for k in kos})

# --------------------------------------------------------------- 1) catalogo
print("\n== 1) ausencia real ou identificador invalido")
cont = Counter()
with open(os.path.join(SAIDA, "catalogo_ausencias.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["ko", "existe_no_kofam", "definicao", "especies_com_o_gene", "veredito"])
    for ko in consultados:
        existe = (ko in CATALOGO) if CATALOGO else (True if ko in ENCONTRADOS else None)
        n = sum(1 for s in ESPECIES if presente(ko, s))
        if existe is False:
            v = "identificador invalido: nao existe no KOfam"
        elif n > 0:
            v = "presente"
        elif existe is True:
            v = "AUSENTE: o KO existe e nenhuma especie o tem acima do limiar"
        else:
            v = "ausente da tabela; sem catalogo nao da para saber se o KO existe"
        cont[v.split(":")[0]] += 1
        w.writerow([ko, {True: "sim", False: "nao", None: "?"}[existe],
                    DEF.get(ko, ""), n, v])
for k, v in cont.most_common():
    print("   %-56s %d" % (k, v))

# --------------------------------------------------------------- 2) hidrogenases
print("\n== 2) hidrogenases")
hidro = sorted({k for k, d in DEF.items() if PAL_HIDROGENASE.search(d or "")}
               | set(CRITICOS["Hidrogenase de NiFe"]) | set(CRITICOS["Hidrogenase de FeFe"])
               | set(CRITICOS["Maturacao de hidrogenase (Hyp)"])
               | set(CRITICOS["Hidrogenase-4 / formato-hidrogenliase"]))
with open(os.path.join(SAIDA, "hidrogenases.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["ko", "definicao", "especies", "de_mina"]
               + ["%s (%d)" % (g, len(esp_do_genero[g])) for g in GENEROS])
    for ko in hidro:
        n = sum(1 for s in ESPECIES if presente(ko, s))
        if not n:
            continue
        nm = sum(1 for s in ESPECIES if presente(ko, s) and AMB.get(s) == AMB_MINA)
        w.writerow([ko, DEF.get(ko, ""), n, nm]
                   + [sum(1 for s in esp_do_genero[g] if presente(ko, s)) for g in GENEROS])
        print("     %-8s %3d/%d especies (%2d de mina)  %s"
              % (ko, n, len(ESPECIES), nm, (DEF.get(ko) or "")[:48]))

# --------------------------------------------------------------- 3) re-busca
print("\n== 3) re-busca sem limiar")
hmmsearch = shutil.which("hmmsearch")
FAA = os.path.join(RAIZ, "08_genomica", "unique.faa")
MAPA = os.path.join(RAIZ, "08_genomica", "protein_map.tsv")
PROFILES = os.path.join(KOFAM, "profiles") if KOFAM else None
faltou = []
if not hmmsearch:
    faltou.append("o hmmsearch nao esta no PATH")
if not PROFILES or not os.path.isdir(PROFILES):
    faltou.append("nao achei a pasta profiles de um KOfam completo")
if not os.path.exists(FAA):
    faltou.append("nao achei 08_genomica/unique.faa")
if not os.path.exists(MAPA):
    faltou.append("nao achei 08_genomica/protein_map.tsv")

if faltou:
    print("   o passo 3 nao roda:")
    for f in faltou:
        print("     - " + f)
else:
    # --- mapa nas duas direcoes, sem pular linha
    map_prot, map_uid = defaultdict(set), defaultdict(set)
    with open(MAPA) as fh:
        for linha in fh:
            c = linha.rstrip("\n").split("\t")
            if len(c) < 2 or c[0].lower() in ("genome", "genoma", "accession"):
                continue
            map_prot[c[1]].add(c[0])
            if len(c) >= 3:
                map_uid[c[2]].add(c[0])
    print("   mapa: %d proteinas, %d ids unicos" % (len(map_prot), len(map_uid)))

    alvos = [k for k in consultados if k in LIM
             and os.path.exists(os.path.join(PROFILES, k + ".hmm"))]
    sem_perfil = [k for k in consultados if k not in alvos]
    print("   %d KOs a re-buscar | %d sem perfil ou sem limiar" % (len(alvos), len(sem_perfil)))
    if sem_perfil:
        print("     sem perfil: %s" % ", ".join(sem_perfil[:12])
              + (" ..." if len(sem_perfil) > 12 else ""))

    marca = os.path.join(PARCIAL, "alvos_%d.hmm" % len(alvos))
    tbl = marca[:-4] + ".tbl"
    for velho in glob.glob(os.path.join(PARCIAL, "alvos*.hmm")) + \
                 glob.glob(os.path.join(PARCIAL, "alvos*.tbl*")):
        if not velho.startswith(marca[:-4]):
            os.remove(velho)          # cache de um conjunto de perfis diferente
    if not os.path.exists(marca):
        with open(marca, "w") as out:
            for ko in alvos:
                out.write(open(os.path.join(PROFILES, ko + ".hmm")).read())
    if not os.path.exists(tbl):
        cmd = [hmmsearch, "--cpu", str(max(1, (os.cpu_count() or 2) - 1)),
               "-T", "5", "--domT", "5", "--tblout", tbl, "-o", os.devnull, marca, FAA]
        print("   rodando o hmmsearch (pode levar bastante) ...", flush=True)
        subprocess.run(cmd, check=True)

    melhor = defaultdict(float)
    nlinhas = 0
    with open(tbl) as fh:
        for linha in fh:
            if linha.startswith("#"):
                continue
            c = linha.split()
            if len(c) < 6:
                continue
            nlinhas += 1
            alvo_nome, ko, score = c[0], c[2].split(".")[0], float(c[5])
            lim = LIM.get(ko, 0.0)
            if lim <= 0:
                continue
            gs = map_uid.get(alvo_nome) or map_prot.get(alvo_nome) or set()
            r = score / lim
            for g in gs:
                if r > melhor[(ko, g)]:
                    melhor[(ko, g)] = r
    print("   acertos lidos: %d | pares KO-genoma com acerto: %d" % (nlinhas, len(melhor)))

    def estado(ko, sp):
        c = Counter()
        for g in genomas[sp]:
            r = melhor.get((ko, g), 0.0)
            c["sim" if r >= RAZAO_SIM else ("duv" if r >= RAZAO_DUV else "nao")] += 1
        m = max(c.values()); v = [k for k, x in c.items() if x == m]
        return v[0] if len(v) == 1 else "duv"

    # --- CONTROLE POSITIVO: a re-busca tem de reencontrar o que ja era conhecido
    print("\n   controle positivo (a re-busca tem de recuperar o que ja se sabia):")
    falhou = []
    for ko in alvos:
        antes = sum(1 for s in ESPECIES if presente(ko, s))
        if antes < 5:
            continue
        agora = sum(1 for s in ESPECIES if estado(ko, s) == "sim")
        ok = agora >= antes * RECUPERA_MIN
        print("     %-8s antes %2d -> agora %2d  %s" % (ko, antes, agora, "ok" if ok else "FALHOU"))
        if not ok:
            falhou.append(ko)
    if falhou:
        print("\n   A RE-BUSCA ESTA ERRADA: %s nao foram recuperados." % ", ".join(falhou))
        print("   Uma busca sem limiar so pode achar mais, nunca menos, entao o problema")
        print("   esta em ligar os acertos aos genomas. Nenhuma tabela foi escrita.")
        print("   Me mande estas duas linhas:")
        print("      head -3 %s | tail -1" % tbl)
        print("      head -2 %s" % MAPA)
    else:
        with open(os.path.join(SAIDA, "rebusca_sem_limiar.tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["sistema", "ko", "definicao", "especies_antes",
                        "mina_sim/duvida/nao", "outras_sim/duvida/nao", "veredito"])
            for sistema, kos in CRITICOS.items():
                for ko in kos:
                    if ko not in alvos:
                        continue
                    mi = Counter(estado(ko, s) for s in ESPECIES if AMB.get(s) == AMB_MINA)
                    ou = Counter(estado(ko, s) for s in ESPECIES if AMB.get(s) != AMB_MINA)
                    sim, duv = mi["sim"] + ou["sim"], mi["duv"] + ou["duv"]
                    v = ("ausente mesmo sem limiar" if sim == 0 and duv == 0 else
                         "so copias duvidosas: provavel versao divergente" if sim == 0 else
                         "presente")
                    w.writerow([sistema, ko, DEF.get(ko, ""),
                                sum(1 for s in ESPECIES if presente(ko, s)),
                                "%d/%d/%d" % (mi["sim"], mi["duv"], mi["nao"]),
                                "%d/%d/%d" % (ou["sim"], ou["duv"], ou["nao"]), v])
        print("\n   " + "-" * 66)
        print("   O QUE MUDA QUANDO O LIMIAR SAI")
        print("   " + "-" * 66)
        for sistema, kos in CRITICOS.items():
            ks = [k for k in kos if k in alvos]
            if not ks:
                continue
            print("\n   %s" % sistema)
            for ko in ks:
                mi = Counter(estado(ko, s) for s in ESPECIES if AMB.get(s) == AMB_MINA)
                ou = Counter(estado(ko, s) for s in ESPECIES if AMB.get(s) != AMB_MINA)
                antes = sum(1 for s in ESPECIES if presente(ko, s))
                print("     %-8s antes %2d/%d | mina %2d/%2d/%2d | outras %2d/%2d/%2d  %s"
                      % (ko, antes, len(ESPECIES), mi["sim"], mi["duv"], mi["nao"],
                         ou["sim"], ou["duv"], ou["nao"], (DEF.get(ko) or "")[:30]))

alvo_zip = os.path.join(SAIDA, "confere_perfil_uba184.zip")
with zipfile.ZipFile(alvo_zip, "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(SAIDA)):
        if f.endswith(".tsv"):
            z.write(os.path.join(SAIDA, f), f)
print("\narquivos em %s" % SAIDA)
print("pacote: %s" % alvo_zip)
print("\nTERMINOU")
