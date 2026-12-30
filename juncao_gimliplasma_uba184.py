#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
juncao_gimliplasma_uba184.py

Junta as duas especies de Gimliplasma que o ANI funde (JAJYEA01 sp021796385 e
sp021832495, 96,53% de ANI com 78% de fracao alinhada) e refaz na sua maquina
TODO o teste filogenetico de associacao dos genes com as minas, nas duas versoes:

    81 especies (como esta hoje)  e  80 especies (com as duas juntas)

Refaz tambem a verificacao de limiar dos KOs re-buscados, sob as duas regras de
pontuacao (duvida = dado faltante; duvida = presente).

Nada depende de resultado calculado fora daqui: o script le apenas os arquivos
brutos das etapas anteriores e recalcula tudo.

ENTRADAS (procuradas automaticamente dentro da pasta UBA184)
    08_genomica/ko_hits.tsv.gz
    08_genomica/genome_features.tsv
    08_genomica/ko_names.tsv
    09_limiar/scores.tsv
    10_arvore_final/final.treefile
    10_arvore_final/final_tips.tsv

SAIDAS
    14_juncao/teste_mina_81.tsv
    14_juncao/teste_mina_80.tsv
    14_juncao/comparacao_81_vs_80.tsv
    14_juncao/verificacao_limiar_81.tsv
    14_juncao/verificacao_limiar_80.tsv
    14_juncao/juncao_gimliplasma_uba184.zip

COMO RODAR
    python3 juncao_gimliplasma_uba184.py

Precisa so do numpy. O script e retomavel: se for interrompido, rode de novo e
ele continua de onde parou (guarda o progresso em 14_juncao/.parcial/).
"""

import os, sys, re, csv, gzip, io, time, zipfile, math
from collections import defaultdict, Counter

# ----------------------------------------------------------------- dependencias
try:
    import numpy as np
except ImportError:
    sys.exit("Falta o numpy.  Instale com:  pip3 install --user numpy scipy")
# o ajuste de dois parametros vai por um Nelder-Mead proprio, logo abaixo:
# assim o script nao depende do scipy.

# ----------------------------------------------------------------- parametros
NSIM       = 500_000       # simulacoes por gene, como nas rodadas anteriores
CHUNK      = 100_000       # simulacoes por lote (controla a memoria)
MIN_LADO   = 5             # gene testavel: >=5 especies presentes e >=5 ausentes
SEMENTE    = 20261230
RAZAO_SIM  = 1.00          # presente: melhor acerto com razao >= 1 (acima do limiar)
RAZAO_DUV  = 0.50          # duvida: 0,50 <= razao < 1,00 ;  ausente: < 0,50
JUNTAR     = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")  # a 1a fica como representante

AMB_MINA   = "acid mine / tailings"
AMB_TERMAL = "hot spring / geothermal"

# ----------------------------------------------------------------- achar a pasta
def achar_raiz():
    alvos = ("08_genomica", "10_arvore_final")
    cands = []
    aqui = os.path.abspath(os.getcwd())
    # a propria pasta e os pais
    d = aqui
    while True:
        cands.append(d)
        cands.append(os.path.join(d, "UBA184"))
        pai = os.path.dirname(d)
        if pai == d:
            break
        d = pai
    # lugares comuns
    casa = os.path.expanduser("~")
    for base in (os.path.join(casa, "Downloads"), casa, "/media", "/mnt", "/run/media"):
        if not os.path.isdir(base):
            continue
        cands.append(os.path.join(base, "UBA184"))
        try:
            for n1 in sorted(os.listdir(base))[:40]:
                p1 = os.path.join(base, n1)
                if not os.path.isdir(p1):
                    continue
                cands.append(os.path.join(p1, "UBA184"))
                try:
                    for n2 in sorted(os.listdir(p1))[:40]:
                        cands.append(os.path.join(p1, n2, "UBA184"))
                except OSError:
                    pass
        except OSError:
            pass
    vistos = set()
    for c in cands:
        c = os.path.abspath(c)
        if c in vistos:
            continue
        vistos.add(c)
        if all(os.path.isdir(os.path.join(c, a)) for a in alvos):
            return c
    sys.exit("Nao achei a pasta UBA184 (com 08_genomica e 10_arvore_final dentro).\n"
             "Rode o script de dentro dela, ou de onde ela esteja visivel.")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)

def escolher_saida():
    """grava na pasta do projeto se der; senao, de onde o script foi rodado"""
    for base, obs in ((RAIZ, ""), (os.path.abspath(os.getcwd()), " (o projeto nao aceita escrita)")):
        alvo = os.path.join(base, "14_juncao")
        try:
            os.makedirs(os.path.join(alvo, ".parcial"), exist_ok=True)
            t = os.path.join(alvo, ".teste_escrita")
            with open(t, "w") as fh:
                fh.write("ok")
            os.remove(t)
            if obs:
                print("   aviso: gravando fora do projeto%s" % obs)
            return alvo
        except OSError as e:
            print("   nao da para gravar em %s (%s)" % (alvo, e.strerror or e))
    sys.exit("Nao consegui gravar nem na pasta do projeto nem no diretorio atual.\n"
             "Rode o script de uma pasta onde voce possa escrever, por exemplo ~/Downloads.")

SAIDA = escolher_saida()
PARCIAL = os.path.join(SAIDA, ".parcial")
print("saida:", SAIDA)

def caminho(*p):
    f = os.path.join(RAIZ, *p)
    if not os.path.exists(f):
        sys.exit("Falta o arquivo: %s" % f)
    return f

# ----------------------------------------------------------------- ler entradas
print("\n== lendo as entradas")

with open(caminho("10_arvore_final", "final_tips.tsv")) as fh:
    tips_todas = list(csv.DictReader(fh, delimiter="\t"))
SP = {r["tip"]: r for r in tips_todas if r["gtdb_species"] != "outgroup"}
PONTAS = list(SP)
print("   pontas do grupo interno:", len(PONTAS))

with open(caminho("08_genomica", "genome_features.tsv")) as fh:
    gfeat = list(csv.DictReader(fh, delimiter="\t"))
genomas_da_especie = defaultdict(list)
for r in gfeat:
    genomas_da_especie[r["species"]].append(r["genome"])
print("   genomas:", len(gfeat), "| especies:", len(genomas_da_especie))

razao_max = defaultdict(float)          # (ko, genoma) -> melhor razao vista
genomas_do_ko = defaultdict(set)        # ko -> genomas com acerto acima do limiar
with gzip.open(caminho("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        genomas_do_ko[r["ko"]].add(r["genome"])
        try:
            v = float(r["ratio"])
        except (TypeError, ValueError):
            v = 1.0
        ch = (r["ko"], r["genome"])
        if v > razao_max[ch]:
            razao_max[ch] = v
print("   KOs com pelo menos um acerto:", len(genomas_do_ko))

with open(caminho("08_genomica", "ko_names.tsv")) as fh:
    linhas = list(csv.reader(fh, delimiter="\t"))
icab = {c: i for i, c in enumerate(linhas[0])}
NOME_KO = {r[icab["ko"]]: r[icab["definition"]] for r in linhas[1:] if r}

KOS_LIMIAR = set()
arq_scores = os.path.join(RAIZ, "09_limiar", "scores.tsv")
if os.path.exists(arq_scores):
    with open(arq_scores) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            KOS_LIMIAR.add(r["ko"])
            try:
                v = float(r["ratio"])
            except (TypeError, ValueError):
                continue
            ch = (r["ko"], r["genome"])
            if v > razao_max[ch]:
                razao_max[ch] = v
    print("   KOs re-buscados sem limiar:", len(KOS_LIMIAR))
else:
    print("   aviso: 09_limiar/scores.tsv nao encontrado; a verificacao de limiar fica de fora")

# ----------------------------------------------------------------- arvore
def ler_newick(s):
    s = s.strip().rstrip(";")
    i = 0
    def no():
        nonlocal i
        filhos = []
        if s[i] == "(":
            i += 1
            while True:
                filhos.append(no())
                if s[i] == ",":
                    i += 1
                else:
                    i += 1
                    break
        m = re.match(r"([^,():]*)(?::([-\d.eE+]+))?", s[i:])
        rot, c = m.group(1), m.group(2)
        i += m.end()
        return {"rot": rot, "bl": float(c) if c else 0.0, "filhos": filhos}
    return no()

with open(caminho("10_arvore_final", "final.treefile")) as fh:
    ARV = ler_newick(fh.read())

def folhas(n):
    return [n["rot"]] if not n["filhos"] else [x for k in n["filhos"] for x in folhas(k)]

def achar_no(n, alvo):
    if set(folhas(n)) == alvo:
        return n
    for k in n["filhos"]:
        if alvo <= set(folhas(k)):
            r = achar_no(k, alvo)
            if r is not None:
                return r
    return None

TODAS_FOLHAS = set(folhas(ARV))
NO_INTERNO = achar_no(ARV, set(PONTAS))
if NO_INTERNO is None:
    sys.exit("O grupo interno nao forma um clado na arvore principal; confira final_tips.tsv.")

def biparticoes(n, saida):
    if not n["filhos"]:
        return frozenset([n["rot"]])
    s = frozenset().union(*[biparticoes(k, saida) for k in n["filhos"]])
    saida.add(s)
    saida.add(frozenset(TODAS_FOLHAS - s))
    return s
BIP = set(); biparticoes(ARV, BIP)

# ----------------------------------------------------------------- categorias
MINA   = {t for t, r in SP.items() if r["main_environment"] == AMB_MINA}
TERMAL = {t for t, r in SP.items() if r["main_environment"] == AMB_TERMAL}
GENERO = defaultdict(list)
for t, r in SP.items():
    GENERO[r["gtdb_genus"]].append(t)
LUTA = set(GENERO.get("Lutacidiplasma", []))

# o ramo so de mina: a maior biparticao do grupo interno formada so por especies de mina
cands = [s & set(PONTAS) for s in BIP]
cands = [s for s in cands if len(s) >= 3 and s <= MINA]
if not cands:
    sys.exit("Nao achei na arvore um ramo formado so por especies de mina.")
RAMO = max(cands, key=len)
print("\n== categorias")
print("   mina %d | termal %d | Lutacidiplasma %d" % (len(MINA), len(TERMAL), len(LUTA)))
print("   ramo so de mina: %d especies %s" % (len(RAMO), dict(Counter(SP[t]["gtdb_genus"] for t in RAMO))))

ESPECIE_DA_PONTA = {t: SP[t]["gtdb_species"] for t in PONTAS}
PONTA_DA_ESPECIE = {v: k for k, v in ESPECIE_DA_PONTA.items()}
for e in JUNTAR:
    if e not in PONTA_DA_ESPECIE:
        sys.exit("A especie %r nao esta entre as pontas; confira o nome." % e)
MANTIDA, REMOVIDA = JUNTAR
PONTA_REMOVIDA = PONTA_DA_ESPECIE[REMOVIDA]
print("   juncao: %s  +  %s" % (JUNTAR[0], JUNTAR[1]))
print("   representante mantido: %s (ponta %s)" % (MANTIDA, PONTA_DA_ESPECIE[MANTIDA]))
print("   ponta retirada da arvore: %s" % PONTA_REMOVIDA)

# ----------------------------------------------------------------- presenca
def mapa_genomas(juntar):
    g = {sp: list(gl) for sp, gl in genomas_da_especie.items()}
    if juntar:
        g[MANTIDA] = sorted(set(g.get(MANTIDA, [])) | set(g.get(REMOVIDA, [])))
        g.pop(REMOVIDA, None)
    return g

def presenca_por_especie(gmap, especies):
    """presente na especie se pelo menos metade dos seus genomas tem o gene"""
    saida = {}
    for ko, gs in genomas_do_ko.items():
        s = set()
        for sp in especies:
            gl = gmap[sp]
            if sum(1 for x in gl if x in gs) * 2 >= len(gl):
                s.add(sp)
        saida[ko] = s
    return saida

def estado_por_especie(gmap, especies, ko):
    """3 estados a partir da melhor razao: 1 presente, 0 ausente, -1 duvida"""
    saida = {}
    for sp in especies:
        gl = gmap[sp]
        c = Counter()
        for g in gl:
            r = razao_max.get((ko, g), 0.0)
            c["sim" if r >= RAZAO_SIM else ("duv" if r >= RAZAO_DUV else "nao")] += 1
        melhor = max(c.values())
        vencedores = [k for k, v in c.items() if v == melhor]
        v = vencedores[0] if len(vencedores) == 1 else "duv"
        saida[sp] = 1 if v == "sim" else (0 if v == "nao" else -1)
    return saida

# ----------------------------------------------------------------- modelo Mk
def achatar(no_raiz, pontas_usadas):
    """devolve (pai, comprimento, indice das pontas na ordem de pontas_usadas)"""
    pai = [-1]; bl = [0.0]; rot = [None]; pilha = [(no_raiz, 0)]
    while pilha:
        nd, idx = pilha.pop()
        for k in nd["filhos"]:
            pai.append(idx); bl.append(k["bl"])
            rot.append(k["rot"] if not k["filhos"] else None)
            pilha.append((k, len(pai) - 1))
    # podar as pontas que nao entram
    manter = set(pontas_usadas)
    vivo = [False] * len(pai)
    for i, r in enumerate(rot):
        if r in manter:
            vivo[i] = True
            j = pai[i]
            while j >= 0 and not vivo[j]:
                vivo[j] = True
                j = pai[j]
    # colapsar nos de um filho so
    filhos = defaultdict(list)
    for i in range(1, len(pai)):
        if vivo[i]:
            filhos[pai[i]].append(i)
    novo_pai = {}; novo_bl = {}
    def desce(i, pai_novo, acum):
        fs = [c for c in filhos[i] if vivo[c]]
        if rot[i] in manter:
            novo_pai[i] = pai_novo; novo_bl[i] = acum + bl[i]
            return
        if len(fs) == 1 and i != 0:
            desce(fs[0], pai_novo, acum + bl[i]); return
        if i != 0:
            novo_pai[i] = pai_novo; novo_bl[i] = acum + bl[i]
            pai_novo = i; acum = 0.0
        else:
            novo_pai[i] = -1; novo_bl[i] = 0.0
            pai_novo = 0; acum = 0.0
        for c in fs:
            desce(c, pai_novo, acum)
    desce(0, -1, 0.0)
    ordem = sorted(novo_pai, key=lambda i: (novo_pai[i] if novo_pai[i] >= 0 else -1, i))
    # renumerar em pre-ordem
    mapa = {}; seq = []
    def pre(i):
        mapa[i] = len(seq); seq.append(i)
        for c in sorted([x for x in novo_pai if novo_pai[x] == i]):
            pre(c)
    pre(0)
    P = np.array([-1 if novo_pai[i] < 0 else mapa[novo_pai[i]] for i in seq])
    B = np.array([novo_bl[i] for i in seq], dtype=float)
    R = [rot[i] if rot[i] in manter else None for i in seq]
    idx_ponta = {R[i]: i for i in range(len(R)) if R[i]}
    faltam = manter - set(idx_ponta)
    if faltam:
        sys.exit("Pontas perdidas ao podar a arvore: %s" % sorted(faltam)[:5])
    return P, B, R, [idx_ponta[t] for t in pontas_usadas]

def prob(q01, q10, t):
    S = q01 + q10
    p1 = q01 / S; p0 = q10 / S
    e = np.exp(-S * t)
    return p1 * (1 - e), p1 + p0 * e      # P(0->1), P(1->1)

def monta_ordem(P):
    filhos = defaultdict(list)
    for i in range(1, len(P)):
        filhos[P[i]].append(i)
    post = []; pilha = [0]
    while pilha:
        i = pilha.pop(); post.append(i); pilha.extend(filhos[i])
    return filhos, post[::-1]

def neg_lnL(th, obs, P, B, filhos, post):
    q01, q10 = np.exp(th)
    if not (1e-8 < q01 < 1e4 and 1e-8 < q10 < 1e4):
        return 1e9
    p01, p11 = prob(q01, q10, B)
    L = np.ones((len(P), 2)); acc = 0.0
    for i in post:
        if not filhos[i]:
            L[i] = (0.0, 1.0) if obs[i] else (1.0, 0.0)
            continue
        a = np.ones(2)
        for c in filhos[i]:
            a[0] *= L[c, 0] * (1 - p01[c]) + L[c, 1] * p01[c]
            a[1] *= L[c, 0] * (1 - p11[c]) + L[c, 1] * p11[c]
        s = a.sum()
        if s <= 0:
            return 1e9
        acc += math.log(s); L[i] = a / s
    v = 0.5 * L[0, 0] + 0.5 * L[0, 1]
    if v <= 0:
        return 1e9
    return -(math.log(v) + acc)

def nelder_mead(f, x0, passo=0.5, xtol=1e-4, ftol=1e-6, maxit=600):
    """simplex de Nelder-Mead, o bastante para os dois parametros do modelo"""
    n = len(x0)
    pts = [np.array(x0, dtype=float)]
    for i in range(n):
        p = np.array(x0, dtype=float); p[i] += passo; pts.append(p)
    val = [f(p) for p in pts]
    for _ in range(maxit):
        o = sorted(range(len(val)), key=lambda i: val[i])
        pts = [pts[i] for i in o]; val = [val[i] for i in o]
        if (val[-1] - val[0]) <= ftol and max(
                float(np.max(np.abs(p - pts[0]))) for p in pts[1:]) <= xtol:
            break
        centro = np.mean(pts[:-1], axis=0)
        xr = centro + (centro - pts[-1]); fr = f(xr)
        if fr < val[0]:
            xe = centro + 2.0 * (centro - pts[-1]); fe = f(xe)
            pts[-1], val[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < val[-2]:
            pts[-1], val[-1] = xr, fr
        else:
            xc = centro + 0.5 * (pts[-1] - centro); fc = f(xc)
            if fc < val[-1]:
                pts[-1], val[-1] = xc, fc
            else:
                for i in range(1, len(pts)):
                    pts[i] = pts[0] + 0.5 * (pts[i] - pts[0])
                    val[i] = f(pts[i])
    i = min(range(len(val)), key=lambda j: val[j])
    return pts[i], val[i]

def ajusta(obs, P, B, filhos, post):
    f = lambda th: neg_lnL(th, obs, P, B, filhos, post)
    melhor = (1e18, None)
    for g in ([-2.0, -2.0], [-4.0, -1.0], [-1.0, -4.0], [0.0, 0.0]):
        x, v = nelder_mead(f, g)
        if v < melhor[0]:
            melhor = (v, np.exp(x))
    return melhor[1]

RNG = np.random.default_rng(SEMENTE)
def simula(q01, q10, P, B, idx, n):
    p01, p11 = prob(q01, q10, B)
    S = np.empty((len(P), n), dtype=bool)
    S[0] = RNG.random(n) < 0.5
    for i in range(1, len(P)):
        u = RNG.random(n)
        S[i] = np.where(S[P[i]], u < p11[i], u < p01[i])
    return S[idx]

# ----------------------------------------------------------------- estatisticas
def indicadores(pontas_usadas, mina, termal, luta, ramo):
    T = list(pontas_usadas)
    nm = set(T) - mina
    def v(s):
        a = np.array([1.0 if t in s else 0.0 for t in T], dtype=np.float32)
        return a / max(len(s), 1)
    return [("todas",     v(mina),        v(nm)),
            ("semTermal", v(mina),        v(nm - termal)),
            ("semRamo",   v(mina - ramo), v(nm - termal)),
            ("soLuta",    v(mina & luta), v((luta - mina) - termal))]

def d_observado(ind, presentes_pontas):
    x = np.array([1.0 if t else 0.0 for t in presentes_pontas], dtype=np.float32)
    return [float(a @ x - b @ x) for _, a, b in ind]

def benjamini_hochberg(ps):
    ps = np.asarray(ps, dtype=float)
    o = np.argsort(ps); p = ps[o]; m = len(p)
    q = np.minimum.accumulate((p * m / np.arange(1, m + 1))[::-1])[::-1]
    saida = np.empty(m); saida[o] = np.minimum(q, 1.0)
    return saida

# ----------------------------------------------------------------- uma rodada
def rodada(nome, juntar, pontas_usadas, estados=None, rotulo_extra=""):
    """estados: None usa a regra de metade dos genomas; senao dict ko->{especie:0/1/-1}"""
    gmap = mapa_genomas(juntar)
    especies = {ESPECIE_DA_PONTA[t] for t in pontas_usadas}
    P, B, R, idx = achatar(NO_INTERNO, pontas_usadas)
    filhos, post = monta_ordem(P)
    mina = MINA & set(pontas_usadas)
    termal = TERMAL & set(pontas_usadas)
    luta = LUTA & set(pontas_usadas)
    ramo = RAMO & set(pontas_usadas)

    if estados is None:
        pres = presenca_por_especie(gmap, especies)
        kos = sorted(k for k, s in pres.items()
                     if MIN_LADO <= len(s) <= len(especies) - MIN_LADO)
        get_estado = lambda k: {ESPECIE_DA_PONTA[t]: (1 if ESPECIE_DA_PONTA[t] in pres[k] else 0)
                                for t in pontas_usadas}
    else:
        kos = sorted(estados)
        get_estado = lambda k: estados[k]

    print("\n== %s%s: %d especies, %d genes a testar, %d simulacoes cada"
          % (nome, rotulo_extra, len(pontas_usadas), len(kos), NSIM))
    if not kos:
        return {}, []

    arq = os.path.join(PARCIAL, "%s.tsv" % nome)
    feito = {}
    if os.path.exists(arq):
        with open(arq) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                feito[r["ko"]] = r
        print("   retomando: %d genes ja estavam prontos" % len(feito))
    fh = open(arq, "a", newline="")
    w = csv.writer(fh, delimiter="\t")
    if not feito:
        w.writerow(["ko", "n_usadas", "q01", "q10"]
                   + sum([["d_" + c[0], "p_" + c[0]] for c in
                          indicadores(pontas_usadas, mina, termal, luta, ramo)], []))
        fh.flush()

    t0 = time.time()
    resultados = {}
    for n, ko in enumerate(kos, 1):
        if ko in feito:
            r = feito[ko]
            resultados[ko] = r
            continue
        est = get_estado(ko)
        usadas = [t for t in pontas_usadas if est.get(ESPECIE_DA_PONTA[t], 0) >= 0]
        if len(usadas) < 10:
            continue
        ind = indicadores(usadas, mina & set(usadas), termal & set(usadas),
                          luta & set(usadas), ramo & set(usadas))
        if len(usadas) == len(pontas_usadas):
            Pu, Bu, Ru, idxu, fu, pu = P, B, R, idx, filhos, post
        else:
            Pu, Bu, Ru, idxu = achatar(NO_INTERNO, usadas)
            fu, pu = monta_ordem(Pu)
        vetor = [est[ESPECIE_DA_PONTA[t]] == 1 for t in usadas]
        if sum(vetor) < MIN_LADO or len(vetor) - sum(vetor) < MIN_LADO:
            continue
        obs = np.zeros(len(Pu), dtype=bool)
        for j, t in enumerate(usadas):
            obs[idxu[j]] = vetor[j]
        q01, q10 = ajusta(obs, Pu, Bu, fu, pu)
        dobs = d_observado(ind, vetor)
        cont = [0] * len(ind); pronto = 0
        while pronto < NSIM:
            m = min(CHUNK, NSIM - pronto); pronto += m
            S = simula(q01, q10, Pu, Bu, idxu, m).astype(np.float32)
            for j, (_, a, b) in enumerate(ind):
                ds = a @ S - b @ S
                cont[j] += int(np.count_nonzero(np.abs(ds) >= abs(dobs[j]) - 1e-9))
        linha = [ko, len(usadas), "%.6g" % q01, "%.6g" % q10]
        for j in range(len(ind)):
            linha += ["%.5f" % dobs[j], "%.8g" % ((cont[j] + 1) / (NSIM + 1))]
        w.writerow(linha); fh.flush()
        resultados[ko] = dict(zip(["ko", "n_usadas", "q01", "q10"]
                                  + sum([["d_" + c[0], "p_" + c[0]] for c in ind], []), linha))
        if n % 25 == 0 or n == len(kos):
            dec = time.time() - t0
            print("   %4d/%4d  (%.0f s, faltam cerca de %.0f min)"
                  % (n, len(kos), dec, dec / max(n - len(feito), 1) * (len(kos) - n) / 60), flush=True)
    fh.close()
    return resultados, [c[0] for c in indicadores(pontas_usadas, mina, termal, luta, ramo)]

# ----------------------------------------------------------------- 1) 81 e 80
P81 = list(PONTAS)
P80 = [t for t in PONTAS if t != PONTA_REMOVIDA]

res81, cols = rodada("teste_mina_81", False, P81)
res80, _    = rodada("teste_mina_80", True,  P80)

def grava_teste(nome, res, cols, gmap_juntar):
    linhas = []
    kos = sorted(res)
    qs = {}
    for c in ("todas", "semTermal", "soLuta"):
        qs[c] = dict(zip(kos, benjamini_hochberg([float(res[k]["p_" + c]) for k in kos])))
    for k in kos:
        r = res[k]
        mesma_direcao = (float(r["d_todas"]) * float(r["d_semRamo"])) > 0
        linhas.append(dict(
            ko=k, nome=NOME_KO.get(k, ""), n_especies=r["n_usadas"],
            d_todas=r["d_todas"], p_todas=r["p_todas"], q_todas="%.6g" % qs["todas"][k],
            d_semTermal=r["d_semTermal"], q_semTermal="%.6g" % qs["semTermal"][k],
            d_semRamo=r["d_semRamo"], p_semRamo=r["p_semRamo"],
            d_soLuta=r["d_soLuta"], q_soLuta="%.6g" % qs["soLuta"][k],
            mesma_direcao_sem_ramo=mesma_direcao,
            associado=(qs["todas"][k] < 0.05 and mesma_direcao)))
    cam = os.path.join(SAIDA, nome)
    with open(cam, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0]), delimiter="\t")
        w.writeheader(); w.writerows(linhas)
    return {l["ko"]: l for l in linhas}

t81 = grava_teste("teste_mina_81.tsv", res81, cols, False)
t80 = grava_teste("teste_mina_80.tsv", res80, cols, True)

# ----------------------------------------------------------------- 2) comparacao
with open(os.path.join(SAIDA, "comparacao_81_vs_80.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["ko", "nome", "d81", "q81", "assoc81", "d80", "q80", "assoc80", "mudou"])
    for k in sorted(set(t81) | set(t80)):
        a = t81.get(k); b = t80.get(k)
        w.writerow([k, NOME_KO.get(k, ""),
                    a["d_todas"] if a else "", a["q_todas"] if a else "", a["associado"] if a else "",
                    b["d_todas"] if b else "", b["q_todas"] if b else "", b["associado"] if b else "",
                    "sim" if (a is None or b is None or a["associado"] != b["associado"]) else ""])

# ----------------------------------------------------------------- 3) limiar
def verifica_limiar(nome, juntar, pontas_usadas, base):
    """base: resultado do rastreamento inteiro, para o FDR usar aquela familia de testes.
    Os genes re-buscados foram escolhidos a partir do rastreamento, entao corrigir de
    novo so entre eles seria circular e otimista: aqui o P deles substitui o P original
    e o Benjamini-Hochberg roda sobre todos os genes testaveis."""
    if not KOS_LIMIAR:
        return {}
    gmap = mapa_genomas(juntar)
    especies = {ESPECIE_DA_PONTA[t] for t in pontas_usadas}
    est_exc, est_pres = {}, {}
    for ko in sorted(KOS_LIMIAR):
        e = estado_por_especie(gmap, especies, ko)
        est_exc[ko] = e
        est_pres[ko] = {sp: (1 if v != 0 else 0) for sp, v in e.items()}
    ra, _ = rodada(nome + "_duvida_excluida", juntar, pontas_usadas, est_exc,
                   " (duvida = dado faltante)")
    rb, _ = rodada(nome + "_duvida_presente", juntar, pontas_usadas, est_pres,
                   " (duvida = presente)")
    def q_rastreamento(rr):
        p = {k: float(base[k]["p_todas"]) for k in base}
        for k in rr:
            p[k] = float(rr[k]["p_todas"])
        kk = sorted(p)
        return dict(zip(kk, benjamini_hochberg([p[k] for k in kk]))), len(kk)

    def q_so_rebuscados(rr):
        kk = sorted(rr)
        if not kk:
            return {}
        return dict(zip(kk, benjamini_hochberg([float(rr[k]["p_todas"]) for k in kk])))

    qa, m = q_rastreamento(ra)
    qb, _ = q_rastreamento(rb)
    qa_so, qb_so = q_so_rebuscados(ra), q_so_rebuscados(rb)
    print("   FDR corrigido sobre %d genes (a familia do rastreamento inteiro)" % m)
    linhas = []
    for ko in sorted(KOS_LIMIAR):
        e = est_exc[ko]
        mi = Counter(e[ESPECIE_DA_PONTA[t]] for t in pontas_usadas if t in MINA)
        ou = Counter(e[ESPECIE_DA_PONTA[t]] for t in pontas_usadas if t not in MINA)
        # qa e qb cobrem todos os genes testaveis, entao e preciso exigir que este
        # gene tenha mesmo sido re-testado: alguns caem abaixo do piso de 5/5 depois
        # da re-contagem e ficam de fora de ra/rb.
        a_ok = (ko in ra and ko in qa and qa[ko] < 0.05
                and float(ra[ko]["d_todas"]) * float(ra[ko]["d_semRamo"]) > 0)
        b_ok = (ko in rb and ko in qb and qb[ko] < 0.05
                and float(rb[ko]["d_todas"]) * float(rb[ko]["d_semRamo"]) > 0)
        linhas.append(dict(
            ko=ko, nome=NOME_KO.get(ko, ""),
            mina_sim_duvida_nao="%d/%d/%d" % (mi[1], mi[-1], mi[0]),
            outras_sim_duvida_nao="%d/%d/%d" % (ou[1], ou[-1], ou[0]),
            q_duvida_excluida=("%.6g" % qa[ko]) if (ko in ra and ko in qa) else "",
            q_duvida_presente=("%.6g" % qb[ko]) if (ko in rb and ko in qb) else "",
            q_so_rebuscados_excluida=("%.6g" % qa_so[ko]) if ko in qa_so else "",
            q_so_rebuscados_presente=("%.6g" % qb_so[ko]) if ko in qb_so else "",
            resiste_nas_duas=(a_ok and b_ok)))
    cam = os.path.join(SAIDA, "verificacao_limiar_%s.tsv" % nome.split("_")[-1])
    with open(cam, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0]), delimiter="\t")
        w.writeheader(); w.writerows(linhas)
    return {l["ko"]: l for l in linhas}

v81 = verifica_limiar("limiar_81", False, P81, res81)
v80 = verifica_limiar("limiar_80", True,  P80, res80)

# ----------------------------------------------------------------- 4) zip e resumo
alvo = os.path.join(SAIDA, "juncao_gimliplasma_uba184.zip")
with zipfile.ZipFile(alvo, "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(SAIDA)):
        if f.endswith(".tsv"):
            z.write(os.path.join(SAIDA, f), f)

print("\n" + "=" * 66)
print("RESUMO")
print("=" * 66)
print("especies: 81 -> 80 | de mina: %d -> %d | ramo so de mina: %d -> %d"
      % (len(MINA), len(MINA & set(P80)), len(RAMO), len(RAMO & set(P80))))
print("genes testaveis: %d (81 especies) | %d (80 especies)" % (len(t81), len(t80)))
a81 = [k for k, v in t81.items() if v["associado"]]
a80 = [k for k, v in t80.items() if v["associado"]]
print("genes associados (q<0,05 e mesma direcao sem o ramo): %d -> %d" % (len(a81), len(a80)))
so81 = sorted(set(a81) - set(a80)); so80 = sorted(set(a80) - set(a81))
print("  perdidos ao juntar: %s" % (", ".join("%s (%s)" % (k, NOME_KO.get(k, "")[:40]) for k in so81) or "nenhum"))
print("  ganhos   ao juntar: %s" % (", ".join("%s (%s)" % (k, NOME_KO.get(k, "")[:40]) for k in so80) or "nenhum"))
if v81:
    r81 = sorted(k for k, v in v81.items() if v["resiste_nas_duas"])
    r80 = sorted(k for k, v in v80.items() if v["resiste_nas_duas"])
    print("\nverificacao de limiar (FDR sobre a familia do rastreamento inteiro)")
    print("genes que resistem as duas regras de pontuacao: %d -> %d" % (len(r81), len(r80)))
    print("  perdidos ao juntar: %s" % (", ".join(sorted(set(r81) - set(r80))) or "nenhum"))
    print("  ganhos   ao juntar: %s" % (", ".join(sorted(set(r80) - set(r81))) or "nenhum"))
    print("\n  80 especies            q corrigido no         q corrigido so")
    print("  gene                   rastreamento inteiro    entre os re-buscados")
    print("                         excluida   presente     excluida   presente")
    for k in sorted(set(r81) | set(r80)):
        b = v80.get(k, {})
        print("  %-8s %-12s %-10s %-12s %-10s %-10s"
              % (k, "",
                 b.get("q_duvida_excluida", "-"), b.get("q_duvida_presente", "-"),
                 b.get("q_so_rebuscados_excluida", "-"), b.get("q_so_rebuscados_presente", "-")))
    caiu = sorted(k for k, v in v80.items()
                  if not v["resiste_nas_duas"] and v["q_so_rebuscados_excluida"]
                  and float(v["q_so_rebuscados_excluida"]) < 0.05
                  and v["q_so_rebuscados_presente"]
                  and float(v["q_so_rebuscados_presente"]) < 0.05)
    print("\n  genes que passavam com a correcao frouxa e nao passam com a do rastreamento:")
    print("    %s" % (", ".join("%s (%s)" % (k, NOME_KO.get(k, "")[:36]) for k in caiu) or "nenhum"))
print("\narquivos em %s" % SAIDA)
print("pacote: %s" % alvo)
print("\nTERMINOU")
