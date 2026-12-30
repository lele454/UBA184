#!/usr/bin/env python3
"""Arvore das especies de Lutacidiplasmatales e contagem de transicoes de ambiente.

1. Rechecagem de coxA: o limiar do KOfam deu zero hits, o que e suspeito.
2. Um genoma HQ por especie + grupos externos da mesma classe (GTDB).
3. GToTree (marcadores Archaea) -> IQ-TREE 3 (LG+F+I+G4, UFBoot e SH-aLRT).
4. Numero minimo de mudancas de ambiente, contando so ramos bem sustentados.
Pode ser interrompido e retomado.

Uso:
    python3 ~/Downloads/arvore_uba184.py
"""
import argparse
import csv
import glob
import gzip
import io
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.request
import zipfile
from collections import Counter, defaultdict

HD = os.environ.get("UBA184_DATA", "data/UBA184")
API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
MINE, PEAT = "acid mine / tailings", "peat / bog / fen"
UNKNOWN = {"not stated", "sediment (unspecified)", ""}
# Oxidases heme-cobre: se o melhor perfil for ccoN ou norB, nao e coxA.
HCO = {"K02274": "coxA", "K15408": "coxAC", "K02298": "cyoB", "K02827": "qoxB",
       "K00404": "ccoN", "K04561": "norB"}
NEAR = re.compile(r"Methanomassiliicoccales|Gimiplasmatales|Lunaplasmatales|SG8-5")


def ok(p):
    return os.path.exists(p) and os.path.getsize(p) > 0


def find_bin(names, envs="*"):
    for n in names:
        if envs == "*" and shutil.which(n):
            return shutil.which(n)
        for b in ("~/micromamba", "~/.local/share/mamba", "~/miniconda3", "~/miniforge3"):
            hit = sorted(glob.glob(os.path.expanduser(f"{b}/envs/{envs}/bin/{n}")))
            if hit:
                return hit[0]
    sys.exit(f"ERRO: nao achei {' / '.join(names)}.")


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return -1.0


def bare(acc):
    return re.sub(r"^(GB|RS)_", "", acc)


def tip(acc):
    return acc.replace(".", "_")


def rank(tax, p):
    m = re.search(rf"(?:^|;){p}__([^;]*)", tax or "")
    return m.group(1) if m else ""


# ------------------------------------------------------------------ 1. coxA
def recheck_coxa(base, hmmsearch, profiles, cpu, sp_of, env_of):
    faa = f"{base}/03_piloto_marcadores/all_hq.faa"
    out = f"{base}/03_piloto_marcadores"
    best = {}
    for k in HCO:
        if not os.path.exists(f"{profiles}/{k}.hmm"):
            print(f"  aviso: perfil {k} ({HCO[k]}) ausente; seguindo sem ele")
            continue
        tbl = f"{out}/hco_{k}.tbl"
        subprocess.run([hmmsearch, "--tblout", tbl, "-E", "1e-30", "--cpu", str(cpu),
                        "-o", os.devnull, f"{profiles}/{k}.hmm", faa], check=True)
        with open(tbl) as fh:
            for line in fh:
                if not line.startswith("#"):
                    c = line.split()
                    if float(c[5]) > best.get(c[0], (0, ""))[0]:
                        best[c[0]] = (float(c[5]), k)
    fam = defaultdict(set)
    for prot, (_, k) in best.items():
        fam[prot.split("|")[0]].add(HCO[k])
    with open(f"{out}/hco_by_genome.tsv", "w") as fh:
        fh.write("accession\tspecies\tenvironment\tbest_hco_families\n")
        for a in sorted(sp_of):
            fh.write(f"{a}\t{sp_of[a]}\t{env_of[a]}\t{';'.join(sorted(fam[a])) or 'none'}\n")
    print("  Melhor familia por proteina (genomas):",
          dict(Counter(f for a in sp_of for f in fam[a])))
    sp = defaultdict(list)
    for a in sp_of:
        sp[sp_of[a]].append(a)
    tot, pos = Counter(), Counter()
    for xs in sp.values():
        e = Counter(env_of[x] for x in xs).most_common(1)[0][0]
        tot[e] += 1
        pos[e] += sum(bool(fam[x] & {"coxA", "coxAC"}) for x in xs) >= len(xs) / 2
    for e, n in tot.most_common():
        print(f"  {e:26s} coxA em {pos[e]:2d} de {n:2d} especies")


# ------------------------------------------------------------ 2. genomas
def pick_outgroups(meta, order_hint):
    csv.field_size_limit(10**8)
    cand, cls = defaultdict(list), None
    with gzip.open(meta, "rt", encoding="utf-8", errors="replace", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            t = r["gtdb_taxonomy"]
            if bare(r["accession"]) in order_hint:
                cls = (rank(t, "c"), rank(t, "o"))
            if r["gtdb_representative"] not in ("t", "True", "true"):
                continue
            q = num(r.get("checkm2_completeness", r.get("checkm_completeness")))
            c = num(r.get("checkm2_contamination", r.get("checkm_contamination")))
            if q >= 90 and 0 <= c <= 5:
                cand[(rank(t, "c"), rank(t, "o"))].append((q - 5 * c, bare(r["accession"])))
    if not cls:
        sys.exit("ERRO: nao localizei a ordem no metadata do GTDB.")
    near, far = [], []
    for (c, o), v in cand.items():
        if c != cls[0] or o == cls[1]:
            continue
        v.sort(reverse=True)
        if NEAR.search(o):
            near += [(a, o) for _, a in v[:2]]
        else:
            far.append((v[0][0], v[0][1], o))
    far.sort(reverse=True)
    og = near + [(a, o) for _, a, o in far[:max(0, 12 - len(near))]]
    if len(og) < 2:
        sys.exit("ERRO: menos de 2 grupos externos encontrados.")
    return og


def download(accs, gdir):
    todo = [a for a in accs if not ok(f"{gdir}/{a}.fna")]
    if not todo:
        return
    url = API + ",".join(todo) + "/download?include_annotation_type=GENOME_FASTA"
    for i in range(3):
        try:
            with urllib.request.urlopen(url, timeout=300) as fh:
                z = zipfile.ZipFile(io.BytesIO(fh.read()))
            break
        except (OSError, zipfile.BadZipFile) as e:
            print(f"  tentativa {i + 1} falhou: {e}")
            time.sleep(5 * (i + 1))
    else:
        sys.exit("ERRO: grupos externos nao baixados. Rode de novo.")
    for n in z.namelist():
        m = re.search(r"/data/(GC[AF]_\d+\.\d+)/[^/]+\.fna$", n)
        if m:
            with open(f"{gdir}/{m.group(1)}.fna", "wb") as o:
                o.write(z.read(n))


def predict(accs, gdir, pdir, prodigal):
    for a in accs:
        if ok(f"{pdir}/{a}.faa") or not ok(f"{gdir}/{a}.fna"):
            continue
        tmp = f"{pdir}/{a}.part"
        subprocess.run([prodigal, "-i", f"{gdir}/{a}.fna", "-a", tmp, "-p", "single", "-q",
                        "-o", os.devnull], check=True)
        os.replace(tmp, f"{pdir}/{a}.faa")


# --------------------------------------------------------------- 4. arvore
class Node:
    def __init__(self):
        self.kids, self.name, self.len = [], "", 0.0


def newick(s):
    s, i = s.strip().rstrip(";"), 0

    def parse():
        nonlocal i
        n = Node()
        if s[i] == "(":
            while s[i] in "(,":
                i += 1
                n.kids.append(parse())
            i += 1
        m = re.compile(r"([^,():]*)(?::([-\d.eE+]+))?").match(s, i)
        n.name, i = m.group(1), m.end()
        n.len = float(m.group(2) or 0)
        return n
    return parse()


def tips(n):
    return [n.name] if not n.kids else [t for k in n.kids for t in tips(k)]


def ingroup_clade(root, ingroup):
    """Clado do grupo interno, com a arvore reenraizada; None se nao monofiletico."""
    adj, name, sup = defaultdict(list), {}, {}
    ids = iter(range(10**7))

    def walk(n, parent):
        x = next(ids)
        name[x] = n.name if not n.kids else ""
        if parent is not None:
            adj[parent].append(x)
            adj[x].append(parent)
            sup[frozenset((x, parent))] = n.name if n.kids else ""
        for k in n.kids:
            walk(k, x)
    walk(root, None)
    start = next(x for x, n in name.items() if n and n not in ingroup)

    def build(x, parent):
        n = Node()
        n.name = name[x] or sup.get(frozenset((x, parent)), "")
        n.kids = [build(y, x) for y in adj[x] if y != parent]
        return n
    rooted = build(adj[start][0], start)
    want = set(ingroup)
    stack = [rooted]
    while stack:
        n = stack.pop()
        t = set(tips(n))
        if t == want:
            return n
        if want <= t:
            stack += n.kids
    return None


def supported(label):
    try:
        alrt, ufb = (float(v) for v in label.split("/"))
        return alrt >= 80 and ufb >= 95
    except ValueError:
        return False


def collapse(n):
    m = Node()
    m.name = n.name
    for k in n.kids:
        c = collapse(k)
        m.kids += c.kids if c.kids and not supported(k.name) else [c]
    return m


def changes(n, state):
    """Minimo de mudancas (parcimonia). Politomia conta no maximo 1: limite inferior."""
    if not n.kids:
        s = state.get(n.name)
        return ({0, 1} if s is None else {s}), 0
    sets, cost = [], 0
    for k in n.kids:
        s, c = changes(k, state)
        sets.append(s)
        cost += c
    inter = set.intersection(*sets)
    return (inter, cost) if inter else ({0, 1}, cost + 1)


def pure_clades(n, state):
    t = [state.get(x) for x in tips(n)]
    if all(v == 1 for v in t):
        return [n]
    return [c for k in n.kids for c in pure_clades(k, state)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=HD)
    ap.add_argument("--kofam", default="~/db/kofam/profiles")
    ap.add_argument("--link", default="~/uba184", help="atalho sem espaco para o GToTree")
    ap.add_argument("--cpu", type=int, default=4)
    a = ap.parse_args()
    real = os.path.expanduser(a.base)
    if not os.path.isdir(f"{real}/03_piloto_marcadores"):
        sys.exit(f"ERRO: nao achei {real}/03_piloto_marcadores (o HD esta montado?)")
    base = os.path.expanduser(a.link)          # o GToTree quebra com espaco no caminho
    if os.path.islink(base) and os.path.realpath(base) != os.path.realpath(real):
        sys.exit(f"ERRO: {base} ja existe e aponta para outro lugar. Use --link.")
    if not os.path.lexists(base):
        os.symlink(real, base)
        print("Criei o atalho", base, "->", real)
    elif not os.path.islink(base):
        sys.exit(f"ERRO: {base} existe e nao e um atalho. Use --link.")

    hmmsearch = find_bin(["hmmsearch"])
    prodigal = find_bin(["prodigal"])
    gtt = find_bin(["GToTree"], "gtotree")
    prefix = os.path.dirname(os.path.dirname(gtt))
    iqtree = find_bin(["iqtree3", "iqtree2", "iqtree"], "gtotree")
    mamba = os.environ.get("MAMBA_EXE") or shutil.which("micromamba") or \
        os.path.expanduser("~/.local/bin/micromamba")
    if not os.path.exists(mamba):
        sys.exit("ERRO: nao achei o executavel micromamba.")

    with open(f"{base}/03_piloto_marcadores/markers_by_genome.tsv", newline="") as fh:
        M = list(csv.DictReader(fh, delimiter="\t"))
    with open(f"{base}/00_censo/uba184_genomes_env.tsv", newline="", encoding="utf-8") as fh:
        Q = {bare(r["accession"]): num(r["completeness"]) - 5 * num(r["contamination"])
             for r in csv.DictReader(fh, delimiter="\t")}
    sp_of = {r["accession"]: r["species"] for r in M}
    env_of = {r["accession"]: r["environment"] for r in M}

    print("\n[1/4] Rechecagem de coxA")
    recheck_coxa(base, hmmsearch, os.path.expanduser(a.kofam), a.cpu, sp_of, env_of)

    print("\n[2/4] Genomas da arvore")
    out = f"{base}/04_arvore"
    os.makedirs(f"{out}/faa", exist_ok=True)
    groups = defaultdict(list)
    for r in M:
        groups[r["species"]].append(r)
    S = {}
    for s, rs in groups.items():
        rep = max(rs, key=lambda r: Q.get(r["accession"], -999))["accession"]
        env = Counter(r["environment"] for r in rs)
        S[tip(rep)] = dict(rep=rep, species=s, genus=rs[0]["genus"], n=len(rs),
                           env=env.most_common(1)[0][0],
                           envs="; ".join(f"{k} ({v})" for k, v in env.most_common()),
                           **{t: int(sum(int(r[t]) for r in rs) >= len(rs) / 2)
                              for t in ("dsrAB", "aprAB")})
    ogf = f"{out}/outgroups.tsv"
    if ok(ogf):
        with open(ogf) as fh:
            og = [tuple(x.rstrip("\n").split("\t")) for x in fh]
    else:
        og = pick_outgroups(f"{base}/00_censo/ar53_metadata.tsv.gz", set(sp_of))
        with open(ogf, "w") as fh:
            fh.writelines(f"{x}\t{o}\n" for x, o in og)
    gdir, pdir = f"{base}/01_genomas_hq", f"{base}/02_proteinas"
    download([x for x, _ in og], gdir)
    predict([x for x, _ in og], gdir, pdir, prodigal)
    lost = [x for x, _ in og if not ok(f"{pdir}/{x}.faa")]
    if lost:
        print("  aviso: grupos externos indisponiveis:", ", ".join(lost))
    og = [(x, o) for x, o in og if x not in lost]
    print(f"  {len(S)} especies + {len(og)} externos:",
          ", ".join(sorted({o for _, o in og})))
    with open(f"{out}/faa_list.txt", "w") as fh:
        for x in [v["rep"] for v in S.values()] + [x for x, _ in og]:
            dst = f"{out}/faa/{tip(x)}.faa"
            if not ok(dst):
                shutil.copyfile(f"{pdir}/{x}.faa", dst)
            fh.write(dst + "\n")
    with open(f"{out}/tree_tips.tsv", "w") as fh:
        fh.write("tip\tspecies\tgenus\tmain_environment\tenvironments\thq_genomes\t"
                 "dsrAB\taprAB\n")
        for t, v in S.items():
            fh.write("\t".join(map(str, (t, v["species"], v["genus"], v["env"], v["envs"],
                                         v["n"], v["dsrAB"], v["aprAB"]))) + "\n")
        for x, o in og:
            fh.write(f"{tip(x)}\toutgroup\t{o}\t\t\t\t\t\n")

    print("\n[3/4] GToTree e IQ-TREE")
    aln = f"{out}/gtotree/Aligned_SCGs.faa"
    if not ok(aln):
        shutil.rmtree(f"{out}/gtotree", ignore_errors=True)
        with open(f"{out}/gtotree.log", "w") as log:
            r = subprocess.run([mamba, "run", "-p", prefix, "GToTree", "-A",
                                f"{out}/faa_list.txt", "-H", "Archaea", "-j", str(a.cpu),
                                "-N", "-o", f"{out}/gtotree"], cwd=out, stdout=log,
                               stderr=subprocess.STDOUT)
        if r.returncode or not ok(aln):
            sys.exit(f"ERRO: o GToTree falhou. Me mande o fim de {out}/gtotree.log")
    names = [x[1:].split()[0] for x in open(aln) if x.startswith(">")]
    gone = sorted(set(S) - set(names))
    print(f"  alinhamento: {len(names)} taxons"
          + (f"; retirados pelo GToTree: {', '.join(gone)}" if gone else ""))
    tree = f"{out}/uba184.treefile"
    if not ok(tree):
        print("  IQ-TREE rodando; acompanhe em", f"{out}/uba184.log", flush=True)
        r = subprocess.run([iqtree, "-s", aln, "-m", "LG+F+I+G4", "-B", "1000", "-alrt",
                            "1000", "-T", str(a.cpu), "--prefix", f"{out}/uba184"],
                           stdout=subprocess.DEVNULL)
        if r.returncode or not ok(tree):
            sys.exit(f"ERRO: o IQ-TREE falhou. Me mande o fim de {out}/uba184.log")

    print("\n[4/4] Transicoes")
    with open(tree) as fh:
        root = newick(fh.read())
    sys.setrecursionlimit(10000)
    inn = set(S) & set(tips(root))
    clade = ingroup_clade(root, inn)
    if clade is None:
        sys.exit("ATENCAO: Lutacidiplasmatales nao saiu monofiletica. Nao conto transicoes; "
                 "me mande " + tree)
    coll = collapse(clade)

    def nint(n):
        return bool(n.kids) + sum(map(nint, n.kids))
    known = {t: S[t]["env"] for t in inn if S[t]["env"] not in UNKNOWN}
    traits = {"mine x rest": {t: int(e == MINE) for t, e in known.items()},
              "peat x rest": {t: int(e == PEAT) for t, e in known.items()},
              "aprAB": {t: S[t]["aprAB"] for t in inn},
              "dsrAB": {t: S[t]["dsrAB"] for t in inn}}
    print("\n=== RESUMO ===")
    print(f"Especies na arvore: {len(inn)} | nos internos bem sustentados "
          f"(SH-aLRT>=80 e UFBoot>=95): {nint(coll)} de {nint(clade)}")
    print(f"{'':14s}{'positivas':>10s}{'mudancas (arvore ML)':>23s}{'mudancas (so sustentadas)':>28s}")
    res = {}
    for k, st in traits.items():
        res[k] = changes(coll, st)[1]
        print(f"{k:14s}{sum(st.values()):10d}{changes(clade, st)[1]:23d}{res[k]:28d}")
    print("\nGrupos so de mina na arvore ML (especies: generos):")
    for c in sorted(pure_clades(clade, traits["mine x rest"]), key=lambda c: -len(tips(c))):
        print(f"  {len(tips(c)):3d}: "
              + ", ".join(sorted({S[t]['genus'] for t in tips(c)})))
    mix = [v for v in S.values() if ";" in v["envs"]]
    print(f"\nEspecies com HQ em mais de um ambiente: {len(mix)}")
    for v in mix:
        print(f"  {v['species']}: {v['envs']}")
    m, p = res["mine x rest"], res["peat x rest"]
    print(f"\nCriterio (3 ou mais transicoes sustentadas): mina {m} -> "
          f"{'SIM' if m >= 3 else 'NAO'} | turfa {p} -> {'SIM' if p >= 3 else 'NAO'}")
    print(f"\nMe mande tambem:\n  {tree}\n  {out}/tree_tips.tsv")
    print("=== TERMINADO: arvore_uba184.py ===")


if __name__ == "__main__":
    main()
