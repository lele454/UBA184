#!/usr/bin/env python3
"""AAI entre as 81 especies de Lutacidiplasmatales e limites de genero.

AAI = identidade media dos melhores hits reciprocos (>=30% de identidade, >=70% da
proteina alinhada, E <= 1e-3), com o DIAMOND. Genero = clado da arvore cujos dois lados
tem AAI media acima do corte. Mostra 65, 70 (corte de Sheridan 2022) e 75%, compara com
o GTDB e conta quantos generos teriam uma especie com genoma apto a tipo.

Uso:
    python3 ~/Downloads/aai_uba184.py
"""
import argparse
import csv
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

import numpy as np

# UBA184_DATA aponta para a pasta UBA184; aqui HD e a pasta-mae dela
HD = os.path.dirname(os.environ.get("UBA184_DATA", "data/UBA184"))
CUTS = (65, 70, 75)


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


def find_bins(name):
    """Todas as copias do programa, a do PATH primeiro."""
    hits = [shutil.which(name)]
    for b in ("~/micromamba", "~/.local/share/mamba", "~/miniconda3", "~/miniforge3"):
        hits += sorted(glob.glob(os.path.expanduser(f"{b}/envs/*/bin/{name}")))
    hits = list(dict.fromkeys(h for h in hits if h))
    if not hits:
        sys.exit(f"ERRO: nao achei o programa {name}.")
    return hits


def make_db(bins, tmp, cpu):
    """Monta o banco com a primeira copia do DIAMOND que funcionar."""
    for b in bins:
        v = subprocess.run([b, "version"], capture_output=True, text=True)
        p = subprocess.run([b, "makedb", "--in", f"{tmp}/all.faa", "-d", f"{tmp}/all",
                            "-p", str(cpu)], capture_output=True, text=True)
        if p.returncode == 0:
            print(f"  usando {b} ({v.stdout.strip()})", flush=True)
            return b
        print(f"  {b} ({v.stdout.strip()}) falhou, codigo {p.returncode}:")
        print("    " + "\n    ".join((p.stdout + p.stderr).strip().splitlines()[-12:]),
              flush=True)
    sys.exit("ERRO: nenhum DIAMOND montou o banco; me mande as linhas acima.")


def best_hits(tips_, faa, out, bins, cpu):
    """AAI e numero de pares reciprocos entre todos os genomas."""
    G = len(tips_)
    sizes = []
    with open(f"{out}/all.faa", "w") as w:
        for g, t in enumerate(tips_):
            with open(faa[t]) as fh:
                recs = fh.read().split(">")[1:]
            n = 0
            for rec in recs:
                seq = "".join(rec.split("\n")[1:]).replace("*", "").strip()
                if seq:
                    w.write(f">{g}_{n}\n{seq}\n")
                    n += 1
            if not n:
                sys.exit(f"ERRO: sem proteinas em {faa[t]}")
            sizes.append(n)
    print(f"  {sum(sizes)} proteinas ({min(sizes)} a {max(sizes)} por genoma)", flush=True)
    diamond = make_db(bins, out, cpu)
    hit = [np.full((n, G), -1, dtype=np.int32) for n in sizes]
    bit = [np.zeros((n, G), dtype=np.float32) for n in sizes]
    pid = [np.zeros((n, G), dtype=np.float32) for n in sizes]
    p = subprocess.Popen(
        [diamond, "blastp", "-q", f"{out}/all.faa", "-d", f"{out}/all", "-p", str(cpu),
         "--id", "30", "--query-cover", "70", "-e", "1e-3", "-k", "1000", "--sensitive",
         "-b", "1", "--quiet", "--tmpdir", out,
         "--outfmt", "6", "qseqid", "sseqid", "pident", "bitscore"],
        stdout=subprocess.PIPE, stderr=open(f"{out}/err", "w"), text=True)
    last = -1
    for line in p.stdout:
        q, s, i, b = line.split("\t")
        g, n = map(int, q.split("_"))
        h, m = map(int, s.split("_"))
        b = float(b)
        if b > bit[g][n, h]:
            bit[g][n, h], pid[g][n, h], hit[g][n, h] = b, float(i), m
        if g // 10 != last:
            last = g // 10
            print(f"  genoma {g + 1}/{G}", flush=True)
    if p.wait():
        sys.exit("ERRO: o DIAMOND falhou na busca:\n" + open(f"{out}/err").read()[-2000:])
    A, N = np.full((G, G), 100.0), np.zeros((G, G), dtype=int)
    for g in range(G):
        N[g, g] = sizes[g]
        for h in range(g + 1, G):
            q = np.where(hit[g][:, h] >= 0)[0]
            m = hit[g][q, h]
            ok = hit[h][m, g] == q
            v = (pid[g][q[ok], h] + pid[h][m[ok], g]) / 2
            A[g, h] = A[h, g] = v.mean() if len(v) else 0
            N[g, h] = N[h, g] = len(v)
    return A, N


def spans(node, idx, A):
    """AAI media entre os lados de cada no interno."""
    if not node.kids:
        return
    parts = [[idx[t] for t in tips(k)] for k in node.kids]
    v = [A[np.ix_(x, y)].ravel() for i, x in enumerate(parts) for y in parts[i + 1:]]
    node.aai = float(np.concatenate(v).mean())
    for k in node.kids:
        spans(k, idx, A)


def genera(node, cut):
    """Maiores clados em que todos os nos internos tem AAI >= corte."""
    def solid(n):
        return not n.kids or (n.aai >= cut and all(map(solid, n.kids)))
    if solid(node):
        return [tips(node)]
    return [c for k in node.kids for c in genera(k, cut)]


def nodes(n):
    return [n.aai] + [v for k in n.kids for v in nodes(k)] if n.kids else []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=f"{HD}/UBA184")
    ap.add_argument("--types",
                    default=f"{HD}/arqueias_extremofilas/01_sem_nome/type_candidates.tsv")
    ap.add_argument("--cpu", type=int, default=4)
    a = ap.parse_args()
    d = f"{a.base}/04_arvore"
    if not os.path.exists(f"{d}/uba184.treefile"):
        sys.exit(f"ERRO: nao achei {d}/uba184.treefile (o HD esta montado?)")
    sys.setrecursionlimit(10000)
    with open(f"{d}/tree_tips.tsv", newline="") as fh:
        S = {r["tip"]: r for r in csv.DictReader(fh, delimiter="\t")
             if r["species"] != "outgroup"}
    clade = ingroup_clade(newick(open(f"{d}/uba184.treefile").read()), set(S))
    if clade is None:
        sys.exit("ERRO: grupo interno nao monofiletico na arvore.")
    T = tips(clade)
    idx = {t: i for i, t in enumerate(T)}
    faa = {t: f"{d}/faa/{t}.faa" for t in T}
    out = f"{a.base}/05_aai"
    os.makedirs(out, exist_ok=True)
    mat = f"{out}/aai.npz"
    if os.path.exists(mat) and list(np.load(mat)["tips"]) == T:
        print("Usando a matriz ja calculada:", mat)
        A, N = np.load(mat)["aai"], np.load(mat)["rbh"]
    else:
        print(f"DIAMOND entre {len(T)} genomas")
        with tempfile.TemporaryDirectory(prefix="aai_", dir=os.path.expanduser("~")) as tmp:
            A, N = best_hits(T, faa, tmp, find_bins("diamond"), a.cpu)
        np.savez(mat, tips=np.array(T), aai=A, rbh=N)
    with open(f"{out}/aai_matrix.tsv", "w") as fh:
        fh.write("tip\t" + "\t".join(T) + "\n")
        for i, t in enumerate(T):
            fh.write(t + "\t" + "\t".join(f"{v:.2f}" for v in A[i]) + "\n")
    spans(clade, idx, A)

    fit = set()
    if os.path.exists(a.types):
        with open(a.types, newline="", encoding="utf-8") as fh:
            fit = {r["species"] for r in csv.DictReader(fh, delimiter="\t")}
    else:
        print("aviso: sem type_candidates.tsv; nao conto genomas aptos a tipo")

    def is_fit(t):
        return S[t]["species"].replace("s__", "", 1) in fit

    off = A[~np.eye(len(T), dtype=bool)]
    print("\n=== RESUMO ===")
    print(f"AAI entre especies: {off.min():.1f} a {off.max():.1f}% | menor numero de pares "
          f"reciprocos: {N[~np.eye(len(T), dtype=bool)].min()}")
    over = [(A[i, j], T[i], T[j]) for i in range(len(T)) for j in range(i) if A[i, j] >= 95]
    print(f"Pares de especies do GTDB com AAI >= 95%: {len(over)}")
    for v, x, y in sorted(over, reverse=True)[:8]:
        print(f"  {v:.1f}  {S[x]['species']} x {S[y]['species']}")
    print("\nGeneros do GTDB: especies / AAI minima dentro / maior AAI com outro genero")
    by = defaultdict(list)
    for t in T:
        by[S[t]["genus"]].append(idx[t])
    for g, x in sorted(by.items(), key=lambda kv: -len(kv[1])):
        rest = [i for i in range(len(T)) if i not in set(x)]
        low = f"{A[np.ix_(x, x)].min():.1f}" if len(x) > 1 else "-"
        print(f"  {g:22s}{len(x):4d}{low:>8s}{A[np.ix_(x, rest)].max() if rest else 0:8.1f}")
    print("\nGeneros por corte de AAI (clados da arvore):")
    lists = {}
    for c in CUTS:
        L = sorted(genera(clade, c), key=len, reverse=True)
        lists[c] = L
        inL = sum(any(S[t]["genus"] == "g__Lutacidiplasma" for t in x) for x in L)
        print(f"  {c}%: {len(L)} generos | {sum(any(map(is_fit, x)) for x in L)} com especie "
              f"apta a tipo | Lutacidiplasma do GTDB em {inL} | com 1 especie: "
              f"{sum(len(x) == 1 for x in L)}")
    v = np.sort([x for x in nodes(clade) if 55 <= x <= 85])
    if len(v) > 1:
        k = np.argsort(np.diff(v))[::-1][:3]
        print("Maiores vazios entre nos (55 a 85%): "
              + "; ".join(f"{v[i]:.1f} a {v[i + 1]:.1f}" for i in k))
    print("\nGeneros a 70%: especies / aptas a tipo | genero do GTDB | ambientes")
    for n, x in enumerate(lists[70], 1):
        gs = Counter(S[t]["genus"] for t in x)
        es = Counter(S[t]["main_environment"] for t in x)
        print(f"  {n:2d}: {len(x):3d} / {sum(map(is_fit, x)):2d} | {', '.join(gs)} | "
              + "; ".join(f"{e} {k}" for e, k in es.most_common(3)))
    home = [n for n, x in enumerate(lists[70], 1)
            if any(re.match(r"GCA_022750295", t) or "silvani" in S[t]["species"] for t in x)]
    print("Genero que contem L. silvani:", home[0] if home else
          "nao identificado (o tipo nao e o representante da especie na arvore)")
    with open(f"{out}/genera_by_cutoff.tsv", "w") as fh:
        fh.write("tip\tspecies\tgtdb_genus\tenvironment\ttype_ready\t"
                 + "\t".join(f"genus_{c}" for c in CUTS) + "\n")
        where = {c: {t: n for n, x in enumerate(lists[c], 1) for t in x} for c in CUTS}
        for t in T:
            r = S[t]
            fh.write("\t".join([t, r["species"], r["genus"], r["main_environment"],
                                str(int(is_fit(t)))] + [str(where[c][t]) for c in CUTS]) + "\n")
    print("\nArquivos em:", out)
    print("=== TERMINADO: aai_uba184.py ===")


if __name__ == "__main__":
    main()
