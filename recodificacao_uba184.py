#!/usr/bin/env python3
"""Os clados se mantem quando a composicao e removida? Arvore com aminoacidos recodificados.

O GC da ordem vai de cerca de 34% a 72%, e os dois modelos usados ate aqui sao estacionarios
entre linhagens: nenhum corrige vies de composicao entre taxons. Recodificar os 20 aminoacidos
em 6 classes apaga boa parte desse sinal. Se Duriniplasmataceae e o ramo de mina resistirem,
eles nao sao artefato de composicao.

Faz duas recodificacoes (Dayhoff-6 e SR-6), mede a heterogeneidade de composicao antes e depois
e compara os clados nas quatro arvores. Precisa do arvore_final_uba184.py na mesma pasta.

Uso:
    python3 ~/Downloads/recodificacao_uba184.py --cpu 8
"""
import argparse
import csv
import os
import statistics as st
import sys
import zipfile
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    from arvore_final_uba184 import NAMES, MINE4, iq, splits
    from arvore_uba184 import HD, find_bin, ingroup_clade, newick, ok, tips
except ImportError:
    sys.exit("ERRO: deixe este script na mesma pasta do arvore_final_uba184.py e do "
             "arvore_uba184.py.")

AA = "ACDEFGHIKLMNPQRSTVWY"
SCHEMES = {"Dayhoff-6": ["AGPST", "DENQ", "HKR", "ILMV", "FWY", "C"],
           "SR-6": ["APST", "DENG", "QKR", "MIVL", "WC", "FYH"]}
MODEL = "GTR+FO+R4"      # GTRX: time-reversible geral para os 6 estados


def read_fasta(p):
    out, k, buf = [], None, []
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"):
                if k:
                    out.append((k, "".join(buf)))
                k, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if k:
        out.append((k, "".join(buf)))
    return out


def composition_spread(seqs, alphabet):
    """Media e maximo da distancia de composicao de cada taxon ate a media geral."""
    tot = Counter()
    per = {}
    for name, s in seqs:
        c = Counter(x for x in s.upper() if x in alphabet)
        per[name] = c
        tot.update(c)
    n = sum(tot.values())
    if not n:
        return None, None, None
    ref = {x: tot[x] / n for x in alphabet}
    d = {}
    for name, c in per.items():
        m = sum(c.values())
        if m:
            d[name] = sum(abs(c[x] / m - ref[x]) for x in alphabet)
    if not d:
        return None, None, None
    worst = max(d, key=d.get)
    return st.mean(d.values()), d[worst], worst


def recode(seqs, groups):
    table = {}
    for i, g in enumerate(groups):
        for a in g:
            table[a] = "ABCDEF"[i]
    out = []
    for name, s in seqs:
        out.append((name, "".join(table.get(x.upper(), "-") for x in s)))
    return out


def site_counts(seqs):
    cols = zip(*(s for _, s in seqs))
    const = var = 0
    for c in cols:
        states = {x for x in c if x != "-"}
        if len(states) <= 1:
            const += 1
        else:
            var += 1
    return const, var


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=HD)
    ap.add_argument("--link", default="~/uba184", help="atalho sem espaco para os caminhos")
    ap.add_argument("--cpu", type=int, default=4)
    a = ap.parse_args()
    real, base = os.path.expanduser(a.base), os.path.expanduser(a.link)
    if not os.path.lexists(base):
        os.symlink(real, base)
    elif not os.path.islink(base) or os.path.realpath(base) != os.path.realpath(real):
        sys.exit(f"ERRO: {base} existe e nao aponta para {real}. Use --link.")
    src = f"{base}/10_arvore_final"
    aln, tips_file = f"{src}/gtotree/Aligned_SCGs.faa", f"{src}/final_tips.tsv"
    for p in (aln, tips_file, f"{src}/final.treefile"):
        if not ok(p):
            sys.exit(f"ERRO: nao achei {p}. Rode antes o arvore_final_uba184.py.")
    out = f"{base}/13_recodificacao"
    os.makedirs(out, exist_ok=True)
    iqtree = find_bin(["iqtree3", "iqtree2", "iqtree"], "gtotree")
    with open(tips_file, encoding="utf-8", newline="") as fh:
        T = {r["tip"]: r for r in csv.DictReader(fh, delimiter="\t")}

    print("[1/3] Composicao", flush=True)
    seqs = read_fasta(aln)
    m20, w20, who20 = composition_spread(seqs, AA)
    print(f"  {len(seqs)} taxons, {len(seqs[0][1])} posicoes")
    print(f"  20 aminoacidos: distancia media {m20:.3f}, maxima {w20:.3f} ({who20})")
    rec = {}
    for name, groups in SCHEMES.items():
        r = recode(seqs, groups)
        m6, w6, who6 = composition_spread(r, "ABCDEF")
        const, var = site_counts(r)
        f = f"{out}/{name}.fasta"
        with open(f, "w") as fh:
            for t, s in r:
                fh.write(f">{t}\n{s}\n")
        rec[name] = f
        print(f"  {name}: distancia media {m6:.3f} ({100 * (1 - m6 / m20):.0f}% menor), "
              f"maxima {w6:.3f} ({who6}); sitios constantes {const}, variaveis {var}",
              flush=True)

    print("[2/3] Arvores recodificadas", flush=True)
    for name, f in rec.items():
        print(f"  {name}", flush=True)
        iq([iqtree, "-s", f, "-st", "MORPH", "-m", MODEL, "-B", "1000", "-alrt", "1000",
            "-T", str(a.cpu), "--seed", "184"], f"{out}/{name}")

    print("[3/3] Conferencia", flush=True)
    sys.setrecursionlimit(10000)
    trees = [("principal", f"{src}/final.treefile"), ("PMSF C20", f"{src}/pmsf.treefile")]
    trees = [(n, p) for n, p in trees if ok(p)]
    trees += [(n, f"{out}/{n}.treefile") for n in SCHEMES if ok(f"{out}/{n}.treefile")]
    inn = {t for t, r in T.items() if r["gtdb_species"] != "outgroup"}
    res = {}
    for n, p in trees:
        with open(p) as fh:
            root = newick(fh.read())
        have = inn & set(tips(root))
        c = ingroup_clade(root, have)
        res[n] = None if c is None else splits(c, {})
    by = {}
    for t in inn:
        by.setdefault(T[t]["gtdb_genus"], set()).add(t)
    tests = [(f"{NAMES.get(g, g)} monofiletico", v) for g, v in sorted(by.items()) if len(v) > 1]
    tests += [("ramo de mina (4 generos)", set().union(*(by.get(g, set()) for g in MINE4))),
              ("Duriniplasma + JBMFVL01", by.get("JAMCUS01", set()) | by.get("JBMFVL01", set())),
              ("Elrondiplasma + Lutacidiplasma + JAKIVR01", set().union(*(
                  by.get(g, set()) for g in ("JAKIWV01", "Lutacidiplasma", "JAKIVR01")))),
              ("Lutacidiplasma + JAKIVR01", by.get("Lutacidiplasma", set())
               | by.get("JAKIVR01", set()))]

    print("\n=== RESUMO ===")
    print(f"Heterogeneidade de composicao entre taxons (soma das diferencas de frequencia;"
          f" 0 = identica)")
    print(f"  20 aminoacidos {m20:.3f}")
    for name, groups in SCHEMES.items():
        r = recode(seqs, groups)
        m6, _, _ = composition_spread(r, "ABCDEF")
        print(f"  {name:14s} {m6:.3f}")
    print("\nSuporte dos clados: SH-aLRT/UFBoot; NAO = o grupo nao aparece na arvore")
    print(f"{'':44s}" + "".join(n[:13].rjust(14) for n, _ in trees))
    print(f"{'ordem monofiletica':44s}"
          + "".join(("sim" if res[n] else "NAO").rjust(14) for n, _ in trees))
    for label, want in tests:
        if len(want) < 2:
            continue
        cell = []
        for n, _ in trees:
            if not res[n]:
                cell.append("-")
                continue
            v = res[n].get(frozenset(want))
            cell.append("NAO" if v is None else (v or "sem valor"))
        print(f"{label:44s}" + "".join(x.rjust(14) for x in cell))
    ref = res.get("principal")
    if ref:
        print(f"\nNos da arvore principal recuperados ({len(ref)} nos internos)")
        for n, _ in trees[1:]:
            if res[n]:
                print(f"  {n:14s} {len(set(ref) & set(res[n]))} de {len(ref)}")
    z = f"{out}/recodificacao_uba184.zip"
    with zipfile.ZipFile(z + ".part", "w", zipfile.ZIP_DEFLATED) as zf:
        for n in SCHEMES:
            for e in (".treefile", ".iqtree"):
                if ok(f"{out}/{n}{e}"):
                    zf.write(f"{out}/{n}{e}", f"{n}{e}")
    os.replace(z + ".part", z)
    print("\nCOMO LER")
    print("  Se Duriniplasmataceae e o ramo de mina se mantiverem bem sustentados nas duas")
    print("  recodificacoes, eles nao sao artefato de composicao. Se cairem so aqui, sao.")
    print(f"\nMande este arquivo:\n  {z.replace(base, real)}")
    print("=== TERMINADO: recodificacao_uba184.py ===")


if __name__ == "__main__":
    main()
