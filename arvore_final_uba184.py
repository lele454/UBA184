#!/usr/bin/env python3
"""Arvores finais de Lutacidiplasmatales: a da ordem e as de quatro genes.

1. Genomas da arvore anterior, com os genomas-tipo das 5 especies do artigo.
2. Arvores de PstC, PstA, Acr3 e da bomba de protons: as versoes divergentes de generos
   diferentes ficam juntas?
3. Arvore da ordem: GToTree (marcadores Archaea) e IQ-TREE, UFBoot e SH-aLRT.
4. Segunda arvore da ordem com modelo de mistura (C20, PMSF), para os ramos profundos.
Todo o resultado sai no terminal, no RESUMO.
Pode ser interrompido e retomado. Precisa do arvore_uba184.py na mesma pasta.

Uso:
    python3 ~/Downloads/arvore_final_uba184.py --cpu 4
"""
import argparse
import csv
import os
import re
import shutil
import statistics as st
import subprocess
import sys
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    from arvore_uba184 import HD, find_bin, ingroup_clade, newick, ok, supported, tip, tips
except ImportError:
    sys.exit("ERRO: deixe este script na mesma pasta do arvore_uba184.py.")

TYPES = {"s__JAMCUS01 sp023379385": ("GCA_027324445.1", "Duriniplasma moriae"),
         "s__JAJYEA01 sp021809545": ("GCA_027387225.1", "Gimliplasma peregrinum"),
         "s__JAJZYH01 sp021798195": ("GCA_021798195.1", "Baliniplasma tonglingense"),
         "s__JAKAAX01 sp021802125": ("GCA_027376565.1", "Gloiniplasma banpoense"),
         "s__JAKIWV01 sp963773945": ("GCA_963773945.1", "Elrondiplasma danicum")}
NAMES = {"JAMCUS01": "Duriniplasma", "JAJYEA01": "Gimliplasma", "JAJZYH01": "Baliniplasma",
         "JAKAAX01": "Gloiniplasma", "JAKIWV01": "Elrondiplasma"}
GENES = {"pstC": "K02037", "pstA": "K02038", "acr3": "K03325", "H-ATPase": "K01535"}
MINE4 = ("JAJYEA01", "JAJZYH01", "JAKAAX01", "JAKATE01")


def splits(n, out):
    """conjunto de folhas -> suporte, para cada no interno do grupo."""
    t = frozenset(tips(n))
    if n.kids:
        out[t] = n.name
        for k in n.kids:
            splits(k, out)
    return out


def iq(cmd, prefix):
    if os.path.exists(prefix + ".done"):    # o .treefile aparece antes de a analise acabar
        return
    print("  rodando; acompanhe em", prefix + ".log", flush=True)
    r = subprocess.run(cmd + ["--prefix", prefix], stdout=subprocess.DEVNULL)
    if r.returncode or not ok(prefix + ".treefile"):
        sys.exit(f"ERRO: o IQ-TREE falhou. Me mande o fim de {prefix}.log")
    open(prefix + ".done", "w").close()


def gene_seqs(base, out, S):
    """{gene: {id: dados}}: uma sequencia por especie, de preferencia a do genoma da arvore."""
    thr, sp, H = {}, {}, {}
    with open(f"{base}/09_limiar/scores.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            thr[r["ko"]] = float(r["threshold"])
    with open(f"{base}/08_genomica/genome_features.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sp[r["genome"]] = r["species"]
    with open(f"{base}/09_limiar/best_hits.faa") as fh:
        for x in fh.read().split(">")[1:]:
            h, q = x.split("\n", 1)
            ko, g, _, genus, score = h.split("|")
            H.setdefault(ko, []).append(dict(genome=g, genus=genus, species=sp[g],
                                             r=float(score) / thr[ko], seq="".join(q.split())))
    reps, env = {v["acc"] for v in S.values()}, {v["species"]: v["main_environment"]
                                                 for v in S.values()}
    res = {}
    for name, ko in GENES.items():
        hit = [h for h in H.get(ko, []) if h["r"] >= .5]
        if not hit:
            continue
        size = st.median(len(h["seq"]) for h in hit)
        best = {}
        for h in sorted(hit, key=lambda h: (h["genome"] in reps, h["r"])):
            if len(h["seq"]) >= .7 * size:
                best[h["species"]] = h
        if len(best) < 8:
            continue
        res[name] = {tip(h["genome"]): dict(h, env=env.get(h["species"], ""))
                     for h in best.values()}
        with open(f"{out}/{name}.faa", "w") as fh:
            for i, h in res[name].items():
                fh.write(f">{i}\n{h['seq']}\n")
    return res


def align(name, out, mafft, cpu):
    aln = f"{out}/{name}.aln"
    if ok(aln):
        return aln
    r = subprocess.run([mafft, "--localpair", "--maxiterate", "1000", "--quiet", "--thread",
                        str(cpu), f"{out}/{name}.faa"], capture_output=True, text=True)
    if r.returncode or ">" not in r.stdout:
        sys.exit(f"ERRO: o MAFFT falhou em {name}: {r.stderr.strip()[-300:]}")
    A = {x.split("\n", 1)[0].split()[0]: "".join(x.split("\n")[1:])
         for x in r.stdout.split(">")[1:]}
    cols = [c for c in zip(*A.values()) if c.count("-") <= .3 * len(A)]
    with open(aln + ".part", "w") as fh:
        for i, k in enumerate(A):
            fh.write(f">{k}\n{''.join(c[i] for c in cols)}\n")
    os.replace(aln + ".part", aln)
    return aln


def best_edge(root, yes, no):
    """Ramo que melhor separa dois grupos: (erros, suporte, lado do grupo 'yes')."""
    every, best = set(tips(root)), None
    for t, sup in splits(root, {}).items():
        if len(t) < 2 or len(every - t) < 2:
            continue
        for side in (set(t), every - t):
            err = len(yes - side) + len(no & side)
            if best is None or (err, not supported(sup)) < best[0]:
                best = ((err, not supported(sup)), sup, side)
    return (best[0][0], best[1], best[2]) if best else None


def gene_report(name, D, tree):
    with open(tree) as fh:
        root = newick(fh.read())
    every = set(tips(root))
    gen = lambda x: NAMES.get(D[x]["genus"], D[x]["genus"])
    count = lambda ids: ", ".join(f"{g} {n}" for g, n in sorted(
        {g: sum(gen(x) == g for x in ids) for g in {gen(x) for x in ids}}.items(),
        key=lambda v: -v[1])) or "nenhum"
    print(f"\n{name}: {len(every)} especies")
    low = {x for x in every if D[x]["r"] < 1}
    if name.startswith("pst") and len(low) > 1 and len(every - low) > 1:
        err, sup, side = best_edge(root, low, every - low)
        print(f"  Divergentes (abaixo do limiar): {len(low)}; comuns: {len(every - low)}")
        print(f"  Ramo que melhor as separa: suporte {sup or 'sem valor'}; "
              f"fora do lugar: {err} de {len(every)}")
        print("  Lado divergente:", count(side))
        print("  Lado comum:     ", count(every - side))
        for nm, x in (("divergente", side), ("comum", every - side)):
            m = sum(D[i]["env"] == "acid mine / tailings" for i in x)
            print(f"  Especies de mina no lado {nm}: {m} de {len(x)}")
    E = splits(root, {})
    for g in sorted({gen(x) for x in every}):
        t = frozenset(x for x in every if gen(x) == g)
        if len(t) < 2 or len(every - t) < 2:
            continue
        sup = E.get(t, E.get(frozenset(every - t)))
        print(f"  {g:16s}{len(t):3d} especies: "
              + (f"grupo unico, suporte {sup or 'sem valor'}" if sup is not None
                 else "NAO formam grupo unico"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=HD)
    ap.add_argument("--link", default="~/uba184", help="atalho sem espaco para o GToTree")
    ap.add_argument("--cpu", type=int, default=4)
    ap.add_argument("--mem", default="60%", help="limite de memoria do IQ-TREE")
    ap.add_argument("--sem-pmsf", action="store_true", help="pula a segunda arvore")
    a = ap.parse_args()
    real, base = os.path.expanduser(a.base), os.path.expanduser(a.link)
    if not ok(f"{real}/04_arvore/tree_tips.tsv"):
        sys.exit(f"ERRO: nao achei {real}/04_arvore/tree_tips.tsv (o HD esta montado?)")
    if not os.path.lexists(base):
        os.symlink(real, base)
    elif not os.path.islink(base) or os.path.realpath(base) != os.path.realpath(real):
        sys.exit(f"ERRO: {base} existe e nao aponta para {real}. Use --link.")
    old, out, pdir = f"{base}/04_arvore", f"{base}/10_arvore_final", f"{base}/02_proteinas"
    os.makedirs(out + "/faa", exist_ok=True)

    print("[1/4] Genomas")
    with open(f"{old}/tree_tips.tsv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    lack = set(TYPES) - {r["species"] for r in rows}
    if lack:
        sys.exit("ERRO: especies ausentes da arvore anterior: " + ", ".join(sorted(lack)))
    S, og, swap = {}, [], 0
    for r in rows:
        acc = re.sub(r"_(\d+)$", r".\1", r["tip"])
        if r["species"] == "outgroup":
            og.append((r["tip"], acc, r["genus"]))
            continue
        new, name = TYPES.get(r["species"], (acc, ""))
        swap += new != acc
        S[tip(new)] = dict(r, tip=tip(new), acc=new, g=r["genus"].replace("g__", ""),
                           proposed=name)
    need = [v["acc"] for v in S.values()] + [x[1] for x in og]
    miss = [x for x in need if not ok(f"{pdir}/{x}.faa")]
    if miss:
        sys.exit("ERRO: faltam proteinas de: " + ", ".join(miss))
    with open(f"{out}/faa_list.txt", "w") as fh:
        for x in need:
            dst = f"{out}/faa/{tip(x)}.faa"
            if not ok(dst):
                shutil.copyfile(f"{pdir}/{x}.faa", dst)
            fh.write(dst + "\n")
    with open(f"{out}/final_tips.tsv", "w", encoding="utf-8") as fh:
        fh.write("tip\taccession\tgtdb_species\tgtdb_genus\tproposed_genus\tproposed_species"
                 "\ttype_genome\tmain_environment\thq_genomes\n")
        for t, v in S.items():
            fh.write("\t".join([t, v["acc"], v["species"], v["g"], NAMES.get(v["g"], ""),
                                v["proposed"], "yes" if v["proposed"] else "",
                                v["main_environment"], v["hq_genomes"]]) + "\n")
        for t, x, o in og:
            fh.write(f"{t}\t{x}\toutgroup\t{o}\t\t\t\t\t\n")
    print(f"  {len(S)} especies + {len(og)} externos; {swap} representantes trocados pelo tipo")

    print("[2/4] Arvores dos genes")
    iqtree = find_bin(["iqtree3", "iqtree2", "iqtree"], "gtotree")
    for p in ("09_limiar/scores.tsv", "09_limiar/best_hits.faa",
              "08_genomica/genome_features.tsv"):
        if not ok(f"{base}/{p}"):
            sys.exit(f"ERRO: nao achei {real}/{p}. Rode antes o confere_limiar_uba184.py.")
    os.makedirs(f"{out}/genes", exist_ok=True)
    genes = gene_seqs(base, f"{out}/genes", S)
    try:
        mafft = find_bin(["mafft"])
    except SystemExit:
        sys.exit("ERRO: nao achei o MAFFT. Instale com:\n  micromamba install -n gtotree "
                 "-c conda-forge -c bioconda mafft")
    for g in genes:
        print(f"  {g}: {len(genes[g])} especies", flush=True)
        iq([iqtree, "-s", align(g, f"{out}/genes", mafft, a.cpu), "-m", "MFP", "--mset",
            "LG,Q.pfam,WAG", "-B", "1000", "-alrt", "1000", "-T", str(a.cpu), "--seed", "184"],
           f"{out}/genes/{g}")

    print("[3/4] Arvore da ordem (GToTree e IQ-TREE)", flush=True)
    aln = f"{out}/gtotree/Aligned_SCGs.faa"
    if not ok(aln):
        gtt = find_bin(["GToTree"], "gtotree")
        mamba = os.environ.get("MAMBA_EXE") or shutil.which("micromamba") or \
            os.path.expanduser("~/.local/bin/micromamba")
        if not os.path.exists(mamba):
            sys.exit("ERRO: nao achei o executavel micromamba.")
        shutil.rmtree(f"{out}/gtotree", ignore_errors=True)
        with open(f"{out}/gtotree.log", "w") as log:
            r = subprocess.run([mamba, "run", "-p", os.path.dirname(os.path.dirname(gtt)),
                                "GToTree", "-A", f"{out}/faa_list.txt", "-H", "Archaea", "-j",
                                str(a.cpu), "-N", "-o", f"{out}/gtotree"], cwd=out, stdout=log,
                               stderr=subprocess.STDOUT)
        if r.returncode or not ok(aln):
            sys.exit(f"ERRO: o GToTree falhou. Me mande o fim de {out}/gtotree.log")
    names, sites = [], 0
    with open(aln) as fh:
        for line in fh:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
            elif len(names) == 1:
                sites += len(line.strip())
    gone = sorted(set(S) - set(names))
    print(f"  {len(names)} taxons, {sites} posicoes"
          + (f"; RETIRADOS pelo GToTree: {', '.join(gone)}" if gone else ""))
    lost = [v["proposed"] for t, v in S.items() if t in gone and v["proposed"]]
    if lost:
        sys.exit("ERRO: o GToTree retirou genoma-tipo: " + ", ".join(lost))
    if not any(x[0] in names for x in og):
        sys.exit("ERRO: nenhum grupo externo ficou no alinhamento.")
    main_tree = f"{out}/final"
    iq([iqtree, "-s", aln, "-m", "MFP", "--mset", "LG,Q.pfam", "--mrate", "I+G,R",
        "-B", "1000", "-alrt", "1000", "-T", str(a.cpu), "--seed", "184"], main_tree)

    trees = [("principal", main_tree)]
    if not a.sem_pmsf:
        print("[4/4] Arvore com modelo de mistura (pode demorar)", flush=True)
        iq([iqtree, "-s", aln, "-m", "LG+C20+F+G", "-ft", main_tree + ".treefile", "-B", "1000",
            "-alrt", "1000", "-T", str(a.cpu), "-mem", a.mem, "--seed", "184"],
           f"{out}/pmsf")
        trees.append(("PMSF C20", f"{out}/pmsf"))
    else:
        print("[4/4] Segunda arvore pulada")

    sys.setrecursionlimit(10000)
    inn = set(S) & set(names)
    by = {}
    for t in inn:
        by.setdefault(S[t]["g"], set()).add(t)
    tests = [(f"{NAMES.get(g, g)} monofiletico", v) for g, v in sorted(by.items()) if len(v) > 1]
    tests += [("ramo de mina (4 generos)", set().union(*(by.get(g, set()) for g in MINE4))),
              ("Duriniplasma + JBMFVL01", by.get("JAMCUS01", set()) | by.get("JBMFVL01", set())),
              ("Elrondiplasma + Lutacidiplasma + JAKIVR01", set().union(*(
                  by.get(g, set()) for g in ("JAKIWV01", "Lutacidiplasma", "JAKIVR01")))),
              ("Lutacidiplasma + JAKIVR01", by.get("Lutacidiplasma", set())
               | by.get("JAKIVR01", set()))]
    res = {}
    for n, p in trees:
        with open(p + ".treefile") as fh:
            c = ingroup_clade(newick(fh.read()), inn)
        res[n] = None if c is None else splits(c, {})
    model = "?"
    if ok(main_tree + ".iqtree"):
        with open(main_tree + ".iqtree") as fh:
            m = re.search(r"Model of substitution: (\S+)", fh.read())
            model = m.group(1) if m else "?"
    print("\n=== RESUMO ===")
    print("ARVORE DA ORDEM")
    print(f"Especies: {len(inn)}; externos: {len(names) - len(inn)}; posicoes: {sites}; "
          f"modelo: {model}")
    print("Suporte: SH-aLRT/UFBoot; NAO = o grupo nao aparece na arvore")
    print(f"{'':44s}" + "".join(n.rjust(14) for n, _ in trees))
    print(f"{'ordem monofiletica':44s}"
          + "".join(("sim" if res[n] else "NAO").rjust(14) for n, _ in trees))
    for label, want in tests:
        if len(want) < 2:
            continue
        cell = [(res[n].get(frozenset(want), "NAO") or "sem valor") if res[n] else "-"
                for n, _ in trees]
        print(f"{label:44s}" + "".join(x.rjust(14) for x in cell))
    if len(trees) == 2 and all(res.values()):
        x, y = (set(res[n]) for n, _ in trees)
        print(f"Nos iguais nas duas arvores: {len(x & y)} de {max(len(x), len(y))}")
    print("\nARVORES DOS GENES")
    for g in genes:
        gene_report(g, genes[g], f"{out}/genes/{g}.treefile")
    with open(f"{out}/genes/gene_tips.tsv", "w") as fh:
        fh.write("gene\ttip\tgenus\tspecies\tenvironment\tscore_ratio\n")
        for g, d in genes.items():
            for i, h in d.items():
                fh.write(f"{g}\t{i}\t{h['genus']}\t{h['species']}\t{h['env']}\t{h['r']:.3f}\n")
    z = f"{out}/arvore_final_uba184.zip"
    with zipfile.ZipFile(z + ".part", "w", zipfile.ZIP_DEFLATED) as zf:
        for _, p in trees:
            for e in (".treefile", ".iqtree"):
                if ok(p + e):
                    zf.write(p + e, os.path.basename(p + e))
        for g in genes:
            zf.write(f"{out}/genes/{g}.treefile", f"{g}.treefile")
        zf.write(f"{out}/genes/gene_tips.tsv", "gene_tips.tsv")
        zf.write(f"{out}/final_tips.tsv", "final_tips.tsv")
    os.replace(z + ".part", z)
    print("\nPara as figuras, os arquivos estao em:\n  " + z.replace(base, real))
    print("=== TERMINADO: arvore_final_uba184.py ===")


if __name__ == "__main__":
    main()
