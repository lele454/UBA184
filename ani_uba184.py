#!/usr/bin/env python3
"""ANI entre todos os genomas HQ de Lutacidiplasmatales (skani).

Para cada uma das 5 especies do artigo: ANI do genoma-tipo com os genomas da mesma especie e
com a especie mais proxima. Confere tambem as outras especies da ordem.
Usa os genomas que ja estao no HD. Pode rodar junto com a arvore.

Uso:
    python3 ~/Downloads/ani_uba184.py --cpu 2
"""
import argparse
import csv
import glob
import os
import shutil
import statistics as st
import subprocess
import sys

HD = os.environ.get("UBA184_DATA", "data/UBA184")
TYPES = {"s__JAMCUS01 sp023379385": ("GCA_027324445.1", "Duriniplasma moriae"),
         "s__JAJYEA01 sp021809545": ("GCA_027387225.1", "Gimliplasma peregrinum"),
         "s__JAJZYH01 sp021798195": ("GCA_021798195.1", "Baliniplasma tonglingense"),
         "s__JAKAAX01 sp021802125": ("GCA_027376565.1", "Gloiniplasma banpoense"),
         "s__JAKIWV01 sp963773945": ("GCA_963773945.1", "Elrondiplasma danicum")}
CUT, MIN_AF = 95.0, 50.0        # mesma especie: ANI >= 95% e fracao alinhada >= 50%


def ok(p):
    return os.path.exists(p) and os.path.getsize(p) > 0


def find_skani():
    hit = [shutil.which("skani")] if shutil.which("skani") else [
        h for b in ("~/micromamba", "~/.local/share/mamba", "~/miniconda3", "~/miniforge3")
        for h in sorted(glob.glob(os.path.expanduser(f"{b}/envs/*/bin/skani")))]
    if not hit:
        sys.exit("ERRO: nao achei o skani. Instale com:\n  micromamba create -y -n skani "
                 "-c conda-forge -c bioconda skani\ne rode este script de novo.")
    return hit[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=HD)
    ap.add_argument("--cpu", type=int, default=2)
    a = ap.parse_args()
    out, gdir = f"{a.base}/11_ani", f"{a.base}/01_genomas_hq"
    tab = f"{a.base}/00_censo/uba184_genomes_env.tsv"
    if not ok(tab):
        sys.exit(f"ERRO: nao achei {tab} (o HD esta montado?)")
    skani = find_skani()
    with open(tab, encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["quality"] == "HQ"]
    sp = {}
    for r in rows:
        x = r["accession"]
        sp[x[3:] if x[:3] in ("GB_", "RS_") else x] = r["species"]
    miss = [x for x in sp if not ok(f"{gdir}/{x}.fna")]
    if miss:
        print(f"AVISO: {len(miss)} genomas sem .fna ficam de fora:", ", ".join(miss[:5]))
    G = sorted(x for x in sp if x not in set(miss))
    lost = [n for s, (t, n) in TYPES.items() if t not in G or sp[t] != s]
    if lost:
        sys.exit("ERRO: genoma-tipo ausente ou em outra especie: " + ", ".join(lost))
    os.makedirs(out, exist_ok=True)
    with open(f"{out}/genomes.txt", "w") as fh:
        fh.writelines(f"{gdir}/{x}.fna\n" for x in G)

    print(f"Comparando {len(G)} genomas entre si", flush=True)
    raw = f"{out}/skani_all.tsv"
    r = subprocess.run([skani, "dist", "--ql", f"{out}/genomes.txt", "--rl",
                        f"{out}/genomes.txt", "--medium", "-t", str(a.cpu), "-o", raw + ".part"],
                       capture_output=True, text=True)
    if r.returncode or not ok(raw + ".part"):
        sys.exit("ERRO: o skani falhou: " + r.stderr.strip()[-500:])
    os.replace(raw + ".part", raw)
    A = {}
    with open(raw, newline="") as fh:
        for d in csv.DictReader(fh, delimiter="\t"):
            x, y = (os.path.basename(d[k])[:-4] for k in ("Ref_file", "Query_file"))
            if x != y:
                v = (float(d["ANI"]), max(float(d["Align_fraction_ref"]),
                                          float(d["Align_fraction_query"])))
                k = frozenset((x, y))
                A[k] = max(A.get(k, (0, 0)), v)
    ver = subprocess.run([skani, "--version"], capture_output=True, text=True).stdout.strip()

    by = {}
    for x in G:
        by.setdefault(sp[x], []).append(x)
    near, within = {}, {}
    for k, v in A.items():
        x, y = tuple(k)
        if sp[x] == sp[y]:
            within.setdefault(sp[x], []).append((v[0], v[1], x, y))
        else:
            for s, o in ((sp[x], sp[y]), (sp[y], sp[x])):
                near[s] = max(near.get(s, (0, 0, "", "", "")), (v[0], v[1], o, x, y))
    with open(f"{out}/ani_species.tsv", "w") as fh:
        fh.write("species\tproposed_name\tgenomes\tmin_ANI_within\tmedian_ANI_within\t"
                 "nearest_species\tANI_nearest\tAF_nearest\n")
        for s in sorted(by):
            w = [v[0] for v in within.get(s, [])]
            n = near.get(s)
            fh.write("\t".join([s, TYPES.get(s, ("", ""))[1], str(len(by[s])),
                                f"{min(w):.2f}" if w else "", f"{st.median(w):.2f}" if w else "",
                                n[2] if n else "none detected", f"{n[0]:.2f}" if n else "",
                                f"{n[1]:.1f}" if n else ""]) + "\n")

    print("\n=== RESUMO ===")
    print(f"{ver}; {len(G)} genomas; {len(by)} especies")
    print(f"Mesma especie: ANI >= {CUT:g}% e fracao alinhada >= {MIN_AF:g}%")
    for s, (t, name) in TYPES.items():
        mates = [x for x in by[s] if x != t]
        v = [A.get(frozenset((t, x))) for x in mates]
        got = [x for x in v if x]
        print(f"\n{name} (tipo {t}; {len(by[s])} genomas HQ)")
        if got:
            bad = len(v) - sum(x[0] >= CUT and x[1] >= MIN_AF for x in got)
            print(f"  Tipo x mesma especie: ANI {min(x[0] for x in got):.2f} a "
                  f"{max(x[0] for x in got):.2f} (mediana {st.median(x[0] for x in got):.2f}); "
                  f"fracao alinhada minima {min(x[1] for x in got):.0f}%; fora do criterio: "
                  f"{bad} de {len(v)}")
        elif mates:
            print("  Tipo x mesma especie: NENHUMA semelhanca detectada")
        best = max(((A[k], x) for x in G if sp[x] != s
                    for k in [frozenset((t, x))] if k in A), default=None)
        if best:
            (ani, af), x = best
            same = ani >= CUT and af >= MIN_AF
            print(f"  Tipo x especie mais proxima: {ani:.2f}% (fracao alinhada {af:.0f}%), "
                  f"{sp[x]} -> {'NAO SEPARA' if same else 'especie distinta'}")
        else:
            print("  Tipo x outras especies: nada detectado (abaixo de ~80%) -> especie distinta")
    print("\nTODA A ORDEM")
    merge = sorted({(round(v[0], 2), round(v[1]), *sorted((sp[x], sp[y])))
                    for k, v in A.items() for x, y in [tuple(k)]
                    if sp[x] != sp[y] and v[0] >= CUT and v[1] >= MIN_AF}, reverse=True)
    pairs = {}
    for ani, af, s, o in merge:
        pairs.setdefault((s, o), (ani, af))
    print(f"  Pares de especies que o ANI juntaria: {len(pairs)}")
    for (s, o), (ani, af) in list(pairs.items())[:15]:
        print(f"    {s} x {o}: {ani}% (fracao {af}%)")
    low = {s: min(v[0] for v in w) for s, w in within.items() if min(v[0] for v in w) < CUT}
    print(f"  Especies com algum par interno abaixo de {CUT:g}%: {len(low)}")
    for s, v in sorted(low.items(), key=lambda i: i[1])[:15]:
        print(f"    {s}: {v:.2f}%")
    print("\nTabela por especie:", f"{out}/ani_species.tsv")
    print("=== TERMINADO: ani_uba184.py ===")


if __name__ == "__main__":
    main()
