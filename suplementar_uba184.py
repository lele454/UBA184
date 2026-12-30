#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
suplementar_uba184.py  -  monta as tabelas suplementares do artigo

As analises deixaram TSVs espalhados de 08_genomica a 27_genes_heme. Isto
junta, numera, legenda e escreve um unico lugar para anexar a submissao.

O QUE ELE NAO FAZ
  Nao inventa tabela que nao existe. Cada item tem padroes de nome; o que nao
  for encontrado sai na lista de FALTANDO, com os padroes procurados, para
  voce me dizer o nome certo. Uma suplementar com uma tabela faltando e um
  problema; uma com uma tabela errada e pior.

  Tambem nao monta a tabela dos taxa descritos (genoma-tipo, etimologia,
  protologo). Aquilo e texto de nomenclatura, nao despejo de dados, e tem de
  ser escrito a mao.

S1 E MONTADA, NAO COPIADA
  Junta genome_features, final_tips e os metadados de BioSample num quadro so
  por genoma, que e o que um revisor abre primeiro.

SAIDAS
    28_suplementar/Table_S*.tsv        uma por item
    28_suplementar/SUPPLEMENTARY.md    as legendas, em ingles, para colar
    28_suplementar/Supplementary_Tables.xlsx   se houver openpyxl

COMO RODAR
    python3 suplementar_uba184.py
"""

import os, sys, csv, glob, shutil
from collections import defaultdict, OrderedDict

NOMES = {"JAJYEA01": "Gimliplasma", "JAKAAX01": "Gloiniplasma",
         "JAJZYH01": "Baliniplasma", "JAMCUS01": "Duriniplasma",
         "JAKIWV01": "Elrondiplasma"}
JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
MAX_XLSX = 100000

# arquivos intermediarios que nao sao tabela suplementar.  O .pid e a saida
# crua do DIAMOND, sem cabecalho: na primeira versao ela entrou na planilha
# com a primeira linha de dados virando cabecalho.
EXCLUI = (".pid.tsv", ".dmnd", ".log", "_scratch", ".parcial")

# Os scripts foram escritos em portugues e os cabecalhos foram direto para a
# suplementar.  Traduzo na copia em vez de reescrever dez scripts, para nao
# arriscar quebrar analise que ja rodou e esta conferida.
TRAD_CAB = {
 "genoma": "genome", "genomas": "n_genomes", "especie": "species",
 "especies": "n_species", "genero": "genus", "generos": "genera",
 "grupo": "group", "completude": "completeness", "contaminacao": "contamination",
 "tamanho": "size", "medida": "measure", "unidade": "unit",
 "mediana": "median", "nome": "name", "proteina": "protein",
 "ordem": "order", "classe": "class", "situacao": "status",
 "veredito": "verdict", "papel": "role", "par": "pair", "pct": "pct",
 "distancia": "distance", "span": "span", "genes": "genes",
 "contig": "contig", "ko": "KO", "gene": "gene",
 "riqueza_ko": "total_KOs", "n_dos_21": "n_of_21_genes",
 "n_dos_6": "n_of_6_genes", "genes_heme_de_6": "heme_genes_of_6",
 "n_especies": "n_species", "n_genomas": "n_genomes", "n_genes": "n_genes",
 "n_contigs": "n_contigs", "n_pontas": "n_tips", "n_inteiros": "n_whole",
 "n_particoes": "n_partitions", "n_dominante": "n_dominant",
 "n_partidos": "n_split", "n_bordas": "n_borders",
 "tercil1": "tertile_1", "tercil2": "tertile_2", "tercil3": "tertile_3",
 "d_todas": "d_all", "p_todas": "P_all", "q_todas": "q_all",
 "d_semTermal": "d_no_thermal", "q_semTermal": "q_no_thermal",
 "d_semRamo": "d_no_mine_clade", "p_semRamo": "P_no_mine_clade",
 "q_semRamo": "q_no_mine_clade",
 "d_soLuta": "d_within_Lutacidiplasma", "q_soLuta": "q_within_Lutacidiplasma",
 "mesma_direcao_sem_ramo": "same_direction_without_mine_clade",
 "associado": "associated",
 "mina_sim_duvida_nao": "mine_present_uncertain_absent",
 "outras_sim_duvida_nao": "others_present_uncertain_absent",
 "q_duvida_excluida": "q_uncertain_as_absent",
 "q_duvida_presente": "q_uncertain_as_present",
 "q_so_rebuscados_excluida": "q_rescreened_uncertain_as_absent",
 "q_so_rebuscados_presente": "q_rescreened_uncertain_as_present",
 "resiste_nas_duas": "robust_under_both_rules",
 "conjunto": "gene_set", "subunidades_no_genoma": "subunits_in_genome",
 "subunidades_no_aglomerado": "subunits_in_cluster",
 "genes_no_aglomerado": "genes_in_cluster",
 "subunidades_procuradas": "subunits_searched",
 "subunidades_com_algum_acerto": "subunits_with_any_hit",
 "genomas_com_3+": "genomes_with_3_or_more",
 "genomas_com_par_adjacente": "genomes_with_adjacent_pair",
 "destes_mistos": "of_these_mixed", "P_do_nulo": "P_from_null",
 "generos_do_par": "genera_with_pair",
 "gene_inicial": "first_gene", "gene_final": "last_gene",
 "span_em_genes": "span_in_genes", "span_genes": "span_in_genes",
 "operon_misto": "mixed_operon", "acima_do_limiar": "above_threshold",
 "candidatas": "candidates",
 "contig_nuo": "nuo_contig", "contig_hid4": "hydrogenase4_contig",
 "genes_entre": "genes_between",
 "maior_bloco": "largest_block", "maior_salto": "largest_gap",
 "duas_nuvens": "two_clouds",
 "n_flanco_esq": "n_left_flank", "n_flanco_dir": "n_right_flank",
 "com_via_completa": "with_complete_pathway", "com_bloco": "with_block",
 "internas": "internal_borders", "de_ponta": "at_contig_end",
 "pct_interna": "pct_internal", "corte_interno": "internal_cut",
 "pct_dominante": "pct_dominant", "particao_dominante": "dominant_partition",
 "folga_esq": "left_margin", "folga_dir": "right_margin",
 "borda_esq_interna": "left_border_internal",
 "borda_dir_interna": "right_border_internal",
 "um_contig": "one_contig", "dois_contigs": "two_contigs",
 "tres_ou_mais": "three_or_more", "mediana_contigs": "median_contigs",
 "n50_genes": "N50_in_genes", "bloco_atp": "ATP_synthase_block",
 "bloco_heme": "heme_block", "heme_presentes": "heme_genes_present",
 "heme_contigs": "heme_contigs",
 "heme_max_num_contig": "heme_max_on_one_contig",
 "heme_bloco": "heme_block", "atp_presentes": "ATP_subunits_present",
 "atp_bloco": "ATP_synthase_block", "frac_heme": "heme_fraction",
 "frac_atp": "ATP_fraction", "monofiletico": "monophyletic",
 "outras de mina": "other mine genera",
 "solo, turfa e agua": "soil, peat and water",
 "fonte termal": "hot spring",
 "acid mine / tailings (genomas)": "acid mine / tailings (genomes)",
 "freshwater (genomas)": "freshwater (genomes)",
 "hot spring / geothermal (genomas)": "hot spring / geothermal (genomes)",
 "not stated (genomas)": "not stated (genomes)",
 "peat / bog / fen (genomas)": "peat / bog / fen (genomes)",
 "sediment (unspecified) (genomas)": "sediment (unspecified) (genomes)",
 "soil (genomas)": "soil (genomes)",
}
TRAD_VAL = {
 "sim": "yes", "nao": "no", "NAO": "no", "duvida": "uncertain",
 "cla": "clan", "mina": "mine", "resto": "rest", "alvo": "target",
 "sobrevive": "survives", "cai": "fails", "nao testavel": "not testable",
 "todos iguais": "all agree", "DISCORDAM": "DISAGREE",
 "com_bloco": "with_block", "sem_via": "without_pathway",
 "mina_menos_resto": "mine_minus_rest", "genoma": "genome",
 "especie": "species", "completude": "completeness",
 "contaminacao": "contamination", "tamanho": "size", "misto": "mixed",
 "presente": "present", "ausente": "absent", "ruido": "noise",
 "montagem": "assembly", "inconclusivo": "inconclusive",
}
# palavras que denunciam portugues que escapou da traducao
PISTAS_PT = ("cao", "coes", "genero", "especie", "genoma", "grupo", "duvida",
             "nao", "sim", "maior", "menor", "media", "numero", "tamanho",
             "limiar", "aglomerado", "bloco", "borda", "folga", "particao",
             "vizinhan", "copia", "arvore", "ponta", "ramo")

def traduz_cab(c):
    c = (c or "").strip()
    return TRAD_CAB.get(c, TRAD_CAB.get(c.lower(), c))

def traduz_val(v):
    v = v if isinstance(v, str) else v
    return TRAD_VAL.get(v, v) if isinstance(v, str) else v

def suspeito(s):
    if not isinstance(s, str) or not s:
        return False
    if any(ch in s for ch in "áàâãéêíóôõúçÁÀÂÃÉÊÍÓÔÕÚÇ"):
        return True
    b = s.lower()
    return any(p in b for p in PISTAS_PT)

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
        if os.path.isdir(os.path.join(c, "08_genomica")):
            return c
    sys.exit("Nao achei a pasta UBA184.")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)
SAIDA = os.path.join(RAIZ, "28_suplementar")
try:
    os.makedirs(SAIDA, exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "28_suplementar")
    os.makedirs(SAIDA, exist_ok=True)
    print("   aviso: gravando fora do projeto")
print("saida:", SAIDA)

print("\n== pastas de analise encontradas")
for d in sorted(os.listdir(RAIZ)):
    p = os.path.join(RAIZ, d)
    if os.path.isdir(p) and d[:2].isdigit():
        n = len(glob.glob(os.path.join(p, "*.tsv")))
        print("   %-26s %2d tsv" % (d, n))

def acha(padroes):
    for pad in padroes:
        for p in sorted(glob.glob(os.path.join(RAIZ, pad))):
            if os.path.isfile(p) and os.path.getsize(p) > 0:
                return p
    return None

# ---------------------------------------------------------------- S1
print("\n== S1: montando o quadro dos genomas")
def le(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

gf = le(os.path.join(RAIZ, "08_genomica", "genome_features.tsv"))
tips = le(os.path.join(RAIZ, "10_arvore_final", "final_tips.tsv"))
AMB = {r["gtdb_species"]: r.get("main_environment", "")
       for r in tips if r["gtdb_species"] != "outgroup"}
a, b = JUNTAR
bios = {}
pbio = acha(["21_ambientes/sitios_biosample.tsv"])
if pbio:
    for r in le(pbio):
        g = r.get("genome") or r.get("accession")
        if g:
            bios[g] = r
    print("   metadados de BioSample: %d genomas" % len(bios))
else:
    print("   aviso: sitios_biosample.tsv nao encontrado; S1 sai sem os campos do sitio")

campos_bio = ["isolation_source", "geo_loc_name", "collection_date",
              "env_broad_scale", "env_medium", "depth", "bioproject"]
def genero(sp):
    t = (sp or "").replace("s__", "").split()
    return t[0] if t else ""
linhas_s1 = []
for r in gf:
    sp = r.get("species", "")
    if sp == b:
        sp = a
    ge = genero(sp)
    bb = bios.get(r["genome"], {})
    linhas_s1.append([
        r["genome"], sp, ge, NOMES.get(ge, ""), AMB.get(sp, ""),
        r.get("completeness", ""), r.get("contamination", ""),
        r.get("genome_size", ""), r.get("gc", r.get("gc_content", "")),
    ] + [bb.get(c, "") for c in campos_bio])
cab_s1 = ["genome", "gtdb_species", "gtdb_genus", "proposed_genus_name",
          "habitat", "completeness", "contamination", "genome_size_bp",
          "gc_percent"] + campos_bio
with open(os.path.join(SAIDA, "Table_S1_genomes.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(cab_s1)
    for l in linhas_s1:
        w.writerow(l)
print("   Table_S1_genomes.tsv: %d genomas, %d colunas"
      % (len(linhas_s1), len(cab_s1)))

# ---------------------------------------------------------------- lista
# (numero, titulo, legenda em ingles, padroes de origem)
ITENS = [
 ("S1", "Genomes analysed",
  "All 234 high-quality genomes with their GTDB species and genus, the genus "
  "name proposed here where one is proposed, assigned habitat, CheckM2 "
  "completeness and contamination, assembly size, GC content and the NCBI "
  "BioSample fields recovered for the sample. No BioSample records a measured "
  "pH or temperature.", ["28_suplementar/Table_S1_genomes.tsv"]),
 ("S2", "Species delimitation by ANI",
  "Pairwise average nucleotide identity and aligned fraction between genomes, "
  "with the species assignment that follows from the 95% ANI and 50% aligned "
  "fraction thresholds.",
  ["0*_ani/*.tsv", "*ani*/ani*.tsv", "*/ani_pairs.tsv", "*/ani.tsv"]),
 ("S3", "Genus delimitation by AAI",
  "Average amino acid identity between genomes, computed from reciprocal best "
  "hits, with the genus boundaries it supports.",
  ["*aai*/*.tsv", "*/aai_pairs.tsv", "*/aai.tsv"]),
 ("S4", "Habitat by genus",
  "Cross-tabulation of species by genus and habitat, showing that habitat is "
  "confounded with genus everywhere except within Lutacidiplasma.",
  ["21_ambientes/*genero*habitat*.tsv", "21_ambientes/*cruz*.tsv",
   "21_ambientes/*habitat*.tsv", "21_ambientes/*generos*.tsv"]),
 ("S5", "Site metadata from BioSample",
  "The NCBI BioSample attributes recovered for each genome, including the "
  "free-text descriptions of the geothermal sites. Temperature and pH are "
  "absent from all 234 records.",
  ["21_ambientes/sitios_biosample.tsv"]),
 ("S6", "Gene-habitat association, full screen",
  "Every testable KO, with the difference in prevalence between mine species "
  "and the rest, the P value from the phylogenetic null, the Benjamini-"
  "Hochberg false discovery rate, and the same quantities with the mine-only "
  "clade removed and within Lutacidiplasma alone.",
  ["14_juncao/teste*80*.tsv", "14_juncao/*teste*.tsv", "14_juncao/*mina*.tsv"]),
 ("S7", "Verification against KOfam thresholds",
  "For the re-searched KOs, the score-to-threshold ratio of the best hit in "
  "each genome, the species-level call under both scoring rules, and whether "
  "the association survives each.",
  ["14_juncao/verificacao_limiar_80.tsv"]),
 ("S8", "Completeness is not the explanation",
  "Completeness, contamination and assembly size by habitat group; total KO "
  "count per species; the correlation between completeness and gene content; "
  "and the mine-minus-rest difference for each robust gene within thirds of "
  "completeness.",
  ["22_completude/*.tsv"]),
 ("S9", "Gene order of the respiratory and sulfur loci",
  "Clustering of the Nuo-family subunits, hydrogenase-4, the sHdr genes and "
  "the terminal oxidases, with the permutation null and the positive and "
  "negative controls.",
  ["18_sintenia/*.tsv"]),
 ("S10", "The heme locus",
  "Clustering of the six heme biosynthesis genes against a prevalence-matched "
  "null, their order within the cluster, the partition of the genes across "
  "blocks in each genome, the distance from each block to the end of its "
  "contig, and the pairs of genes found adjacent in each genus.",
  ["23_sintenia_heme/*.tsv", "25_particao/*.tsv"]),
 ("S11", "Assembly fragmentation does not explain the heme arrangement",
  "Contig count and gene-N50 per genome against detection of the heme block, "
  "with the A/V-type ATP synthase operon as a paired within-genome control.",
  ["24_fragmentacao/*.tsv"]),
 ("S12", "Divergence and gene trees of the heme proteins",
  "Pairwise identity of each heme protein against its Lutacidiplasma "
  "counterparts, the distribution behind each median, and whether each genus "
  "forms a clan in the single-gene trees.",
  ["27_genes_heme/*.tsv"]),
 ("S13", "The clade carrying the rearrangement",
  "The smallest clade containing the three genera with the hemA-hemB "
  "adjacency, its support, and the monophyly of each genus in the species "
  "tree.", ["26_clado/*.tsv"]),
 ("S14", "Comparison of the four phylogenomic trees",
  "Ingroup nodes recovered by the PMSF, Dayhoff-6 and SR-6 analyses against "
  "the main tree, with support values and the compositional heterogeneity of "
  "each alignment.",
  ["*recodifica*/*.tsv", "*arvore*/*compara*.tsv", "*arvore*/*nos*.tsv",
   "1*_arvore*/*.tsv"]),
 ("S15", "Test for genomic islands",
  "Compositional analysis of the windows carrying each gene set, showing that "
  "no copy lies in an atypical window.",
  ["*ilhas*/*.tsv", "*island*/*.tsv"]),
 ("S16", "Predicted optimum pH",
  "GenomeSPOT predictions for every genome, with the control set used to "
  "check that the predictor separates known acidophiles from neutrophiles.",
  ["*acidofilia*/*.tsv", "*genomespot*/*.tsv", "*ph*/*.tsv", "*/*spot*.tsv"]),
]

print("\n== resolvendo as origens")
achados, faltando = OrderedDict(), []
for num, titulo, legenda, padroes in ITENS:
    arquivos = []
    for pad in padroes:
        for p in sorted(glob.glob(os.path.join(RAIZ, pad))):
            if any(x in os.path.basename(p) for x in EXCLUI):
                continue
            if os.path.isfile(p) and os.path.getsize(p) > 0 and p not in arquivos:
                arquivos.append(p)
        if arquivos and num != "S10":
            break
    if arquivos:
        achados[num] = (titulo, legenda, arquivos)
        print("   %-4s %-52s %d arquivo(s)" % (num, titulo[:52], len(arquivos)))
    else:
        faltando.append((num, titulo, padroes))
        print("   %-4s %-52s FALTANDO" % (num, titulo[:52]))

print("\n== copiando e traduzindo")
mapa, sobrou = [], []
for num, (titulo, legenda, arquivos) in achados.items():
    for k, p in enumerate(arquivos):
        base = os.path.splitext(os.path.basename(p))[0]
        if num == "S1":
            destino = os.path.basename(p)
        else:
            sufixo = "" if len(arquivos) == 1 else "_%s" % base
            destino = "Table_%s%s.tsv" % (num, sufixo)
        alvo = os.path.join(SAIDA, destino)
        with open(p, newline="") as fh:
            linhas = list(csv.reader(fh, delimiter="\t"))
        if not linhas:
            continue
        linhas[0] = [traduz_cab(c) for c in linhas[0]]
        for i in range(1, len(linhas)):
            linhas[i] = [traduz_val(v) for v in linhas[i]]
        with open(alvo, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            for l in linhas:
                w.writerow(l)
        nl = len(linhas) - 1
        # o que ficou parecendo portugues depois da traducao
        for c in linhas[0]:
            if suspeito(c):
                sobrou.append((destino, "cabecalho", c))
        for l in linhas[1:200]:
            for v in l:
                if suspeito(v) and len(v) < 40 and not v.startswith("GCA_"):
                    sobrou.append((destino, "valor", v))
        mapa.append((num, titulo, legenda, destino, os.path.relpath(p, RAIZ), nl))
        print("   %-36s <- %-42s %7d linhas" % (destino, os.path.relpath(p, RAIZ), nl))

# ---------------------------------------------------------------- legendas
md = ["# Supplementary material", "",
      "Tables produced by the analysis scripts in this repository. The source "
      "file of each is given so that every number can be traced to the step "
      "that produced it.", ""]
vistos = set()
for num, titulo, legenda, destino, origem, nl in mapa:
    if num not in vistos:
        md += ["## Table %s. %s" % (num, titulo), "", legenda, ""]
        vistos.add(num)
    md.append("- `%s` (%d rows), from `%s`" % (destino, nl, origem))
md.append("")
if faltando:
    md += ["## Not yet produced", ""]
    for num, titulo, _ in faltando:
        md.append("- **Table %s. %s**" % (num, titulo))
    md.append("")
md += ["## Written by hand, not generated", "",
       "- **Table of described taxa.** Type genome, assembly quality, size, "
       "GC, habitat and locality for each new species, genus and family, with "
       "the etymology and the protologue. This is nomenclature, not a data "
       "dump, and is written in the manuscript.", ""]
with open(os.path.join(SAIDA, "SUPPLEMENTARY.md"), "w") as fh:
    fh.write("\n".join(md))
print("\n   escrito: SUPPLEMENTARY.md")

# ---------------------------------------------------------------- xlsx
try:
    from openpyxl import Workbook
    from openpyxl.styles import Font
except ImportError:
    Workbook = None
if Workbook:
    wb = Workbook(); wb.remove(wb.active)
    grandes = []
    for num, titulo, legenda, destino, origem, nl in mapa:
        if nl > MAX_XLSX:
            grandes.append((destino, nl)); continue
        nome = ("%s_%s" % (num, os.path.splitext(destino)[0].replace(
            "Table_%s" % num, "").strip("_")))[:31].strip("_") or num
        k, base = 2, nome
        while nome in wb.sheetnames:
            nome = ("%s_%d" % (base[:28], k))[:31]; k += 1
        ws = wb.create_sheet(nome)
        with open(os.path.join(SAIDA, destino)) as fh:
            for i, linha in enumerate(csv.reader(fh, delimiter="\t")):
                ws.append(linha)
                if i == 0:
                    for c in ws[1]:
                        c.font = Font(bold=True)
    cam = os.path.join(SAIDA, "Supplementary_Tables.xlsx")
    wb.save(cam)
    print("   escrito: Supplementary_Tables.xlsx  (%d abas)" % len(wb.sheetnames))
    for d, n in grandes:
        print("      fora da planilha por tamanho (%d linhas): %s" % (n, d))
else:
    print("   sem openpyxl: so os TSV.  conda install openpyxl  para a planilha")

# ---------------------------------------------------------------- faltando
print("\n" + "=" * 70)
if sobrou:
    vistos, lista = set(), []
    for d, onde, s in sobrou:
        if (onde, s) not in vistos:
            vistos.add((onde, s)); lista.append((d, onde, s))
    print("PORTUGUES QUE ESCAPOU: %d termo(s) distinto(s)" % len(lista))
    print("=" * 70)
    print("   O artigo vai em ingles; isto nao pode ir junto.")
    for d, onde, s in lista[:50]:
        print("   %-34s %-10s %s" % (d[:34], onde, s))
    if len(lista) > 50:
        print("   ... e mais %d" % (len(lista) - 50))
    print("\n   Me mande esta lista que eu acrescento ao dicionario.")
else:
    print("NENHUM TERMO EM PORTUGUES RESTOU")
print("=" * 70)

print()
if faltando:
    print("FALTANDO %d TABELA(S) -- me diga o nome certo dos arquivos" % len(faltando))
    print("=" * 70)
    for num, titulo, padroes in faltando:
        print("\n   %s  %s" % (num, titulo))
        print("      procurei: %s" % "  ".join(padroes))
    print("\n   Rode isto e me mande, que eu acerto os padroes:")
    print('      find "%s" -name "*.tsv" | sed "s|.*/UBA184/||" | sort' % RAIZ)
else:
    print("TODAS AS TABELAS FORAM ENCONTRADAS")
    print("=" * 70)
print("\nTERMINOU")
