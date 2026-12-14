#!/usr/bin/env python3
"""
make_population_fixture.py - write a SYNTHETIC multi-genome output directory for the plotting tests.

It exercises the figures that need many genomes and the optional population branches: mge_genomes,
isolates_resistance, lineages (PopPUNK) and recombination (Gubbins). Every value is simulated with a fixed seed;
none of it is biological data. File formats follow docs/CONTRACT.md, bin/make_clusters.py (lineages/) and
Gubbins 3.x (per_branch_statistics.csv is tab-separated; GFF attributes node/neg_log_likelihood/taxa/snp_count).

Usage: python3 tests/plotting/make_population_fixture.py [--out tests/plotting/fixtures/population] [--seed 7]
"""
import argparse, re, csv, os, pathlib, random

SPECIES, SKEY = "Streptococcus pneumoniae", "Streptococcus_pneumoniae"
LINEAGES = [("GPSC", "1", 25), ("GPSC", "2", 15), ("GPSC", "3", 12), ("", "", 8)]   # last: no external label -> PP7
GENES = {  # gene: (drug_class, tool_class, mechanism, p(carried) per lineage index, p(on MGE))
    "erm(B)": ("macrolide;lincosamide;streptogramin", "MACROLIDE|LINCOSAMIDE", "gene", [0.8, 0.2, 0.5, 0.1], 0.7),
    "mef(A)": ("macrolide", "MACROLIDE|MACROLIDE", "gene", [0.3, 0.6, 0.1, 0.1], 0.9),
    "tet(M)": ("tetracycline", "TETRACYCLINE|TETRACYCLINE", "gene", [0.9, 0.4, 0.6, 0.2], 0.8),
    "cat": ("phenicol", "PHENICOL|CHLORAMPHENICOL", "gene", [0.2, 0.05, 0.3, 0.0], 0.95),
    "pbp2x_T338A": ("beta-lactam", "BETA-LACTAM|BETA-LACTAM", "point", [0.7, 0.1, 0.4, 0.05], 0.0),
}
DRUG = {"erm(B)": "erythromycin", "mef(A)": "erythromycin", "tet(M)": "tetracycline", "cat": "chloramphenicol",
        "pbp2x_T338A": "penicillin"}
CLASSES = ["aminoglycoside", "beta-lactam", "carbapenem", "cephalosporin", "colistin", "fosfomycin", "fusidic-acid",
           "glycopeptide", "lincosamide", "macrolide", "mupirocin", "nitrofuran", "oxazolidinone", "phenicol",
           "pleuromutilin", "quinolone", "rifamycin", "streptogramin", "streptothricin", "sulfonamide", "tetracycline",
           "trimethoprim", "efflux-multidrug", "other"]


def write(path, header, rows, delim="\t"):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter=delim, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "population"))
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    O = a.out
    samples, lin_of = [], {}
    k = 0
    for li, (scheme, ext, n) in enumerate(LINEAGES):
        for _ in range(n):
            k += 1
            s = f"GCA_9{k:08d}.1"
            samples.append(s)
            lin_of[s] = li
    n_all = len(samples)
    # discover + qc (8 extra candidates fail QC or are duplicates)
    cand = [[s, "", "ncbi", SPECIES, SPECIES, "1313", "", f"SAMN{k:08d}", "Contig", "current", "high", "true", ""]
            for k, s in enumerate(samples)]
    cand += [[f"GCA_8{k:08d}.1", "", "ncbi", SPECIES, SPECIES, "1313", "", f"SAMN9{k:07d}", "Contig", "current",
              "low", "false", ""] for k in range(6)]
    cand += [[f"GCA_7{k:08d}.1", "", "ncbi", SPECIES, SPECIES, "1313", "", f"SAMN{k:08d}", "Contig", "current",
              "high", "false", samples[k]] for k in range(4)]
    cand.append(["GCA_999999999.1", "", "ncbi", SPECIES, SPECIES, "1313", "", "SAMN99999999", "Contig", "current",
                 "high", "true", ""])   # selected and downloaded, fails QC
    write(f"{O}/discover/candidates.tsv", ["accession", "paired_accession", "sources", "organism", "species", "taxid",
          "strain", "biosample", "assembly_level", "assembly_status", "tier", "selected", "duplicate_of"], cand)
    qc = []
    for s in samples:
        nc = 1 if rng.random() < 0.15 else rng.randint(20, 120)
        qc.append([s, SPECIES, SKEY, "high", "reported", "99.1", "0.4", nc, 80000, 2100000 + rng.randint(-50000, 50000),
                   "39.7", "0", "1.0", "0", "", "", "", "OK", "pass", ""])
    qc.append(["GCA_999999999.1", SPECIES, SKEY, "high", "reported", "80", "9", 700, 3000, 2000000, "39.7", "0", "1.0",
               "0", "", "", "", "OK", "fail", "completeness;contamination;contigs"])
    write(f"{O}/qc/qc_summary.tsv", ["sample", "species", "species_key", "tier", "checkm_source", "completeness",
          "contamination", "n_contigs", "n50", "length", "gc", "n_fraction", "length_ratio", "gc_delta", "skani_ani",
          "skani_af", "skani_ref", "ani_status", "qc_status", "fail_reasons"], qc)
    ncontig = {r[0]: r[7] for r in qc}
    # AMR hits, elements, locations
    hits, elements, locs, carried = [], [], [], {}
    for s in samples:
        li = lin_of[s]
        genes = [g for g, v in GENES.items() if rng.random() < v[3][li]]
        carried[s] = genes
        n_pl = 1 if rng.random() < [0.5, 0.2, 0.4, 0.1][li] else 0
        n_pro = rng.randint(0, 3)
        n_vi = 1 if rng.random() < 0.1 else 0
        els = []
        for i in range(n_pl):
            L = rng.randint(18000, 60000)
            els.append([s, f"{s}_plasmid_{i+1}", f"{s}_ctg_p{i+1}", "plasmid", "No terminal repeats", 1, L, L, "0.97",
                        "", 20, 2, "", "", "", "", ""])
        for i in range(n_vi):
            L = rng.randint(30000, 45000)
            els.append([s, f"{s}_virus_{i+1}", f"{s}_ctg_v{i+1}", "virus", "No terminal repeats", 1, L, L, "0.95", "", 50,
                        8, "", "", "", "Caudoviricetes", ""])
        for i in range(n_pro):
            st = rng.randint(100000, 1900000)
            els.append([s, f"{s}_ctg_1|provirus_{st}_{st+38000}", f"{s}_ctg_1", "provirus", "", st, st + 38000, 38001,
                        "0.93", "", 55, 9, "", "", "", "Caudoviricetes", ""])
        elements += els
        for g in genes:
            dc, tc, mech, _, p_mge = GENES[g]
            mobile = [e for e in els if e[3] == "plasmid"] if rng.random() < p_mge else []
            if mobile:
                e = mobile[0]
                contig, start, loc, eid = e[2], rng.randint(1000, 10000), "plasmid", e[1]
            else:
                pro = [e for e in els if e[3] == "provirus"]
                if pro and rng.random() < 0.3 and mech == "gene":
                    e = pro[0]
                    contig, start, loc, eid = e[2], e[5] + 5000, "provirus", e[1]
                else:
                    contig, start, loc, eid = f"{s}_ctg_1", rng.randint(10000, 2000000), "chromosome", ""
            end = start + 900
            hits.append([s, "AMRFinderPlus", g, g.lower().replace("(", "").replace(")", "").split("_")[0], dc, tc, mech,
                         "core", contig, start, end, "+", "100.0", "100.0", "EXACTX" if mech == "gene" else "POINTX", "true", ""])
            locs.append([s, "AMRFinderPlus", g, g.lower().replace("(", "").replace(")", "").split("_")[0], dc, contig, start,
                         end, loc, eid])
    write(f"{O}/amrfinder/amrfinder_hits.tsv", ["sample", "tool", "gene", "gene_key", "drug_class", "tool_class",
          "mechanism", "scope", "contig", "start", "end", "strand", "identity", "coverage", "evidence", "passes_filter",
          "filter_reason"], hits)
    gnames = sorted(GENES)
    write(f"{O}/amrfinder/amrfinder_presence.tsv", ["sample"] + gnames,
          [[s] + [int(g in carried[s]) for g in gnames] for s in samples])
    def cls(s):
        c = set()
        for g in carried[s]:
            c.update(GENES[g][0].split(";"))
        return c
    write(f"{O}/amrfinder/amrfinder_class_presence.tsv", ["sample"] + CLASSES,
          [[s] + [int(c in cls(s)) for c in CLASSES] for s in samples])
    write(f"{O}/genomad/genomad_elements.tsv", ["sample", "element_id", "contig", "element_class", "topology", "start",
          "end", "length", "score", "fdr", "n_genes", "n_hallmarks", "marker_enrichment", "conjugation_genes",
          "amr_genes", "taxonomy", "replicon"], elements)
    gsum = []
    for s in samples:
        e = [x for x in elements if x[0] == s]
        c = {k: sum(1 for x in e if x[3] == k) for k in ("plasmid", "provirus", "virus")}
        bp = {k: sum(x[7] for x in e if x[3] == k) for k in ("plasmid", "provirus", "virus")}
        gsum.append([s, c["plasmid"], c["provirus"], c["virus"], bp["plasmid"], bp["provirus"], bp["virus"], 0, "ok"])
    write(f"{O}/genomad/genomad_genome_summary.tsv", ["sample", "n_plasmid", "n_provirus", "n_virus", "plasmid_bp",
          "provirus_bp", "virus_bp", "n_conjugative_plasmids", "status"], gsum)
    write(f"{O}/mge_amr/amr_locations.tsv", ["sample", "tool", "gene", "gene_key", "drug_class", "contig", "start",
          "end", "location", "element_id"], locs)
    # metadata + lab phenotypes for ~40% of genomes (mostly concordant with the genes)
    write(f"{O}/metadata/metadata.tsv", ["requested", "country", "collection_year", "isolation_source", "ncbi_assembly_level"],
          # one country dominates and the years span three 5-year bins, so composition_area has enough per bin
          [[s, rng.choices(["Malawi", "Kenya", "South Africa"], weights=[0.6, 0.2, 0.2])[0], rng.randint(2005, 2019), "blood",
            "Complete Genome" if ncontig[s] == 1 else "Contig"] for s in samples])
    ph = []
    for s in samples:
        if rng.random() > 0.4:
            continue
        for drug in ("erythromycin", "tetracycline", "penicillin"):
            has = any(DRUG[g] == drug for g in carried[s])
            r = has if rng.random() < 0.9 else not has
            ph.append([s, drug, "Resistant" if r else ("Intermediate" if rng.random() < 0.1 else "Susceptible"), 1])
    write(f"{O}/metadata/phenotypes_collapsed.tsv", ["sample", "antibiotic", "phenotype", "n_records"], ph)
    # PopPUNK lineages (bin/make_clusters.py layout) + cluster summary
    rows, summ = [], []
    for s in samples:
        scheme, ext, _ = LINEAGES[lin_of[s]]
        pp = str(lin_of[s] + 4) if ext else "7"
        label = f"{scheme}{ext}" if ext else f"PP{pp}"
        rows.append([s, SPECIES, pp, scheme, ext, "assign", f"{SKEY}__{label}"])
    write(f"{O}/lineages/sample_lineages.tsv", ["sample", "species", "poppunk_cluster", "external_scheme",
          "external_cluster", "mode", "cluster"], rows)
    for li, (scheme, ext, n) in enumerate(LINEAGES):
        label = f"{scheme}{ext}" if ext else "PP7"
        members = [s for s in samples if lin_of[s] == li]
        run = n >= 10
        summ.append([f"{SKEY}__{label}", SPECIES, n, n if run else 0, "no", members[0] if run else "",
                     "run" if run else "skipped_n<10"])
    write(f"{O}/lineages/cluster_summary.tsv", ["cluster", "species", "n_total", "n_used", "subsampled", "reference",
          "status"], summ)
    # phyloAMR on the clusters large enough for a tree (modules/phylo.nf): every tip of a cluster's tree is
    # assigned to a gain event - a phylogenetic cluster (spread), a singleton (emergence) or no feature
    pac, sup_rows = [], []
    for li, (scheme, ext, n) in enumerate(LINEAGES):
        label = f"{scheme}{ext}" if ext else "PP7"
        members = [s for s in samples if lin_of[s] == li]
        if len(members) < 10:
            continue
        for j, s in enumerate(sorted(members)):
            res = any(DRUG[g] == "erythromycin" for g in carried[s])
            asr = "No feature" if not res else ("singleton" if j % 7 == 0 else f"cluster_{20 + li}")
            pac.append([f"{SKEY}__{label}", "erythromycin", s, asr])
    write(f"{O}/phylo/phyloamr_clusters.tsv", ["cluster", "drug", "tip_name", "asr_cluster"], pac)
    write(f"{O}/phylo/node_support.tsv", ["cluster", "node", "is_root", "n_trees", "support"], sup_rows)
    # the cluster's ClonalFrame2 medoid tree (<cluster>.medoid.nwk) and the states phyloAMR analysed
    traits = []
    for li, (scheme, ext, n) in enumerate(LINEAGES):
        label = f"{scheme}{ext}" if ext else "PP7"
        members = sorted(s for s in samples if lin_of[s] == li)
        if len(members) < 10:
            continue
        nodes = [f"{s}:{rng.uniform(1e-5, 5e-5):.8f}" for s in members]
        rng.shuffle(nodes)
        while len(nodes) > 1:                      # random joins: a tree, not a biological one
            a, b = nodes.pop(), nodes.pop()
            nodes.append(f"({a},{b}):{rng.uniform(1e-6, 2e-5):.8f}")
        pathlib.Path(f"{O}/phylo/{SKEY}__{label}").mkdir(parents=True, exist_ok=True)
        pathlib.Path(f"{O}/phylo/{SKEY}__{label}/{SKEY}__{label}.medoid.nwk").write_text(nodes[0] + ";\n")
        sup_rows += [[f"{SKEY}__{label}", len(members) + i + 1, int(i == 0), 500,
                      round(rng.uniform(0.5, 1.0), 3)] for i in range(len(members) - 1)]
        # several antibiotics, so the tree panels' S/R columns and the origin column are exercised: penicillin
        # comes from a point mutation (pbp2x_T338A) and the rest from acquired genes, so both origins appear
        for s in members:
            for drug in ("erythromycin", "tetracycline", "penicillin", "chloramphenicol"):
                res = any(DRUG[g] == drug for g in carried[s])
                traits.append([s, drug, 1 if res else 0, "predicted", "AMRFinderPlus"])
    write(f"{O}/phylo/phyloamr_traits.tsv", ["sample", "drug", "state", "basis", "source"], traits)
    # one cluster also has a BactDating tree: same topology, branch lengths in years, with node intervals
    big = max(range(len(LINEAGES)), key=lambda i: sum(1 for s in samples if lin_of[s] == i))
    scheme, ext, _ = LINEAGES[big]
    label = f"{scheme}{ext}" if ext else "PP7"
    src = pathlib.Path(f"{O}/phylo/{SKEY}__{label}/{SKEY}__{label}.medoid.nwk")
    if src.exists():
        nwk = re.sub(r":([0-9.e-]+)", lambda m: f":{float(m.group(1)) * 2e5:.3f}", src.read_text().strip())
        pathlib.Path(f"{O}/phylo/{SKEY}__{label}/{SKEY}__{label}.dated.nwk").write_text(nwk + "\n")
        # ape numbers the tips in the order the Newick text names them, and the renderer checks that the
        # table indexes the tree (tip labels in that order, no branch running backwards), so follow it here
        tips = re.findall(r"[(,]([^(),:]+):", nwk)
        rows = [[f"{SKEY}__{label}", i + 1, s, 1, 2015, 2015, 2015, 0.98] for i, s in enumerate(tips)]
        rows += [[f"{SKEY}__{label}", len(tips) + i + 1, "", 0, 2000, 1995, 2005, 1 - i / 20]
                 for i in range(len(tips) - 1)]
        write(f"{O}/phylo/node_dates.tsv",
              ["cluster", "node", "label", "is_tip", "date", "lower", "upper", "support"], rows)
        # mlesky skygrid of the same lineage (modules/phylo.nf SKYGRID)
        ne = [[f"{SKEY}__{label}", 2000 + 1.5 * i, 20 * 1.35 ** i, 12 * 1.35 ** i, 33 * 1.35 ** i, 10, 11,
               len(tips), 50] for i in range(11)]
        write(f"{O}/phylo/ne.tsv",
              ["cluster", "time", "ne", "lower", "upper", "tau", "res", "n_tips", "boot"], ne)
    # Gubbins for the two largest clusters
    hdr = ["Node", "Total SNPs", "Number of SNPs Inside Recombinations", "Number of SNPs Outside Recombinations",
           "Number of Recombination Blocks", "Bases in Recombinations Including Gaps",
           "Cumulative Bases in Recombinations Including Gaps", "Bases in Recombinations Excluding Gaps",
           "Cumulative Bases in Recombinations Excluding Gaps", "r/m", "rho/theta", "Genome Length",
           "Bases in Clonal Frame"]
    glen = 2100000
    for li, (hot, r_scale) in [(0, (290000, 1.0)), (1, (1600000, 3.0))]:   # (lineage index, (hotspot, SNP scale))
        scheme, ext, _ = LINEAGES[li]
        c = f"{SKEY}__{scheme}{ext}"
        tips = [s for s in samples if lin_of[s] == li]
        nodes = tips + [f"Node_{i}" for i in range(1, len(tips) - 1)]
        stats, gff = [], ["##gff-version 3", f"##sequence-region SEQUENCE 1 {glen}"]
        for nd in nodes:
            out_s = rng.randint(5, 60)
            nb = rng.choice([0, 0, 1, 1, 2, 3])
            blocks = []
            for _ in range(nb):
                st = int(rng.gauss(hot, 15000)) if rng.random() < 0.6 else rng.randint(1, glen - 20000)
                ln = rng.randint(2000, 15000)
                sn = int(rng.randint(5, 40) * r_scale)
                blocks.append((max(1, st), max(1, st) + ln, sn))
                taxa = " ".join(rng.sample(tips, min(len(tips), rng.randint(1, 3)))) if nd.startswith("Node_") else nd
                gff.append(f"SEQUENCE\tGUBBINS\tCDS\t{max(1, st)}\t{max(1, st) + ln}\t0.000\t.\t0\t"
                           f"node=\"Node_0->{nd}\";neg_log_likelihood=\"{rng.uniform(5, 50):.6f}\";taxa=\"  {taxa}\";snp_count=\"{sn}\";")
            ins = sum(b[2] for b in blocks)
            bases = sum(b[1] - b[0] for b in blocks)
            rm = f"{ins / out_s:.6f}" if out_s else "0.000000"
            stats.append([nd, ins + out_s, ins, out_s, nb, bases, bases, bases, bases, rm, f"{nb / out_s:.6f}", glen,
                          glen - bases])
        write(f"{O}/gubbins/{c}/{c}.per_branch_statistics.csv", hdr, stats)
        with open(f"{O}/gubbins/{c}/{c}.recombination_predictions.gff", "w") as fh:
            fh.write("\n".join(gff) + "\n")
    print(f"wrote synthetic population fixture: {n_all} genomes -> {O}")


if __name__ == "__main__":
    main()
