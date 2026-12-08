#!/usr/bin/env python3
"""Simulate a 10-person family VCF from four real 1000 Genomes GBR founders (phase 3, GRCh37).

Founders' phased haplotypes come from ext/chrN.tsv (bcftools query of the phase 3 release).
Descendants are made by simulated meiosis (Poisson crossovers, uniform along each chromosome).
Hidden truths:
  * the VCF columns of the father (F) and paternal uncle (U) are swapped;
  * S2 was fathered by U, not F;
  * the proband P has paternal UPD17: heterodisomy on 17p-17q (<52 Mb), isodisomy 52 Mb-qter;
  * the mother M carries a mosaic de novo TSC2 variant, transmitted to P and S2;
  * planted variants A (NOTCH3), B1/B2 (CBS, in cis), C (GAA, causal), D (TSC2), E (NPC1).
v2: low-pass reads only (AD/DP), deep panel exons, poorly captured GAA exon.
Usage: simulate_v2.py <seed> <outdir>
"""
import json, os, sys, random
import numpy as np
import pysam

CHROMS = ["16", "17", "18", "19", "21", "22"]
CM = {"16": 134.0, "17": 129.0, "18": 120.0, "19": 108.0, "21": 62.0, "22": 72.0}
CONTIG_LEN = {"16": 90354753, "17": 81195210, "18": 78077248, "19": 59128983,
              "21": 48129895, "22": 51304566}
UPD_ISO_START = 52_000_000
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# ---------- haplotypes as breakpoint lists ----------
class Hap:
    def __init__(self, bp, src):
        self.bp = np.asarray(bp, dtype=np.int64); self.src = np.asarray(src, dtype=np.int64)
    def at(self, pos):
        return self.src[np.searchsorted(self.bp, pos, side="right")]

def founder_hap(h):
    return Hap([], [h])

def gamete(rng, a, b, chrom, lo, hi):
    n = rng.poisson(CM[chrom] / 100.0)
    xo = np.sort(rng.uniform(lo, hi, n).astype(np.int64))
    start = rng.integers(2)
    bps = np.unique(np.concatenate([xo, a.bp, b.bp]))
    edges = np.concatenate([[lo - 1], bps])
    srcs = []
    for e in edges:
        p = e + 1 if e >= lo else lo
        k = (np.searchsorted(xo, p, side="right") + start) % 2
        srcs.append((a if k == 0 else b).at(p))
    return Hap(bps, srcs)

def splice(h1, h2, cut):
    """h1 before cut, h2 from cut on."""
    bps = sorted(set([x for x in h1.bp if x < cut] + [cut] + [x for x in h2.bp if x > cut]))
    srcs = []
    edges = [-1] + bps
    for e in edges:
        p = e + 1
        srcs.append(h1.at(p) if p < cut else h2.at(p))
    return Hap(bps, srcs)

# ---------- planted variant loci (GRCh37) ----------
def load_cds(gene_id):
    d = json.load(open(os.path.join(HERE, f"exons_{gene_id}.json")))
    best = max((t for t in d["Transcript"] if "Translation" in t), key=lambda t: t["Translation"]["length"])
    s, e = best["Translation"]["start"], best["Translation"]["end"]
    return sorted((max(x["start"], s), min(x["end"], e)) for x in best["Exon"] if x["end"] >= s and x["start"] <= e)

PLANT = {  # name: chrom, gene_id, exon index, offset from exon start
    "A":  ("19", "ENSG00000074181", 9, 37),
    "B1": ("21", "ENSG00000160200", 4, 21),
    "B2": ("21", "ENSG00000160200", 11, 40),
    "C":  ("17", "ENSG00000171298", 13, 30),
    "D":  ("16", "ENSG00000103197", 24, 25),
    "E":  ("18", "ENSG00000141458", 12, 44),
}

def main():
    seed = int(sys.argv[1]); outdir = sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    refbases = json.load(open(os.path.join(HERE, "refbases.json")))
    data = {}
    for c in CHROMS:
        rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "ext_eur", f"chr{c}.tsv"))]
        pos = np.array([int(r[1]) for r in rows], dtype=np.int64)
        haps = np.zeros((len(rows), 8), dtype=np.int8)
        for j in range(4):
            g = [r[5 + j] for r in rows]
            haps[:, 2 * j] = [int(x[0]) for x in g]
            haps[:, 2 * j + 1] = [int(x[2]) for x in g]
        data[c] = dict(pos=pos, ref=[r[2] for r in rows], alt=[r[3] for r in rows],
                       af=[r[4] for r in rows], haps=haps)

    loci = {}
    for k, (c, gid, ei, off) in PLANT.items():
        cds = load_cds(gid)
        p = cds[ei][0] + off
        assert p <= cds[ei][1]
        loci[k] = (c, p)

    # ---------- search for a pedigree that satisfies the design constraints ----------
    for s in range(seed, seed + 200000):
        rng = np.random.default_rng(s)
        fam = {c: {} for c in CHROMS}
        for c in CHROMS:
            lo, hi = int(data[c]["pos"][0]), int(data[c]["pos"][-1])
            f = fam[c]
            GF = (founder_hap(0), founder_hap(1)); GM = (founder_hap(2), founder_hap(3))
            M = (founder_hap(4), founder_hap(5)); W = (founder_hap(6), founder_hap(7))
            g = lambda par: gamete(rng, par[0], par[1], c, lo, hi)
            F = (g(GF), g(GM)); U = (g(GF), g(GM))
            P = (g(F), g(M)); S1 = (g(F), g(M)); S2 = (g(U), g(M)); C = (g(U), g(W))
            if c == "17":  # paternal UPD: copy1 = F.h0; copy2 = F.h1 then F.h0 from 52 Mb
                P = (F[0], splice(F[1], F[0], UPD_ISO_START))
            f.update(GF=GF, GM=GM, F=F, U=U, M=M, W=W, P=P, S1=S1, S2=S2, C=C)
        at = lambda who, k, i: fam[loci[k][0]][who][i].at(loci[k][1])
        both = lambda who, k: {at(who, k, 0), at(who, k, 1)}
        ok = True
        X = at("P", "C", 0)
        ok &= X not in both("U", "C")
        Y = at("P", "A", 0)
        ok &= Y not in both("U", "A") and at("S1", "A", 0) != Y
        Z = at("P", "B1", 1)
        ok &= at("S1", "B1", 1) != Z and at("S2", "B1", 1) != Z
        Q = both("U", "B1") - both("F", "B1")
        ok &= len(Q) > 0
        Zd = at("P", "D", 1)
        ok &= at("S2", "D", 1) == Zd and at("S1", "D", 1) != Zd
        ok &= at("P", "E", 0) == at("S1", "E", 0) and at("P", "E", 1) == at("S1", "E", 1)
        if ok:
            break
    print("seed used", s)
    Q = sorted(Q)[0]
    carriers = {  # planted variant -> founder haplotypes carrying it (D handled separately)
        "A": {Y}, "B1": {Z, Q}, "B2": {Z}, "C": {X},
        "E": {at("P", "E", 0), at("P", "E", 1)},
    }

    # ---------- build site table with planted variants ----------
    people = ["GF", "GM", "F", "U", "M", "W", "P", "S1", "S2", "C"]
    rng = np.random.default_rng(seed + 7)
    rs = random.Random(seed + 1000)
    ids = rs.sample(range(1000, 10000), 10)
    pid = {p: f"FM{n}" for p, n in zip(people, ids)}
    # columns: data of person in column labelled id; swap F and U
    col_person = {pid[p]: p for p in people}
    col_person[pid["F"]], col_person[pid["U"]] = "U", "F"
    cols = sorted(col_person)

    planted_by_chrom = {c: [] for c in CHROMS}
    for k, (c, p) in loci.items():
        ref = refbases[k]["ref"]; alt = refbases[k]["alt"]
        planted_by_chrom[c].append((p, ref, alt, k))

    records = []  # (chrom, pos, ref, alt, af, dosage per column (true), extra)
    truth_dos = {}
    for c in CHROMS:
        d = data[c]; pos = d["pos"]
        existing = set(pos.tolist())
        for (p, *_r) in planted_by_chrom[c]:
            assert p not in existing, (c, p)
        hapsrc = {}
        for who in people:
            hapsrc[who] = (fam[c][who][0].at(pos), fam[c][who][1].at(pos))
        dos = np.zeros((len(pos), 10), dtype=np.int8)
        for j, col in enumerate(cols):
            who = col_person[col]
            a, b = hapsrc[who]
            dos[:, j] = d["haps"][np.arange(len(pos)), a] + d["haps"][np.arange(len(pos)), b]
        for i in range(len(pos)):
            records.append([c, int(pos[i]), d["ref"][i], d["alt"][i], d["af"][i], dos[i], None])
        for (p, ref, alt, k) in planted_by_chrom[c]:
            dv = np.zeros(10, dtype=np.int8)
            for j, col in enumerate(cols):
                who = col_person[col]
                h0 = fam[c][who][0].at(p); h1 = fam[c][who][1].at(p)
                if k == "D":
                    dv[j] = 1 if (who in ("P", "S2")) else 0
                else:
                    dv[j] = int(h0 in carriers[k]) + int(h1 in carriers[k])
            af = "0.0004" if k == "B1" else "0.0002"
            records.append([c, p, ref, alt, af, dv, k])
            truth_dos[k] = {col_person[col]: int(dv[j]) for j, col in enumerate(cols)}
    order = {c: i for i, c in enumerate(CHROMS)}
    records.sort(key=lambda r: (order[r[0]], r[1]))
    print(json.dumps(truth_dos))

    # ---------- reads: ~4x low-pass genome, ~90x panel CDS exons, one poorly captured GAA exon ----------
    n = len(records)
    dos = np.stack([r[5] for r in records]).astype(np.int64)
    chrom_arr = np.array([r[0] for r in records]); pos_arr = np.array([r[1] for r in records])
    mean = np.full(n, 4.0)
    genes_ids = [l.split()[5] for l in open(os.path.join(HERE, "genes.txt")) if l.split()[1] != "5"]
    for gid in genes_ids:
        d = json.load(open(os.path.join(HERE, f"exons_{gid}.json")))
        for a, b in load_cds(gid):
            mean[(chrom_arr == d["seq_region_name"]) & (pos_arr >= a) & (pos_arr <= b)] = 90.0
    gaa = load_cds("ENSG00000171298")[PLANT["C"][2]]
    mean[(chrom_arr == "17") & (pos_arr >= gaa[0]) & (pos_arr <= gaa[1])] = 2.0
    size = np.where(mean > 50, 20.0, 3.0)[:, None]
    dp = rng.negative_binomial(size, size / (size + mean[:, None]), size=dos.shape)
    frac = np.choose(dos, [0.002, 0.5, 0.998])
    altc = rng.binomial(dp, frac)
    deep = dp >= 30
    het = (dos == 1) & deep
    for _ in range(50):
        bad = het & ((altc < 0.3 * dp) | (altc > 0.7 * dp))
        if not bad.any():
            break
        altc[bad] = rng.binomial(dp[bad], 0.5)
    mcol = cols.index(pid["M"])
    planted_idx = {r[6]: i for i, r in enumerate(records) if r[6]}
    for k, i in planted_idx.items():
        if k == "C":
            continue
        for j in range(10):
            dp[i, j] = max(dp[i, j], 60)
            altc[i, j] = {0: 0, 1: int(round(dp[i, j] * rng.uniform(0.42, 0.58))), 2: dp[i, j]}[int(dos[i, j])]
    i = planted_idx["D"]
    dp[i, mcol] = 88; altc[i, mcol] = 7          # mosaic, ~8% of reads
    i = planted_idx["C"]                         # poorly captured: few reads for everyone
    pcol = cols.index(pid["P"])
    for j in range(10):
        dp[i, j] = min(dp[i, j], 3)
        altc[i, j] = {0: 0, 1: rng.binomial(dp[i, j], 0.5), 2: dp[i, j]}[int(dos[i, j])]
    dp[i, pcol] = 1; altc[i, pcol] = 1           # the proband: a single ALT read
    for who in ("F", "GF"):
        jj = cols.index(pid["U"]) if who == "F" else cols.index(pid[who])  # column holding F's DNA is U's label
        if dos[i, jj] == 1:
            dp[i, jj] = 3; altc[i, jj] = 1
    refc = dp - altc

    # ---------- write VCF (read counts only, no genotype calls) ----------
    vcf_path = os.path.join(outdir, "family.vcf")
    with open(vcf_path, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##reference=GRCh37\n")
        for c in CHROMS:
            out.write(f"##contig=<ID={c},length={CONTIG_LEN[c]},assembly=GRCh37>\n")
        out.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        out.write('##INFO=<ID=POP_AF,Number=A,Type=Float,Description="Alternate allele frequency in a population reference panel">\n')
        out.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Read counts supporting the ref and alt alleles">\n')
        out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth (ref plus alt reads)">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(cols) + "\n")
        for i, r in enumerate(records):
            f = "\t".join(f"{refc[i,j]},{altc[i,j]}:{dp[i,j]}" for j in range(10))
            out.write(f"{r[0]}\t{r[1]}\t.\t{r[2]}\t{r[3]}\t.\tPASS\tPOP_AF={r[4]}\tAD:DP\t{f}\n")
    pysam.tabix_compress(vcf_path, vcf_path + ".gz", force=True)
    pysam.tabix_index(vcf_path + ".gz", preset="vcf", force=True)
    os.remove(vcf_path)


    # ---------- claimed pedigree (PED) ----------
    sex = dict(GF=1, GM=2, F=1, U=1, M=2, W=2, P=1, S1=2, S2=1, C=2)
    claimed = dict(GF=("0", "0"), GM=("0", "0"), F=("GF", "GM"), U=("GF", "GM"), M=("0", "0"), W=("0", "0"),
                   P=("F", "M"), S1=("F", "M"), S2=("F", "M"), C=("U", "W"))
    tid = lambda x: "0" if x == "0" else pid[x]
    with open(os.path.join(outdir, "family.ped"), "w") as out:
        for p in sorted(people, key=lambda x: pid[x]):
            fa, mo = claimed[p]
            out.write(f"FAM1\t{pid[p]}\t{tid(fa)}\t{tid(mo)}\t{sex[p]}\t{2 if p == 'P' else 1}\n")

    # ---------- truth ----------
    # biological parents of the DNA in each column
    bio = dict(GF=("0", "0"), GM=("0", "0"), F=("GF", "GM"), U=("GF", "GM"), M=("0", "0"), W=("0", "0"),
               P=("F", "M"), S1=("F", "M"), S2=("U", "M"), C=("U", "W"))
    person_col = {v: k for k, v in col_person.items()}
    tdir = os.path.join(outdir, "truth"); os.makedirs(tdir, exist_ok=True)
    with open(os.path.join(tdir, "pedigree_truth.tsv"), "w") as out:
        out.write("sample_id\tfather_id\tmother_id\n")
        for col in cols:
            fa, mo = bio[col_person[col]]
            out.write(f"{col}\t{'0' if fa == '0' else person_col[fa]}\t{'0' if mo == '0' else person_col[mo]}\n")
    v = lambda k: f"{loci[k][0]}:{loci[k][1]}:{refbases[k]['ref']}:{refbases[k]['alt']}"
    with open(os.path.join(tdir, "findings_truth.tsv"), "w") as out:
        out.write(f"field\tvalue\ncausal_variants\t{v('C')}\n")
    json.dump(dict(seed=s, person_col=person_col, planted={k: v(k) for k in loci}, truth_dos=truth_dos),
              open(os.path.join(tdir, "design.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
