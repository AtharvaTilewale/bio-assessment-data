import json, os, sys
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
from simulate import load_cds
modes = {l.split("\t")[0]: l.rstrip("\n").split("\t")[4] for l in open(os.path.join(HERE, "out/gene_panel.tsv")) if not l.startswith("gene")}
rows = []
for l in open(os.path.join(HERE, "genes.txt")):
    g, c, s, e, strand, gid = l.split()
    if g not in modes: continue
    for a, b in load_cds(gid):
        rows.append((int(c), a, g, c, a, b, modes[g]))
rows.sort()
with open(sys.argv[1], "w") as o:
    o.write("gene\tchrom\tstart\tend\tinheritance\n")
    for r in rows: o.write(f"{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{r[6]}\n")
print(len(rows), "target exons")
