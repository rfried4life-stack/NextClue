"""Make web/examples/example_two_causes.vcf: a SYNTHETIC test file, not a real person's genome.

Two causes are planted among ~2,000 random background variants:
  SCN1A  one ClinVar-pathogenic heterozygous variant   (Dravet syndrome, dominant)
  CFTR   two ClinVar-pathogenic heterozygous variants  (cystic fibrosis, recessive: compound het)
Background variants sit at random positions in real genes with random bases (there is no
reference genome here), some with gnomAD-style frequencies.

Try it on the website with symptoms such as: seizure, febrile seizure, global developmental
delay, recurrent respiratory infections, bronchiectasis, pancreatic insufficiency.
  py scripts/make_example_vcf.py
"""
import os
import random
import sqlite3

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "web", "examples", "example_two_causes.vcf")


def main():
    con = sqlite3.connect(os.path.join(ROOT, "data", "clinvar.sqlite"))

    def pathogenic(gene, n):
        return con.execute("SELECT chrom,pos,ref,alt FROM clinvar WHERE gene=? AND sig='pathogenic' AND stars>=2 "
                           "AND length(ref)=1 AND length(alt)=1 ORDER BY pos LIMIT ?", (gene, n)).fetchall()

    planted = [(*v, "0/1") for v in pathogenic("SCN1A", 1)] + [(*v, "0/1") for v in pathogenic("CFTR", 2)]
    rng = random.Random(7)
    genes = []
    with open(os.path.join(ROOT, "data", "genes_hg38.tsv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if f[0] not in ("SCN1A", "CFTR"):
                genes.append((f[1], int(f[3]), int(f[4])))
    rows = []
    for _ in range(2000):
        c, s, e = rng.choice(genes)
        p = rng.randint(s, e)
        r = rng.choice("ACGT")
        a = rng.choice([b for b in "ACGT" if b != r])
        af = rng.choice(["", f";AF_grpmax={rng.choice([0.3, 0.05, 0.004, 0.0002])}"])
        rows.append((c, p, r, a, rng.choice(["0/1"] * 3 + ["1/1"]), af))
    rows += [(c, p, r, a, gt, "") for c, p, r, a, gt in planted]
    order = {str(i): i for i in range(1, 23)}
    order.update(X=23, Y=24, MT=25)
    rows.sort(key=lambda x: (order.get(str(x[0]), 99), x[1]))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("##fileformat=VCFv4.2\n##source=Twenty Genes synthetic example (not a real person)\n"
                 "##reference=GRCh38\n"
                 '##INFO=<ID=AF_grpmax,Number=A,Type=Float,Description="gnomAD grpmax allele frequency">\n'
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tEXAMPLE\n")
        for c, p, r, a, gt, af in rows:
            fh.write(f"chr{c}\t{p}\t.\t{r}\t{a}\t60\tPASS\tDP=35{af}\tGT\t{gt}\n")
    print(f"wrote {OUT}: {len(rows)} variants; planted {[(c, p, r, a) for c, p, r, a, _ in planted]}")


if __name__ == "__main__":
    main()
