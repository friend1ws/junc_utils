# Usage: python make_hg38_synthetic_test_data.py data/hg38   (creates the input files of test_hg38.py)
# Synthetic junctions and mutations on MET (+ strand) and TP53 (- strand), built from the hg38 gencode gene model of annot_utils
import sys, gzip, os
from annot_utils import utils
outdir = sys.argv[1]
exons = {}
with gzip.open(utils.set_ucsc_gene_file("hg38", "gencode"), "rt") as hin:
    for line in hin:
        F = line.rstrip("\n").split("\t")
        if F[1].split(".")[0] in ["ENST00000397752", "ENST00000269305"]:
            exons[F[12]] = (F[2], [int(x) for x in F[9].split(",")[:-1]], [int(x) for x in F[10].split(",")[:-1]])

junctions, mutations = [], []
def junc(chrom, start, end, strand): junctions.append((chrom, start, end, strand))

# MET: exon 14 is the 14th exon in the genomic order
chrom, s, e = exons["MET"]
junc(chrom, e[12] + 1, s[13], 1)            # exon 13 - 14 (known)
junc(chrom, e[13] + 1, s[14], 1)            # exon 14 - 15 (known)
junc(chrom, e[12] + 1, s[14], 1)            # exon 14 skipping
junc(chrom, e[13] + 1 - 12, s[14], 1)       # alternative 5'SS (within exon 14)
junc(chrom, e[13] + 1 + 25, s[14], 1)       # alternative 5'SS (within the intron)
junc(chrom, e[12] + 1, s[13] + 15, 1)       # alternative 3'SS (within exon 14)
mutations.append((chrom, e[13] + 1, "G", "A"))        # the first intronic base at the donor site of exon 14
mutations.append((chrom, s[13], "G", "T"))            # the last intronic base at the acceptor site of exon 14
mutations.append((chrom, e[13], "GGT", "G"))          # deletion of the donor site of exon 14
mutations.append((chrom, e[13] + 1 + 25, "A", "G"))   # at the new 5'SS in the intron
mutations.append((chrom, e[13] + 500, "C", "T"))      # deep intronic, not related to any motif

# TP53: on the minus strand, so the donor site of an exon is on its left side
chrom, s, e = exons["TP53"]
junc(chrom, e[4] + 1, s[5], 2)              # known
junc(chrom, e[4] + 1, s[6], 2)              # exon skipping
junc(chrom, e[5] + 1, s[6] - 30, 2)         # alternative 5'SS (within the intron)
mutations.append((chrom, s[5], "C", "T"))             # the first intronic base at the donor site of the skipped exon
mutations.append((chrom, e[5] + 2, "T", "G"))         # the second last intronic base at the acceptor site of the skipped exon

with open(os.path.join(outdir, "test.SJ.out.tab"), "w") as hout:
    for chrom, start, end, strand in sorted(junctions):
        print("\t".join([chrom, str(start), str(end), str(strand), "1", "0", "10", "0", "30"]), file = hout)
with open(os.path.join(outdir, "test.mutation.vcf"), "w") as hout:
    print("##fileformat=VCFv4.1", file = hout)
    print("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]), file = hout)
    for chrom, pos, ref, alt in sorted(mutations):
        print("\t".join([chrom, str(pos), ".", ref, alt, "60", "PASS", "SOMATIC"]), file = hout)
