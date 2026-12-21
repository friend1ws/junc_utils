# Usage: python make_hg38_test_data.py <star_dir> <mutation.vcf.gz> <genomonSV.result.filt.txt> <Homo_sapiens_assembly38.fasta> <output_dir>
#   star_dir: STAR results of CCLE RNA-seq aligned to hg38 (<star_dir>/<sample>/*.SJ.out.tab.gz)
#   mutation.vcf.gz, genomonSV.result.filt.txt: somatic mutations and SVs of HCC1954 called on hg38 WGS
# Creates the hg38 input files of the tests: subsets of SJ.out.tab, mutation files (annovar format and vcf),
# SVs (GenomonSV format) and a reference genome masked except around the mutations.
# bedtools and bgzip have to be in PATH.
import sys, os, glob, gzip, subprocess
import pysam
import annot_utils.boundary

star_dir, mutation_file, sv_file, ref_file, out_dir = sys.argv[1:6]
mutation_sample = "HCC1954_BREAST"
samples = ["HCC1954_BREAST", "NCIH2009_LUNG", "COLO829_SKIN"]
region_chr, region_start, region_end = "chr22", 24000000, 25000000
# the margins used by associate (searchMargin1 for mutations and sv_comp_margin for SVs)
mutation_margin, sv_margin = 100, 20
novel_site_margin = 10
tmp_dir = out_dir + "/tmp"
os.makedirs(tmp_dir, exist_ok = True)

def read_junctions(sample):
    with gzip.open(glob.glob(star_dir + "/" + sample + "/*.SJ.out.tab.gz")[0], "rt") as hin:
        return [line.rstrip("\n").split("\t") for line in hin]

def near_mutation(junc, chr, pos):
    return junc[0] == chr and int(junc[1]) - mutation_margin <= pos <= int(junc[2]) + mutation_margin

# associate links a deletion confined within a junction (from SJ_2 - 1 to SJ_3 + 1) extended by sv_margin
def contains_sv(junc, chr, pos1, pos2):
    return junc[0] == chr and int(junc[1]) - 1 - sv_margin <= pos1 and pos2 <= int(junc[2]) + 1 + sv_margin

mutation_junctions = read_junctions(mutation_sample)
# the junctions that pass the default thresholds of filter
novel_junctions = [J for J in mutation_junctions if J[5] == "0" and int(J[6]) >= 3 and int(J[8]) >= 10]
chr2novel_junctions = {}
for J in novel_junctions:
    chr2novel_junctions.setdefault(J[0], []).append(J)


# 1. mutations: SNVs and simple indels on splicing motifs (the default sizes of associate) near a novel junction,
#    or near the ends of a novel junction,
#    converted to annovar format (start, end, ref and alt without the anchor base of indels)
mutations = []
with gzip.open(mutation_file, "rt") as hin:
    for line in hin:
        if line.startswith("#"): continue
        F = line.rstrip("\n").split("\t")
        chr, pos, ref, alt = F[0], int(F[1]), F[3], F[4]
        if len(ref) == 1 and len(alt) == 1:
            mutations.append((chr, pos, pos, ref, alt, F))
        elif len(ref) == 1 and alt[0] == ref:
            mutations.append((chr, pos, pos, "-", alt[1:], F))
        elif len(alt) == 1 and ref[0] == alt:
            mutations.append((chr, pos + 1, pos + len(ref) - 1, ref[1:], "-", F))

annot_utils.boundary.make_boundary_info(tmp_dir + "/motif.bed.gz", "hg38", False, "3,6", "6,1")

with open(tmp_dir + "/mutation.bed", "w") as hout:
    for i, (chr, start, end, ref, alt, F) in enumerate(mutations):
        print("\t".join([chr, str(start - 1), str(end), str(i)]), file = hout)

with open(tmp_dir + "/mutation.motif.bed", "w") as hout:
    subprocess.check_call(["bedtools", "intersect", "-a", tmp_dir + "/mutation.bed",
                           "-b", tmp_dir + "/motif.bed.gz", "-u"], stdout = hout)

with open(tmp_dir + "/mutation.motif.bed") as hin:
    motif_mutation_ids = set(int(line.rstrip("\n").split("\t")[3]) for line in hin)

# associate also checks the splicing motifs around the novel splice sites (the ends of the junctions)
def near_junction_end(junc, chr, start, end):
    return junc[0] == chr and (abs(start - int(junc[1])) <= novel_site_margin or abs(end - int(junc[2])) <= novel_site_margin)

selected_mutations = []
for i, (chr, start, end, ref, alt, F) in enumerate(mutations):
    junctions = chr2novel_junctions.get(chr, [])
    is_motif = i in motif_mutation_ids and any(near_mutation(J, chr, start) for J in junctions)
    is_novel_site = any(near_junction_end(J, chr, start, end) for J in junctions)
    if is_motif or is_novel_site:
        selected_mutations.append((chr, start, end, ref, alt, F))

with open(out_dir + "/" + mutation_sample + ".mutation.txt", "w") as hout:
    print("\t".join(["Chr", "Start", "End", "Ref", "Alt"]), file = hout)
    for chr, start, end, ref, alt, F in selected_mutations:
        print("\t".join([chr, str(start), str(end), ref, alt]), file = hout)

# the same mutations in vcf, without the VEP annotation (CSQ) and the sample columns
with open(out_dir + "/" + mutation_sample + ".mutation.vcf", "w") as hout:
    print("##fileformat=VCFv4.2", file = hout)
    print("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]), file = hout)
    for chr, start, end, ref, alt, F in selected_mutations:
        info = ";".join([x for x in F[7].split(";") if x != "" and not x.startswith("CSQ=")])
        print("\t".join(F[0:7] + [info]), file = hout)


# 2. SVs confined within a novel junction (only the deletions among them are linked to junctions),
#    and the SVs with a breakpoint in the region of chr22
selected_svs = []
with open(sv_file) as hin:
    for line in hin:
        if line.startswith("#"): continue
        F = line.rstrip("\n").split("\t")
        if F[0] == "Chr_1":
            sv_header = F
            continue
        chr1, pos1, chr2, pos2, sv_type = F[0], int(F[1]), F[3], int(F[4]), F[7]
        is_within = chr1 == chr2 and any(contains_sv(J, chr1, pos1, pos2) for J in novel_junctions)
        is_region = (chr1 == region_chr and region_start <= pos1 <= region_end) or \
                    (chr2 == region_chr and region_start <= pos2 <= region_end)
        if is_within or is_region:
            selected_svs.append(F)

with open(out_dir + "/" + mutation_sample + ".genomonSV.txt", "w") as hout:
    print("\t".join(sv_header), file = hout)
    for F in selected_svs:
        print("\t".join(F), file = hout)


# 3. SJ.out.tab: the junctions in a 1Mb region of chr22, and all the junctions around the selected mutations and SVs
def is_selected(J):
    if any(near_mutation(J, chr, start) for chr, start, end, ref, alt, F in selected_mutations): return True
    if any(F[0] == F[3] and contains_sv(J, F[0], int(F[1]), int(F[4])) for F in selected_svs): return True
    return False

for sample in samples:
    junctions = mutation_junctions if sample == mutation_sample else read_junctions(sample)
    with open(out_dir + "/" + sample + ".SJ.out.tab", "w") as hout:
        for J in junctions:
            is_region = J[0] == region_chr and int(J[1]) >= region_start and int(J[2]) <= region_end
            if is_region or (sample == mutation_sample and is_selected(J)):
                print("\t".join(J), file = hout)


# 4. reference genome masked with N except around the selected mutations,
#    so that the indels in annovar format can be converted without downloading the whole genome
fasta = pysam.FastaFile(ref_file)
margin = 1000
chr2windows = {}
for chr, start, end, ref, alt, F in selected_mutations:
    chr2windows.setdefault(chr, []).append((start - margin, end + margin))

with open(tmp_dir + "/reference.fa", "w") as hout:
    for chr in fasta.references:
        if chr not in chr2windows: continue
        seq = bytearray(b"N" * fasta.get_reference_length(chr))
        for start, end in chr2windows[chr]:
            seq[start:end] = fasta.fetch(chr, start, end).encode()
        print(">" + chr, file = hout)
        for i in range(0, len(seq), 60):
            print(seq[i:(i + 60)].decode(), file = hout)

with open(out_dir + "/reference.masked.fa.gz", "wb") as hout:
    subprocess.check_call(["bgzip", "-c", "-l", "9", tmp_dir + "/reference.fa"], stdout = hout)
pysam.faidx(out_dir + "/reference.masked.fa.gz")

subprocess.check_call(["rm", "-rf", tmp_dir])
