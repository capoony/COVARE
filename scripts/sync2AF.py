#!/usr/bin/env python3
"""
Convert SYNC files to AF and weights matrices for HaplotypePCA pipeline.

SYNC file format:
  Chromosome  Position  Identifier  Pop1:counts  Pop2:counts  ...
  where counts are A:T:C:G:N:* format

Output:
  1. AF matrix: CHROM  POS  Sample1  Sample2  ... (allele frequencies, samples as columns)
  2. Weights matrix: CHROM  POS  Sample1_weight  Sample2_weight  ... (depth/coverage)
  3. Position file (optional): CHROM  POS  ALLELES (major/minor alleles)
"""

import sys
import gzip
from collections import defaultdict, Counter
from optparse import OptionParser, OptionGroup

# Author: Martin Kapun (updated for HaplotypePCA)

#########################################################   HELP   #########################################################################
usage = "python %prog --input input.sync [--input input2.sync ...] --output output_prefix"
parser = OptionParser(usage=usage)

group = OptionGroup(parser, """
H E L P:
____________

Converts SYNC files to allele-frequency (AF) and weights matrices suitable for
the HaplotypePCA pipeline. 

Input: One or more SYNC files (gzipped or plain text)
Output: 
  - {prefix}_af.txt: Allele frequency matrix (CHROM POS Sample1 Sample2 ...)
  - {prefix}_weights.txt: Depth/weight matrix (CHROM POS Sample1 Sample2 ...)
  - {prefix}_pos.txt: Position/allele file (CHROM POS MAJOR/MINOR)

The AF matrix contains allele frequencies for the minor allele at each SNP.
The weights matrix contains sequencing depth (sum of all allele counts) at each SNP.
""")

parser.add_option("--input", dest="inputs", action="append",
                  help="Path to SYNC input file(s) (can be specified multiple times, gzipped or plain)")
parser.add_option("--output", dest="out",
                  help="Output prefix for AF and weights matrices")
parser.add_option("--metadata", dest="metadata",
                  help="Optional metadata file to read sample names from (first column must be sample names)")
parser.add_option("--min-depth", dest="min_depth", type="int", default=0,
                  help="Minimum depth per sample (default: 0, no filtering)")
parser.add_option("--max-alleles", dest="max_alleles", type="int", default=2,
                  help="Maximum number of alleles to keep (default: 2, drops multi-allelic sites)")

parser.add_option_group(group)
(options, args) = parser.parse_args()

# Validate arguments
if not options.out:
    parser.error("--output is required")
if not options.inputs or len(options.inputs) == 0:
    parser.error("At least one --input file is required")

#########################################################   FUNCTIONS   #########################################################################

def getAlleles(v):
    '''Get major and minor allele from all populations'''
    allnuc = ""
    for po in v:
        allnuc += sync2string(po)
    if allnuc == "":
        return None
    
    toptwo = Counter(allnuc).most_common(2)
    if len(toptwo) < 2:
        return None
    
    return list(zip(*toptwo))


def sync2string(x):
    '''Convert sync format to string of nucleotides where x is a string in sync format'''
    string = ""
    alleles = ["A", "T", "C", "G"]
    try:
        counts = list(map(int, x.split(":")[:4]))
        ah = dict(zip(alleles, counts))
        for k, v in ah.items():
            string += v * k
        return string
    except:
        return ""


def sync2freqh(x):
    '''Convert string in SYNC format to dictionary of frequencies and depth'''
    nuc = ["A", "T", "C", "G"]
    try:
        counts = list(map(int, x.split(":")[:4]))
        CO = dict(zip(nuc, counts))
        total_depth = sum(CO.values())
        
        if total_depth == 0:
            return None, 0
        
        h = {}
        for k, v in CO.items():
            h[k] = v / float(total_depth)
        
        return h, total_depth
    except:
        return None, 0


def load_data(x):
    '''Import data either from a gzipped or uncompressed file or from STDIN'''
    if x == "-":
        return sys.stdin
    elif x.endswith(".gz"):
        return gzip.open(x, "rt")
    else:
        return open(x, "r")


#########################################################   MAIN   #########################################################################

# Load sample names from metadata if provided
sample_names = None
if options.metadata:
    print(f"Reading sample names from {options.metadata}...", file=sys.stderr)
    sample_names = []
    with open(options.metadata, "r") as f:
        header = f.readline().strip()  # Skip header
        for line in f:
            line = line.strip()
            if not line:
                continue
            fields = line.split(",")
            if fields:
                sample_names.append(fields[0].strip())
    print(f"Read {len(sample_names)} sample names from metadata", file=sys.stderr)

# Store all data
snp_data = []  # List of (chrom, pos, alleles, sample_freqs, sample_depths)
num_samples = None

# Process each input file
for input_file in options.inputs:
    print(f"Processing {input_file}...", file=sys.stderr)
    
    for line in load_data(input_file):
        fields = line.split()
        
        if len(fields) < 4:
            continue
        
        chrom, pos, identifier = fields[:3]
        pops = fields[3:]
        
        # Determine number of samples from first line
        if num_samples is None:
            num_samples = len(pops)
        elif len(pops) != num_samples:
            print(f"Warning: Line has {len(pops)} populations but expected {num_samples}, skipping", file=sys.stderr)
            continue
        
        # Get major and minor alleles
        allele_info = getAlleles(pops)
        
        if allele_info is None:
            continue
        
        allele_counts, freq_counts = allele_info
        if len(allele_counts) < 2:
            continue
        
        major_allele, minor_allele = allele_counts[0], allele_counts[1]
        
        # Extract frequencies and depths for each sample
        sample_freqs = []
        sample_depths = []
        skip_snp = False
        
        for pop in pops:
            freq_dict, depth = sync2freqh(pop)
            
            if freq_dict is None or depth < options.min_depth:
                skip_snp = True
                break
            
            # Get frequency of minor allele
            minor_freq = freq_dict.get(minor_allele, 0)
            sample_freqs.append(minor_freq)
            sample_depths.append(depth)
        
        if skip_snp:
            continue
        
        # Store SNP data
        snp_data.append({
            'chrom': chrom,
            'pos': int(pos),
            'major': major_allele,
            'minor': minor_allele,
            'freqs': sample_freqs,
            'depths': sample_depths
        })

if num_samples is None:
    print("Error: No valid data found in input files", file=sys.stderr)
    sys.exit(1)

# Sort by chromosome and position
snp_data.sort(key=lambda x: (x['chrom'], x['pos']))

print(f"Processed {len(snp_data)} SNPs with {num_samples} samples", file=sys.stderr)

# Write output files
print(f"Writing output files with prefix: {options.out}", file=sys.stderr)

# Use metadata sample names if available, otherwise generate generic names
if sample_names is None:
    sample_names = [f"Sample_{i+1}" for i in range(num_samples)]
elif len(sample_names) != num_samples:
    print(f"Warning: metadata has {len(sample_names)} samples but SYNC has {num_samples}, using generic names", file=sys.stderr)
    sample_names = [f"Sample_{i+1}" for i in range(num_samples)]

# 1. AF matrix (samples as columns)
af_file = f"{options.out}_af.txt"
with open(af_file, "w") as f:
    # Write header
    f.write("CHROM\tPOS\t" + "\t".join(sample_names) + "\n")
    
    # Write data
    for snp in snp_data:
        freq_str = "\t".join(f"{freq:.10g}" for freq in snp['freqs'])
        f.write(f"{snp['chrom']}\t{snp['pos']}\t{freq_str}\n")

print(f"Wrote allele frequency matrix: {af_file}", file=sys.stderr)

# 2. Weights matrix (depth as columns, same samples as AF matrix)
weights_file = f"{options.out}_weights.txt"
with open(weights_file, "w") as f:
    # Write header
    f.write("CHROM\tPOS\t" + "\t".join(sample_names) + "\n")
    
    # Write data
    for snp in snp_data:
        depth_str = "\t".join(str(depth) for depth in snp['depths'])
        f.write(f"{snp['chrom']}\t{snp['pos']}\t{depth_str}\n")

print(f"Wrote weights matrix: {weights_file}", file=sys.stderr)

# 3. Position file (optional, for reference)
pos_file = f"{options.out}_pos.txt"
with open(pos_file, "w") as f:
    f.write("CHROM\tPOS\tALLELES\n")
    for snp in snp_data:
        f.write(f"{snp['chrom']}\t{snp['pos']}\t{snp['major']}/{snp['minor']}\n")

print(f"Wrote position file: {pos_file}", file=sys.stderr)
print("Done!", file=sys.stderr)
