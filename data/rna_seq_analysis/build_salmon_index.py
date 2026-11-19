#!/usr/bin/env python3
"""
Build Salmon index from NCTC 8325 reference.
Extracts transcripts (CDS regions) from GFF and genome.
"""

from Bio import SeqIO
import gzip

# Parse GFF to extract CDS regions
gff_file = "reference/GCF_000013425.1_ASM1342v1_genomic.gff"
genome_file = "reference/GCF_000013425.1_ASM1342v1_genomic.fna"
transcriptome_file = "reference/GCF_000013425.1_transcripts.fasta"

print("Parsing GFF annotation...")
genes = {}
with open(gff_file) as f:
    for line in f:
        if line.startswith("#"):
            continue
        fields = line.strip().split('\t')
        if len(fields) < 9:
            continue
        
        chrom, source, feature, start, end, score, strand, frame, attrs = fields
        
        if feature != "CDS":
            continue
        
        # Parse attributes to get gene ID
        attr_dict = {}
        for attr in attrs.split(';'):
            if '=' in attr:
                key, val = attr.split('=', 1)
                attr_dict[key] = val
        
        gene_id = attr_dict.get('gene', attr_dict.get('locus_tag', chrom))
        
        if gene_id not in genes:
            genes[gene_id] = {
                'chrom': chrom,
                'regions': [],
                'strand': strand
            }
        
        genes[gene_id]['regions'].append((int(start)-1, int(end)))  # 0-based

print(f"Found {len(genes)} genes")

# Load genome
print("Loading genome sequence...")
genome_dict = SeqIO.to_dict(SeqIO.parse(genome_file, "fasta"))

# Extract and write transcripts
print("Extracting transcripts...")
transcript_count = 0
with open(transcriptome_file, 'w') as out:
    for gene_id, info in sorted(genes.items()):
        chrom = info['chrom']
        strand = info['strand']
        regions = sorted(info['regions'])
        
        if chrom not in genome_dict:
            continue
        
        seq = genome_dict[chrom].seq
        
        # Extract exons (CDS regions)
        transcript_seq = ""
        for start, end in regions:
            transcript_seq += str(seq[start:end])
        
        # Reverse complement if on minus strand
        if strand == "-":
            transcript_seq = str(SeqIO.SeqRecord(transcript_seq).seq.reverse_complement())
        
        # Write to FASTA
        if len(transcript_seq) > 0:
            out.write(f">{gene_id}\n{transcript_seq}\n")
            transcript_count += 1

print(f"Wrote {transcript_count} transcripts to {transcriptome_file}")
