#!/usr/bin/env python3
"""
Integration_site_analysis.py

Identify the human genomic integration site of HIV-1 reads by locating the
U3/U5 LTR flanking sequences in each read, extracting the 100 bp of host
genome adjacent to each hit, and BLASTing that flanking sequence against a
local human genome BLAST database to determine the chromosome and
coordinates of the integration site.

For each read:
  1. Every occurrence of the U5 motif is found; the 100 bp immediately
     downstream of the U5 match is extracted and BLASTed.
  2. Every occurrence of the U3 motif is found; the 100 bp immediately
     upstream of the U3 match is extracted and BLASTed.
  3. Any BLAST hit against "Homo sapiens" is reported with its chromosome
     and query coordinates.

Usage
-----
    python Integration_site_analysis.py \\
        --input reads.fasta \\
        --output HG_hits.txt \\
        --blast-db /path/to/human_genome_db \\
        --u5 AGTGTGGAAAATCTCTAGCA \\
        --u3 GGAGTAAATTAACCCTTCCA

Requirements
------------
    - biopython (Bio.SeqIO)
    - tqdm
    - NCBI BLAST+ (`blastn` on PATH)
    - A pre-built local BLAST nucleotide database of the human genome
      (see README.md for how to build one)
"""

import argparse
import re
import subprocess
from Bio import SeqIO
from tqdm import tqdm

FLANK_LENGTH = 100


def perform_blast(read_id, subsequence, site_name, blast_db):
    """BLAST a flanking subsequence against the human genome DB.

    Returns a formatted hit description string if a human genome match is
    found, otherwise None.
    """
    blast_output = subprocess.run(
        ["blastn", "-db", blast_db, "-query", "-", "-outfmt", "5"],
        input=f">{read_id}\n{subsequence}",
        text=True,
        capture_output=True,
    )

    if blast_output.returncode != 0:
        print(f"Warning: blastn failed for read {read_id} ({site_name}): "
              f"{blast_output.stderr.strip()}")
        return None

    if "Homo sapiens" in blast_output.stdout:
        chromosome = re.search(r'chromosome (\w+)', blast_output.stdout)
        query_start_end = re.search(
            r'<Hsp_query-from>(\d+)</Hsp_query-from>.*?<Hsp_query-to>(\d+)</Hsp_query-to>',
            blast_output.stdout, re.DOTALL
        )
        if chromosome and query_start_end:
            return (f"{site_name} on Chromosome: {chromosome.group(1)} "
                     f"(Query: {query_start_end.group(1)}-{query_start_end.group(2)})")
    return None


def find_flanking_hits(sequence, read_id, motif, side, blast_db):
    """Find all occurrences of `motif` in `sequence` and BLAST the adjacent
    flanking region. `side` is 'downstream' (for U5) or 'upstream' (for U3).
    """
    hits = []
    for match in re.finditer(motif, sequence):
        if side == "downstream":
            start = match.end()
            end = start + FLANK_LENGTH
            if end > len(sequence):
                continue
            subsequence = sequence[start:end]
        else:  # upstream
            end = match.start()
            start = end - FLANK_LENGTH
            if start < 0:
                continue
            subsequence = sequence[start:end]

        label = "U5" if side == "downstream" else "U3"
        print(f"Performing local BLAST for read {read_id} ({label} occurrence)...")
        result = perform_blast(read_id, subsequence, label, blast_db)
        if result:
            hits.append(result)
    return hits


def main():
    parser = argparse.ArgumentParser(
        description="Locate HIV integration sites by BLASTing U3/U5-flanking "
                     "sequences against a local human genome BLAST database."
    )
    parser.add_argument("--input", required=True, help="Input reads FASTA file.")
    parser.add_argument("--output", required=True, help="Output hits text file.")
    parser.add_argument("--blast-db", required=True,
                         help="Path (prefix) of the local human genome BLAST nucleotide database.")
    parser.add_argument("--u5", default="AGTGTGGAAAATCTCTAGCA",
                         help="U5 LTR flanking motif sequence.")
    parser.add_argument("--u3", default="GGAGTAAATTAACCCTTCCA",
                         help="U3 LTR flanking motif sequence.")
    args = parser.parse_args()

    with open(args.output, "w") as out_file:
        total_records = sum(1 for _ in SeqIO.parse(args.input, "fasta"))
        for record in tqdm(SeqIO.parse(args.input, "fasta"), total=total_records,
                            desc="Processing reads"):
            read_id = record.id
            sequence = str(record.seq)

            sites_found = []
            sites_found += find_flanking_hits(sequence, read_id, args.u5, "downstream", args.blast_db)
            sites_found += find_flanking_hits(sequence, read_id, args.u3, "upstream", args.blast_db)

            if sites_found:
                out_file.write(f"Read ID: {read_id}, " + "; ".join(sites_found) + "\n")

    print(f"Processing complete. Results are saved in {args.output}")


if __name__ == "__main__":
    main()
