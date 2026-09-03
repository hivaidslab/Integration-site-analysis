# Integration-site-analysis

Locates HIV integration sites in the human genome from sequencing reads by:

1. Finding U3 and U5 LTR-flanking motif matches in each read.
2. Extracting the 100 bp of genomic sequence adjacent to each match
   (downstream of U5, upstream of U3).
3. BLASTing that flanking sequence against a local human genome BLAST
   database to identify the chromosome and coordinates of the integration
   site.

## Requirements

- Python 3.8+
- [Biopython](https://biopython.org/)
- [tqdm](https://github.com/tqdm/tqdm)
- [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html)
  (`blastn` must be on your `PATH`)
- A local nucleotide BLAST database built from a human genome reference
  (e.g. GRCh38)

Install Python dependencies:

```bash
pip install -r requirements.txt
```

### Building the human genome BLAST database

Download a human genome FASTA (e.g. GRCh38 from Ensembl/NCBI) and build a
BLAST nucleotide database:

```bash
makeblastdb -in GRCh38.fasta -dbtype nucl -out human_genome_db \
    -title "Human Genome DB" -parse_seqids
```

Point `--blast-db` at the resulting `human_genome_db` prefix.

## Usage

```bash
python Integration_site_analysis.py \
    --input reads.fasta \
    --output HG_hits.txt \
    --blast-db /path/to/human_genome_db
```

By default the script uses the lab's standard U3/U5 LTR flanking motifs;
override them if needed:

```bash
python Integration_site_analysis.py \
    --input reads.fasta \
    --output HG_hits.txt \
    --blast-db /path/to/human_genome_db \
    --u5 AGTGTGGAAAATCTCTAGCA \
    --u3 GGAGTAAATTAACCCTTCCA
```

## Output

A text file where each line lists a read ID and the integration site(s)
found for it, e.g.:

```
Read ID: read_00123, U5 on Chromosome: 7 (Query: 12-100); U3 on Chromosome: 7 (Query: 1-88)
```

Reads with no BLAST hit against the human genome are omitted from the
output.

## Reproducing on your own data

1. Clone this repo and install requirements (Python packages + BLAST+).
2. Build or download a local human genome BLAST database (see above).
3. Run the command above, pointing `--input` at your reads FASTA and
   `--blast-db` at your database prefix.

No paths need to be edited in the script — everything is passed via
command-line arguments.
