
from Bio import SeqIO
import re
import subprocess
from tqdm import tqdm

# Define your specific sequences and output file

U3 = "GGAGTAAATTAACCCTTCCA"
U5 = "AGTGTGGAAAATCTCTAGCA"  

input_file = "Path/to/input/ISA_In.fasta"
output_file = "Path/to/output/HG_hits.txt"
blast_db = "Path/to/HGdatabase/human_genome_db" 

def perform_blast(read_id, subsequence, site_name):
    blast_output = subprocess.run(
        ["blastn", "-db", blast_db, "-query", "-", "-outfmt", "5"],
        input=f">{read_id}\n{subsequence}",
        text=True,
        capture_output=True
    )

    if "Homo sapiens" in blast_output.stdout:
        chromosome = re.search(r'chromosome (\w+)', blast_output.stdout)
        query_start_end = re.search(r'<Hsp_query-from>(\d+)</Hsp_query-from>.*?<Hsp_query-to>(\d+)</Hsp_query-to>', blast_output.stdout, re.DOTALL)
        if chromosome and query_start_end:
            return f"{site_name} on Chromosome: {chromosome.group(1)} (Query: {query_start_end.group(1)}-{query_start_end.group(2)})"
    return None


with open(output_file, "w") as out_file:

    total_records = sum(1 for _ in SeqIO.parse(input_file, "fasta"))

    for record in tqdm(SeqIO.parse(input_file, "fasta"), total=total_records, desc="Processing reads"):
        read_id = record.id
        sequence = str(record.seq)
        sites_found = []

        # Process all occurrences of U5
        for match in re.finditer(U5, sequence):
            start_pos_1 = match.end()
            end_pos_1 = start_pos_1 + 100
            if end_pos_1 <= len(sequence):
                subsequence_1 = sequence[start_pos_1:end_pos_1]
                print(f"Performing local BLAST for read {read_id} (U5 occurrence)...")
                result = perform_blast(read_id, subsequence_1, "U5")
                if result:
                    sites_found.append(result)

        # Process all occurrences of U3
        for match in re.finditer(U3, sequence):
            end_pos_2 = match.start()
            start_pos_2 = end_pos_2 - 100
            if start_pos_2 >= 0:
                subsequence_2 = sequence[start_pos_2:end_pos_2]
                print(f"Performing local BLAST for read {read_id} (U3 occurrence)...")
                result = perform_blast(read_id, subsequence_2, "U3")
                if result:
                    sites_found.append(result)

        
        if sites_found:
            out_file.write(f"Read ID: {read_id}, " + "; ".join(sites_found) + "\n")

print("Processing complete. Results are saved in", output_file)
