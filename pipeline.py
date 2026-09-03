from pathlib import Path
from Bio import Entrez, SeqIO
import re
import os

# set up folders
source = Path(__file__).resolve().parent
input_dir = source / "input"
results_dir = source / "results"
blast_dir = source / "blast"
logs_dir = source / "logs"

for folder in [input_dir, results_dir, blast_dir, logs_dir]:
    folder.mkdir(exist_ok=True)

print("Bioinformatics Pipeline - ORF finder and central dogma tool")
print("Fetches gene sequences from NCBI, finds ORFs, and generates RNA/protein/reverse complement sequences.\n")

gene_names = input("Enter gene names, separated by commas (e.g. BRCA1, TP53): ")
gene_list = [gene.strip() for gene in gene_names.split(",") if gene.strip()]

if not gene_list:
    print("No gene names entered, exiting.")
    exit()

# NCBI requires an email for Entrez queries
Entrez.email = os.environ.get("ENTREZ_EMAIL", "your_email@example.com")

# how many sequences to pull per gene - keeping this low for now to avoid long runtimes
MAX_SEQUENCES = 5

gene_sequences = {}

for gene in gene_list:
    print(f"\nFetching sequences for {gene}...")

    # Step 1: search NCBI and fetch sequences
    try:
        search_result = Entrez.esearch(db="nucleotide", term=gene, retmax=MAX_SEQUENCES)
        search_record = Entrez.read(search_result)

        print(f"Found {search_record['Count']} hits, using top {MAX_SEQUENCES}")

        if not search_record["IdList"]:
            print(f"No sequences found for {gene}, skipping.")
            continue

        handle = Entrez.efetch(db="nucleotide", id=search_record["IdList"], rettype="fasta", retmode="text")
        sequences = list(SeqIO.parse(handle, "fasta"))
        gene_sequences[gene] = sequences

    except Exception as e:
        print(f"Error fetching sequences for {gene}, check logs.")
        with open(logs_dir / "errors.log", "a") as log:
            log.write(f"{gene} - fetch error: {e}\n")
        continue

    # Step 2: save the raw sequences
    fasta_path = results_dir / f"{gene}_sequences.fasta"
    try:
        with open(fasta_path, "w") as f:
            SeqIO.write(gene_sequences[gene], f, "fasta")
        print(f"Saved {len(gene_sequences[gene])} sequences to {fasta_path}")
    except Exception as e:
        print(f"Error saving FASTA for {gene}, check logs.")
        with open(logs_dir / "errors.log", "a") as log:
            log.write(f"{gene} - save error: {e}\n")
        continue

    # Step 3: find ORFs
    # note: this is a simple regex-based search on the forward strand only.
    # it does not check all 6 reading frames, so it's more of a quick heuristic
    # than a proper ORF finder like getorf or ORFfinder.
    orf_path = results_dir / f"{gene}_DNA_ORFs.fasta"
    orf_pattern = re.compile(r"ATG(?:[ATGC]{3})*?(?:TAA|TAG|TGA)", re.IGNORECASE)

    try:
        with open(orf_path, "w") as f:
            for seq_record in SeqIO.parse(fasta_path, "fasta"):
                seq_str = str(seq_record.seq).upper()

                for i, match in enumerate(orf_pattern.finditer(seq_str), start=1):
                    orf_id = f"{gene}_{seq_record.id}_ORF{i}_start{match.start()}_end{match.end()}_len{len(match.group())}"
                    f.write(f">{orf_id}\n{match.group()}\n")

        print(f"ORFs saved to {orf_path}")

    except Exception as e:
        print(f"Error finding ORFs for {gene}, check logs.")
        with open(logs_dir / "errors.log", "a") as log:
            log.write(f"{gene} - ORF error: {e}\n")
        continue

    # Step 4: transcription, translation, reverse complement
    try:
        rna_file = open(results_dir / f"{gene}_rna.fasta", "w")
        protein_file = open(results_dir / f"{gene}_protein.fasta", "w")
        revcomp_file = open(results_dir / f"{gene}_rev_comp.fasta", "w")

        for seq_record in SeqIO.parse(orf_path, "fasta"):
            rna = seq_record.seq.transcribe()
            protein = rna.translate(to_stop=True)
            rev_comp = seq_record.seq.reverse_complement()

            rna_file.write(f">RNA_{seq_record.id}\n{rna}\n")
            protein_file.write(f">Protein_{seq_record.id}\n{protein}\n")
            revcomp_file.write(f">RevComp_{seq_record.id}\n{rev_comp}\n")

        print(f"RNA, protein and reverse complement sequences generated for {gene}")

    except Exception as e:
        print(f"Error in transcription/translation step for {gene}, check logs.")
        with open(logs_dir / "errors.log", "a") as log:
            log.write(f"{gene} - transcription/translation error: {e}\n")

    finally:
        rna_file.close()
        protein_file.close()
        revcomp_file.close()

    print(f"Done with {gene}")

print("\nPipeline finished.")
print(f"Results in: {results_dir}")
print(f"Logs in: {logs_dir}")
