# Importing Packages
from pathlib import Path
from Bio import Entrez, SeqIO
import re

# Folder Directions And Creations
source = Path(__file__).resolve().parent

input_dir = source / "input"
results_dir = source / "results"
blast_dir = source / "blast"
logs_dir = source / "logs"

for folder in [input_dir, results_dir, blast_dir, logs_dir]:
    folder.mkdir(exist_ok=True)

# Welcome Message
print("====================================")
print("🔬 Welcome to the Bioinformatics Pipeline!")
print("This tool fetches gene sequences, finds ORFs, and generates RNA, protein, and reverse complement sequences.\n")

# Input (gene names)
gene_names = input("Please enter the gene names you want to analyze (comma separated, e.g., BRCA1, TP53): ")
gene_list = [gene.strip() for gene in gene_names.split(",")]
print()


# Entrez Setup
Entrez.email = "faezeh.rahi72@gmail.com"

# Dictionary to store sequences
gene_sequences = {}


# Main Pipeline
for gene in gene_list:
    try:
        print(f"\n📥 Fetching sequences for gene: {gene}...")

        # Step 1: Fetch Sequences
        try:
            control = Entrez.esearch(db="nucleotide", term=gene, retmax=5)
            record = Entrez.read(control)

            print(f"✅ Total hits found: {record['Count']}")
            print(f"ID list for this gene: {record['IdList']}")

            if not record['IdList']:
                print(f"⚠️ No sequences found for {gene}, skipping...")
                continue

            # Fetch all IDs properly
            handle = Entrez.efetch(db="nucleotide", id=record["IdList"], rettype="fasta", retmode="text")
            sequences = list(SeqIO.parse(handle, "fasta"))  # list of SeqRecord objects
            gene_sequences[gene] = sequences

        except Exception as e:
            print(f"⚠️ Error fetching sequences for {gene}. See logs for details.")
            with open(logs_dir / "errors.log", "a") as log:
                log.write(f"{gene} - Error fetching sequences: {e}\n")
            continue

        # Step 2: Save FASTA
        try:
            fasta_path = results_dir / f"{gene}_sequences.fasta"
            with open(fasta_path, "w") as file:
                SeqIO.write(gene_sequences[gene], file, "fasta")
            print(f"💾 Saved {len(gene_sequences[gene])} sequences to {fasta_path}")

        except Exception as e:
            print(f"⚠️ Error saving FASTA for {gene}. See logs for details.")
            with open(logs_dir / "errors.log", "a") as log:
                log.write(f"{gene} - Error saving FASTA: {e}\n")
            continue

        # Step 3: ORF Finding
        try:
            orf_path = results_dir / f"{gene}_DNA_ORFs.fasta"
            with open(orf_path, "w") as f:
                for record in SeqIO.parse(fasta_path, "fasta-pearson"):
                    record.seq = record.seq.upper()
                    pattern = re.compile(r"ATG(?:[ATGC]{3})*?(?:TAA|TAG|TGA)", re.IGNORECASE)

                    for i, ORF in enumerate(pattern.finditer(str(record.seq)), start=1):
                        orf_id = f"{gene}_{record.id}_ORF{i}_start{ORF.start()}_End{ORF.end()}_length{len(ORF.group())}"
                        seq_orf = ORF.group()
                        f.write(f">{orf_id}\n{seq_orf}\n")
            print(f"🔍 ORFs saved to {orf_path}")

        except Exception as e:
            print(f"⚠️ Error finding ORFs for {gene}. See logs for details.")
            with open(logs_dir / "errors.log", "a") as log:
                log.write(f"{gene} - Error finding ORFs: {e}\n")
            continue

        # Step 4: Transcription / Translation / Reverse Complement
        try:
            files = {
                "rna": open(results_dir / f"{gene}_rna.fasta", "w"),
                "protein": open(results_dir / f"{gene}_protein.fasta", "w"),
                "rev_comp": open(results_dir / f"{gene}_rev_comp.fasta", "w"),
            }

            for record in SeqIO.parse(orf_path, "fasta-pearson"):
                rna = record.seq.transcribe()
                protein = rna.translate(to_stop=True)
                rev_comp = record.seq.reverse_complement()

                files["rna"].write(f">RNA_{record.id}\n{rna}\n")
                files["protein"].write(f">Protein_{record.id}\n{protein}\n")
                files["rev_comp"].write(f">RevComp_{record.id}\n{rev_comp}\n")

            print(f"🧬 RNA, protein, and reverse complement sequences generated for {gene}")

        except Exception as e:
            print(f"⚠️ Error in transcription/translation for {gene}. See logs for details.")
            with open(logs_dir / "errors.log", "a") as log:
                log.write(f"{gene} - Error in central dogma step: {e}\n")

        finally:
            for f in files.values():
                f.close()

        print(f"✅ Processing completed for gene: {gene}")
        print("------------------------------------")

    except Exception as e:
        # Catch-all for any unexpected errors
        print(f"⚠️ Unexpected error for {gene}. See logs for details.")
        with open(logs_dir / "errors.log", "a") as log:
            log.write(f"{gene} - Unexpected error: {e}\n")


# Pipeline Finished
print("\n====================================")
print("🎉 Pipeline completed successfully!")
print(f"Results saved in: {results_dir}")
print(f"Logs saved in: {logs_dir}")
print("Thank you for using the Bioinformatics Pipeline!")
print("====================================")
