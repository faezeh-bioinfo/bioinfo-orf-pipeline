ORF Finder & Central Dogma Pipeline

A simple bioinformatics pipeline built in Python that:

Fetches DNA sequences from NCBI by gene name.

Finds Open Reading Frames (ORFs).

Performs transcription, translation, and reverse complement.

Saves results in FASTA format.

This project was developed as a practice to automate common molecular biology tasks.

🚀 Features

Input one or multiple gene names.

Automatically downloads sequences from NCBI nucleotide database.

Detects ORFs using regex pattern matching.

Generates RNA, protein, and reverse complement sequences.

Logs errors in case something goes wrong.

🛠 Requirements

You only need Python 3 and Biopython installed.
Other modules (re, pathlib) are built into Python.

Install Biopython with:

pip install biopython

📂 Project Structure
project/
│── pipeline.py           # Main script
│── README.md             # Documentation
│── results/              # Generated FASTA results
│── blast/                # (Reserved for BLAST outputs)
│── logs/                 # Error logs

▶️ Usage

Run the script in terminal or PyCharm:

python pipeline.py


When asked, type gene names separated by commas:

Please enter the name of genes (comma separated): BRCA1, TP53


⚠️ Important: In the script, you will see this line:

Entrez.email = "faezeh.rahi72@gmail.com"


Replace it with your own email before running.
(NCBI requires an email for identification when downloading sequences).

📌 Example

Input:

BRCA1


Output files in results/:

BRCA1_sequences.fasta

BRCA1_DNA_ORFs.fasta

BRCA1_rna.fasta

BRCA1_protein.fasta

BRCA1_rev_comp.fasta

🔮 Future Improvements

Add BLAST search integration.

Add ORF length statistics & visualization.

Dockerize the pipeline for reproducibility.

👩‍💻 Author

Faezeh Rahi

Biotechnology student & bioinformatics enthusiast
