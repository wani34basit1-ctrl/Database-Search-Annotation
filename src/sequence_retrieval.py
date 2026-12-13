
from Bio import Entrez, SeqIO
import json
import os

from config import (
    EMAIL,
    GENE_NAME,
    ORGANISM,
    DATABASE,
    OUTPUT_FASTA,
    OUTPUT_METADATA,
    MAX_RECORDS
)

# Configure NCBI Entrez
Entrez.email = EMAIL


def search_gene():

    print("\n[1] Searching NCBI database...")

    search_term = (
        f'{GENE_NAME}[Gene] AND '
        f'"{ORGANISM}"[Organism] AND '
        'biomol_mrna[PROP] AND '
        'srcdb_refseq[PROP]'
    )

    handle = Entrez.esearch(
        db=DATABASE,
        term=search_term,
        retmax=MAX_RECORDS,
        sort="relevance"
    )

    record = Entrez.read(handle)
    handle.close()

    ids = record["IdList"]

    if not ids:
        raise ValueError("No RefSeq mRNA records found.")

    print(f"Found {len(ids)} candidate records.")

    return ids


def select_refseq(ids):

    print("\n[2] Selecting RefSeq mRNA...")

    handle = Entrez.esummary(
        db=DATABASE,
        id=",".join(ids)
    )

    summary = Entrez.read(handle)
    handle.close()

    candidates = []

    for item in summary:

        accession = str(item.get("Caption", ""))

        if accession.startswith("NM_"):
            candidates.append({
                "id": str(item["Id"]),
                "accession": accession,
                "title": str(item.get("Title", ""))
            })

    if not candidates:
        raise ValueError("No curated NM_ RefSeq mRNA found.")

    selected = candidates[0]

    print("Selected accession:", selected["accession"])
    print("Description:", selected["title"])

    return selected


def retrieve_fasta(selected):

    print("\n[3] Retrieving FASTA sequence...")

    handle = Entrez.efetch(
        db=DATABASE,
        id=selected["id"],
        rettype="fasta",
        retmode="text"
    )

    sequence = SeqIO.read(handle, "fasta")
    handle.close()

    if len(sequence.seq) == 0:
        raise ValueError("Retrieved sequence is empty.")

    # Validate nucleotide sequence
    valid_bases = set("ACGTUNRYKMSWBDHV")

    if not set(str(sequence.seq).upper()).issubset(valid_bases):
        raise ValueError("Unexpected characters in nucleotide sequence.")

    os.makedirs(os.path.dirname(OUTPUT_FASTA), exist_ok=True)

    SeqIO.write(sequence, OUTPUT_FASTA, "fasta")

    metadata = {
        "gene": GENE_NAME,
        "organism": ORGANISM,
        "accession": selected["accession"],
        "description": selected["title"],
        "sequence_length": len(sequence.seq),
        "sequence_type": "mRNA",
        "source": "NCBI RefSeq",
        "fasta_file": OUTPUT_FASTA
    }

    with open(OUTPUT_METADATA, "w") as file:
        json.dump(metadata, file, indent=4)

    print("\n[4] FASTA retrieved successfully!")
    print("Accession:", selected["accession"])
    print("Sequence length:", len(sequence.seq))
    print("Saved:", OUTPUT_FASTA)
    print("Metadata:", OUTPUT_METADATA)


def main():

    print("=" * 50)
    print("NCBI AUTOMATED SEQUENCE RETRIEVAL")
    print("=" * 50)

    ids = search_gene()

    selected = select_refseq(ids)

    retrieve_fasta(selected)


if __name__ == "__main__":
    main()

