
import pandas as pd
import json
import time

from pathlib import Path
from Bio import Entrez, SeqIO

from config import (
    EMAIL,
    ANNOTATION_INPUT,
    ANNOTATION_OUTPUT,
    ANNOTATION_SUMMARY,
    ANNOTATION_TOP_N,
    ANNOTATION_BATCH_SIZE
)


# Configure NCBI
Entrez.email = EMAIL


def load_blast_hits():

    print("\n[1] Loading processed BLAST hits...")

    input_path = Path(ANNOTATION_INPUT)

    if not input_path.exists():
        raise FileNotFoundError(
            "Processed BLAST results not found."
        )

    df = pd.read_csv(input_path)

    # Retain only preliminary quality-filtered matches
    df = df[
        df["passes_quality_filter"] == True
    ].copy()

    df = df.sort_values("rank")

    df = df.drop_duplicates(
        subset=["accession"]
    )

    df = df.head(ANNOTATION_TOP_N)

    if df.empty:
        raise ValueError("No quality-filtered hits found.")

    print("Selected unique accessions:", len(df))

    return df


def extract_feature(record, feature_type, qualifier):

    values = []

    for feature in record.features:

        if feature.type == feature_type:

            value = feature.qualifiers.get(
                qualifier, []
            )

            values.extend(value)

    return "; ".join(dict.fromkeys(values))


def parse_genbank_record(record):

    annotations = record.annotations

    organism = annotations.get(
        "organism", "Not available"
    )

    taxonomy = annotations.get(
        "taxonomy", []
    )

    gene_name = extract_feature(
        record, "gene", "gene"
    )

    gene_synonym = extract_feature(
        record, "gene", "gene_synonym"
    )

    product = extract_feature(
        record, "CDS", "product"
    )

    if not product:
        product = extract_feature(
            record, "mRNA", "product"
        )

    if not product:
        product = extract_feature(
            record, "gene", "product"
        )

    if not gene_name:
        gene_name = extract_feature(
            record, "CDS", "gene"
        )

    return {

        "accession": record.id,

        "sequence_description": record.description,

        "organism": organism,

        "gene_name": gene_name or "Not annotated",

        "gene_synonym": gene_synonym or "Not available",

        "gene_product": product or "Not annotated",

        "database_sequence_length": len(record.seq),

        "molecule_type": annotations.get(
            "molecule_type", "Not available"
        ),

        "taxonomy": "; ".join(taxonomy),

        "data_source": annotations.get(
            "data_file_division", "Not available"
        )

    }


def retrieve_annotations(accessions):

    print("\n[2] Retrieving NCBI biological annotations...")

    annotation_records = []

    for start in range(
        0,
        len(accessions),
        ANNOTATION_BATCH_SIZE
    ):

        batch = accessions[
            start:start + ANNOTATION_BATCH_SIZE
        ]

        print(
            f"Fetching batch {start // ANNOTATION_BATCH_SIZE + 1}..."
        )

        try:

            handle = Entrez.efetch(
                db="nuccore",
                id=",".join(batch),
                rettype="gb",
                retmode="text"
            )

            records = list(
                SeqIO.parse(handle, "genbank")
            )

            handle.close()

            for record in records:

                annotation = parse_genbank_record(
                    record
                )

                annotation_records.append(annotation)

                print(
                    "Annotated:",
                    annotation["accession"]
                )

        except Exception as error:

            print(
                "Batch retrieval failed:",
                error
            )

        if start + ANNOTATION_BATCH_SIZE < len(accessions):

            time.sleep(1)

    return annotation_records


def create_annotation_table(
    blast_df,
    annotation_records
):

    print("\n[3] Combining BLAST and biological annotations...")

    annotation_df = pd.DataFrame(
        annotation_records
    )

    if annotation_df.empty:
        raise ValueError(
            "No NCBI annotation records were retrieved."
        )

    # Normalize accession identifiers
    blast_df["accession"] = (
        blast_df["accession"].astype(str).str.strip()
    )

    annotation_df["accession"] = (
        annotation_df["accession"].astype(str).str.strip()
    )

    # Merge using exact versioned accession
    final_df = blast_df.merge(
        annotation_df,
        on="accession",
        how="left",
        validate="one_to_one"
    )

    final_df["annotation_status"] = (
        final_df["organism"]
        .apply(
            lambda x:
            "Retrieved" if pd.notna(x)
            else "Not retrieved"
        )
    )

    return final_df


def save_annotation_table(df):

    print("\n[4] Saving final annotation table...")

    output_path = Path(ANNOTATION_OUTPUT)

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    df.to_csv(
        output_path,
        index=False
    )

    print("Saved:", output_path)

    print(
        "Successfully annotated:",
        (df["annotation_status"] == "Retrieved").sum()
    )

    print(
        "Missing annotations:",
        (df["annotation_status"] != "Retrieved").sum()
    )


def save_annotation_summary(df):

    summary = {

        "total_hits": len(df),

        "annotated_hits": int(
            (df["annotation_status"] == "Retrieved").sum()
        ),

        "unannotated_hits": int(
            (df["annotation_status"] != "Retrieved").sum()
        ),

        "organisms_identified": sorted(
            df["organism"].dropna().unique().tolist()
        ),

        "genes_identified": sorted(
            df["gene_name"].dropna().unique().tolist()
        )

    }

    with open(
        ANNOTATION_SUMMARY,
        "w"
    ) as file:

        json.dump(
            summary,
            file,
            indent=4
        )


def main():

    print("=" * 55)
    print("NCBI AUTOMATED BIOLOGICAL ANNOTATION")
    print("=" * 55)

    blast_df = load_blast_hits()

    accessions = blast_df[
        "accession"
    ].tolist()

    annotation_records = retrieve_annotations(
        accessions
    )

    final_df = create_annotation_table(
        blast_df,
        annotation_records
    )

    save_annotation_table(final_df)

    save_annotation_summary(final_df)

    print("\nTop annotated matches:")

    columns = [
        "rank",
        "accession",
        "organism",
        "gene_name",
        "identity",
        "query_coverage",
        "evalue"
    ]

    print(
        final_df[columns].head(10).to_string(
            index=False
        )
    )

    print("\nBiological annotation completed!")


if __name__ == "__main__":
    main()

