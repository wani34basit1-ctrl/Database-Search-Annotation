
import pandas as pd
from Bio import SeqIO
from pathlib import Path

from config import(
    OUTPUT_FASTA,
    BLAST_OUTPUT,
    ANNOTATION_INPUT
)


INPUT_FILE = BLAST_OUTPUT
OUTPUT_FILE = ANNOTATION_INPUT

EVALUE_THRESHOLD = 1e-5
COVERAGE_THRESHOLD = 50.0


def load_query_length():

    print("\n[1] Loading query sequence...")

    query = SeqIO.read(OUTPUT_FASTA, "fasta")

    query_length = len(query.seq)

    if query_length == 0:
        raise ValueError("Query sequence is empty.")

    print("Query length:", query_length)

    return query_length



def load_blast_results():

    print("\n[2] Loading BLAST results...")

    input_path = Path(INPUT_FILE)

    if not input_path.exists():
        raise FileNotFoundError(
            f"BLAST results not found: {INPUT_FILE}"
        )

    # NCBI CSV output has no header in our current file.
    # Therefore, define the 12 standard BLAST columns manually.

    blast_columns = [
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "mismatch",
        "gapopen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore"
    ]

    df = pd.read_csv(
        input_path,
        header=None,
        names=blast_columns,
        skip_blank_lines=True
    )

    if df.empty:
        raise ValueError("BLAST results contain no records.")

    if len(df.columns) != 12:
        raise ValueError(
            "Unexpected BLAST output structure."
        )

    print("Total raw records:", len(df))
    print("BLAST columns:", df.columns.tolist())

    return df



def standardize_columns(df):

    print("\n[3] Standardizing BLAST columns...")

    # Normalize column names
    normalized = {
        col: "".join(
            char.lower()
            for char in str(col)
            if char.isalnum()
        )
        for col in df.columns
    }

    df = df.rename(columns=normalized)

    aliases = {
        "queryaccver": "query_id",
        "queryacc": "query_id",
        "qseqid": "query_id",

        "subjectaccver": "accession",
        "subjectacc": "accession",
        "sacc": "accession",
        "sseqid": "accession",

        "pident": "identity",
        "identity": "identity",

        "alignmentlength": "alignment_length",
        "length": "alignment_length",

        "mismatches": "mismatches",
        "mismatch": "mismatches",

        "gapopens": "gap_opens",
        "gapopen": "gap_opens",

        "qstart": "query_start",
        "qend": "query_end",

        "sstart": "subject_start",
        "send": "subject_end",

        "evalue": "evalue",
        "bitscore": "bit_score",

        "stitle": "description"
    }

    df = df.rename(
        columns={
            col: aliases[col]
            for col in df.columns
            if col in aliases
        }
    )

    required_columns = [
        "accession",
        "identity",
        "alignment_length",
        "query_start",
        "query_end",
        "evalue",
        "bit_score"
    ]

    missing = [
        col for col in required_columns
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            "Required BLAST columns missing: "
            + ", ".join(missing)
            + ". Check the original CSV header."
        )

    print("BLAST columns standardized.")

    return df



def calculate_statistics(df, query_length):

    print("\n[4] Calculating alignment statistics...")

    if query_length <= 0:
        raise ValueError("Invalid query sequence length.")

    numeric_columns = [
        "identity",
        "alignment_length",
        "query_start",
        "query_end",
        "evalue",
        "bit_score"
    ]

    original_count = len(df)

    for col in numeric_columns:
        df[col] = pd.to_numeric(
            df[col],
            errors="coerce"
        )

    # Reject malformed numeric records instead of silently dropping them
    invalid_rows = df[numeric_columns].isna().any(axis=1)

    if invalid_rows.any():
        raise ValueError(
            f"{invalid_rows.sum()} BLAST records contain "
            "missing or invalid numeric values."
        )

    # Validate percentage identity
    if not df["identity"].between(0, 100).all():
        raise ValueError("BLAST identity values must be between 0 and 100.")

    # Validate alignment lengths
    if (df["alignment_length"] <= 0).any():
        raise ValueError("Alignment length must be positive.")

    # Validate query coordinates
    if (
        (df["query_start"] < 1).any()
        or (df["query_end"] < 1).any()
        or (df["query_start"] > query_length).any()
        or (df["query_end"] > query_length).any()
    ):
        raise ValueError(
            "BLAST query coordinates exceed query sequence boundaries."
        )

    # Validate E-values and bit scores
    if (df["evalue"] < 0).any():
        raise ValueError("E-values cannot be negative.")

    if (df["bit_score"] < 0).any():
        raise ValueError("Bit scores cannot be negative.")

    # Calculate query coverage using aligned query coordinates
    aligned_query_length = (
        df["query_end"] - df["query_start"]
    ).abs() + 1

    df["query_coverage"] = (
        aligned_query_length / query_length
    ) * 100

    if (df["query_coverage"] > 100).any():
        raise ValueError("Calculated query coverage exceeds 100%.")

    df["query_coverage"] = df["query_coverage"].round(2)

    df["identity"] = df["identity"].round(2)

    print("Validated BLAST records:", original_count)
    print("Coverage and identity processed.")

    return df


def filter_and_rank(df):

    print("\n[5] Filtering and ranking hits...")

    df["passes_quality_filter"] = (
        (df["evalue"] <= EVALUE_THRESHOLD) &
        (df["query_coverage"] >= COVERAGE_THRESHOLD)
    )

    df = df.sort_values(
        by=["evalue", "bit_score", "query_coverage"],
        ascending=[True, False, False]
    )

    df.insert(
        0,
        "rank",
        range(1, len(df) + 1)
    )

    print("Ranked records:", len(df))

    print(
        "Records passing quality filters:",
        df["passes_quality_filter"].sum()
    )

    return df


def save_results(df):

    print("\n[6] Saving processed results...")

    output_path = Path(OUTPUT_FILE)

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    df.to_csv(
        output_path,
        index=False
    )

    print("Saved:", output_path)


def main():

    print("=" * 55)
    print("BLAST RESULT PROCESSING")
    print("=" * 55)

    query_length = load_query_length()

    df = load_blast_results()

    df = standardize_columns(df)

    df = calculate_statistics(
        df,
        query_length
    )

    df = filter_and_rank(df)

    save_results(df)

    print("\nTop 5 BLAST matches:")

    display_columns = [
        "rank",
        "accession",
        "identity",
        "query_coverage",
        "evalue",
        "bit_score",
        "passes_quality_filter"
    ]

    print(
        df[display_columns].head(5).to_string(
            index=False
        )
    )

    print("\nBLAST result processing completed!")


if __name__ == "__main__":
    main()

