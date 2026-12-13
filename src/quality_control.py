
import pandas as pd
import json

from Bio import SeqIO

from config import (
    OUTPUT_FASTA,
    OUTPUT_METADATA,
    BLAST_OUTPUT,
    ANNOTATION_OUTPUT,
    QC_REPORT
)


# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

def load_data():

    query = SeqIO.read(OUTPUT_FASTA, "fasta")

    blast = pd.read_csv(
        BLAST_OUTPUT.replace(
            "blast_hits.csv",
            "processed_blast_hits.csv"
        )
    )

    annotation = pd.read_csv(ANNOTATION_OUTPUT)

    return query, blast, annotation


# --------------------------------------------------
# QUERY VALIDATION
# --------------------------------------------------


def validate_query(query):

    print("\n[1] Validating query sequence...")

    with open(OUTPUT_METADATA) as file:
        metadata = json.load(file)

    # Preserve the exact versioned FASTA accession
    fasta_accession = str(query.id)

    metadata_accession = str(
        metadata.get("accession", "")
    )

    if not metadata_accession:
        raise ValueError("Accession missing from metadata.")

    # Compare accession bases while allowing version suffix differences
    normalized_fasta = fasta_accession.split(".")[0]
    normalized_metadata = metadata_accession.split(".")[0]

    if normalized_fasta != normalized_metadata:
        raise ValueError(
            "FASTA and metadata accession mismatch: "
            f"{fasta_accession} vs {metadata_accession}"
        )

    # Validate sequence length
    actual_length = len(query.seq)
    metadata_length = int(metadata.get("sequence_length", 0))

    if actual_length <= 0:
        raise ValueError("Query sequence is empty.")

    if actual_length != metadata_length:
        raise ValueError(
            f"Sequence length mismatch: FASTA={actual_length}, "
            f"metadata={metadata_length}"
        )

    print("Exact query accession:", fasta_accession)
    print("Query length:", actual_length)
    print("Accession consistency: PASSED")
    print("Sequence length consistency: PASSED")

    return fasta_accession


# --------------------------------------------------
# ACCESSION NORMALIZATION
# --------------------------------------------------

def normalize_accession(accession):

    return str(accession).split(".")[0]


# --------------------------------------------------
# SELF-MATCH CHECK
# --------------------------------------------------

def check_self_matches(blast, query_accession):

    print("\n[2] Checking self-matches...")

    normalized_query = normalize_accession(query_accession)

    normalized_subjects = blast[
        "accession"
    ].apply(normalize_accession)

    self_matches = blast[
        normalized_subjects == normalized_query
    ]

    print("Self-matches:", len(self_matches))

    if not self_matches.empty:

        print(
            "Self-match accession:",
            self_matches["accession"].tolist()
        )

    return len(self_matches)


# --------------------------------------------------
# DUPLICATE ACCESSION CHECK
# --------------------------------------------------

def check_duplicates(blast):

    print("\n[3] Checking duplicate accessions...")

    total_records = len(blast)

    unique_accessions = blast[
        "accession"
    ].nunique()

    duplicate_records = total_records - unique_accessions

    print("Total alignment records:", total_records)
    print("Unique accessions:", unique_accessions)
    print("Repeated accession records:", duplicate_records)

    return unique_accessions, duplicate_records


# --------------------------------------------------
# ANNOTATION CHECK
# --------------------------------------------------


def check_annotations(annotation, blast):

    print("\n[4] Checking annotation completeness...")

    required_columns = [
        "accession",
        "organism",
        "gene_name",
        "annotation_status"
    ]

    missing_columns = [
        column for column in required_columns
        if column not in annotation.columns
    ]

    if missing_columns:
        raise ValueError(
            "Annotation columns missing: "
            + ", ".join(missing_columns)
        )

    if annotation.empty:
        raise ValueError("Annotation table is empty.")

    # Validate accession values
    if annotation["accession"].isna().any():
        raise ValueError("Missing accessions in annotation table.")

    annotation_accessions = (
        annotation["accession"].astype(str).str.strip()
    )

    if annotation_accessions.eq("").any():
        raise ValueError("Empty accessions in annotation table.")

    # Confirm annotations correspond to BLAST hits
    blast_accessions = set(
        blast["accession"].dropna().astype(str).str.strip()
    )

    unmatched = set(annotation_accessions) - blast_accessions

    if unmatched:
        raise ValueError(
            "Annotations contain accessions absent from BLAST results: "
            + ", ".join(sorted(unmatched))
        )

    # Validate annotation status
    if annotation["annotation_status"].isna().any():
        raise ValueError("Missing annotation status values.")

    statuses = (
        annotation["annotation_status"].astype(str).str.strip()
    )

    if statuses.eq("").any():
        raise ValueError("Empty annotation status values.")

    total = len(annotation)

    annotated = int(
        statuses.eq("Retrieved").sum()
    )

    missing = total - annotated

    # Check annotation fields for successfully retrieved records
    retrieved = annotation.loc[
        statuses.eq("Retrieved")
    ]

    for column in ["organism", "gene_name"]:
        if retrieved[column].isna().any():
            raise ValueError(
                f"Retrieved annotations contain missing {column} values."
            )

        if retrieved[column].astype(str).str.strip().eq("").any():
            raise ValueError(
                f"Retrieved annotations contain empty {column} values."
            )

    print("Total records:", total)
    print("Annotated records:", annotated)
    print("Missing records:", missing)
    print("BLAST accession consistency: PASSED")

    return total, annotated, missing


# --------------------------------------------------
# ALIGNMENT QUALITY CHECK
# --------------------------------------------------

def check_quality(blast):

    print("\n[5] Checking alignment quality...")

    high_identity = int(
        (blast["identity"] >= 95).sum()
    )

    high_coverage = int(
        (blast["query_coverage"] >= 90).sum()
    )

    print("Hits with identity >= 95%:", high_identity)
    print("Hits with coverage >= 90%:", high_coverage)

    return high_identity, high_coverage


# --------------------------------------------------
# GENERATE QC REPORT
# --------------------------------------------------

def generate_report(
    query_accession,
    self_matches,
    unique_accessions,
    duplicates,
    total,
    annotated,
    missing,
    high_identity,
    high_coverage
):

    report = {

        "query_accession": query_accession,

        "self_matches": self_matches,

        "unique_accessions": unique_accessions,

        "duplicate_records": duplicates,

        "total_annotated_records": total,

        "successfully_annotated": annotated,

        "missing_annotations": missing,

        "hits_identity_above_95_percent": high_identity,

        "hits_coverage_above_90_percent": high_coverage

    }

    with open(QC_REPORT, "w") as file:

        json.dump(report, file, indent=4)

    print("\nQuality control report saved:", QC_REPORT)


def validate_report_consistency(
    query_accession,
    blast,
    annotation,
    report
):

    print("\n[6] Validating QC report consistency...")

    expected_unique = blast["accession"].nunique()

    expected_duplicates = len(blast) - expected_unique

    expected_annotated = int(
        annotation["annotation_status"].eq("Retrieved").sum()
    )

    expected_missing = len(annotation) - expected_annotated

    checks = {
        "query_accession": query_accession,
        "unique_accessions": expected_unique,
        "duplicate_records": expected_duplicates,
        "total_annotated_records": len(annotation),
        "successfully_annotated": expected_annotated,
        "missing_annotations": expected_missing,
        "hits_identity_above_95_percent": int(
            (blast["identity"] >= 95).sum()
        ),
        "hits_coverage_above_90_percent": int(
            (blast["query_coverage"] >= 90).sum()
        )
    }

    for key, expected_value in checks.items():

        if report.get(key) != expected_value:
            raise ValueError(
                f"QC report inconsistency for {key}: "
                f"expected {expected_value}, "
                f"found {report.get(key)}"
            )

    print("All QC report values are consistent.")
    print("QC report validation: PASSED")

    return True


# --------------------------------------------------
# MAIN
# --------------------------------------------------


def main():

    print("=" * 55)
    print("BIOINFORMATICS QUALITY CONTROL")
    print("=" * 55)

    # 1. Load input data
    query, blast, annotation = load_data()

    # 2. Validate query sequence and metadata
    accession = validate_query(query)

    # 3. Check self-matches
    self_matches = check_self_matches(
        blast,
        accession
    )

    # 4. Check duplicate accessions
    unique, duplicates = check_duplicates(blast)

    # 5. Validate annotations
    total, annotated, missing = check_annotations(
        annotation,
        blast
    )

    # 6. Check alignment quality
    high_identity, high_coverage = check_quality(blast)

    # 7. Generate QC report
    generate_report(
        accession,
        self_matches,
        unique,
        duplicates,
        total,
        annotated,
        missing,
        high_identity,
        high_coverage
    )

    # 8. Validate generated report
    with open(QC_REPORT, "r") as file:
        report = json.load(file)

    validate_report_consistency(
        accession,
        blast,
        annotation,
        report
    )

    print("\nQuality control completed!")

if __name__ == "__main__":
    main()

