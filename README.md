# Database Search and Annotation Pipeline

An automated Python-based bioinformatics pipeline for nucleotide sequence retrieval, similarity searching, biological annotation, and quality control using NCBI resources.

## Overview

The pipeline accepts a gene name and organism, retrieves a reference mRNA sequence from NCBI RefSeq, searches for similar sequences using NCBI BLAST, processes the resulting alignments, retrieves biological annotations, and generates a quality-control report.

The project uses a modular architecture and a checkpoint-based execution system to support recovery and avoid unnecessarily repeating completed stages.

## Pipeline Workflow

1. **Sequence Retrieval**
   - Searches NCBI Entrez.
   - Selects a RefSeq mRNA accession.
   - Retrieves and validates the FASTA sequence.

2. **BLAST Search**
   - Submits the query sequence to NCBI BLAST.
   - Uses BLASTN against the nucleotide database (nt).
   - Monitors the search request and retrieves tabular results.

3. **Result Parsing**
   - Parses BLAST alignment records.
   - Calculates query coverage.
   - Validates numerical fields and alignment coordinates.
   - Processes and filters the results.

4. **Biological Annotation**
   - Retrieves GenBank records for selected accessions.
   - Extracts gene and organism information.
   - Produces an annotation table and summary.

5. **Quality Control**
   - Checks query identity and sequence length.
   - Identifies self-matches and duplicate accessions.
   - Validates annotation completeness.
   - Generates a quality-control report.

## Reliability and Recovery

The pipeline includes a checkpoint management system with:

- Persistent pipeline state in JSON format.
- Stage-level completion tracking.
- Configuration fingerprinting.
- SHA-256 checksums for stage outputs.
- File existence, size, path, and checksum validation.
- Downstream checkpoint invalidation when an upstream stage must be rerun.
- Preservation of BLAST request identifiers for recovery.

These mechanisms help prevent unnecessary recomputation and detect modified or corrupted outputs.

## Project Structure

```text
Database-Search-Annotation/
├── data/
│   └── raw/
│       └── BRCA1/
│           ├── query.fasta
│           └── query_metadata.json
├── results/
│   └── BRCA1/
│       ├── blast_hits.csv
│       ├── processed_blast_hits.csv
│       ├── annotation_table.csv
│       ├── annotation_summary.json
│       ├── search_parameters.json
│       └── quality_control_report.json
├── state/
│   └── BRCA1/
│       └── pipeline_state.json
├── src/
│   ├── config.py
│   ├── sequence_retrieval.py
│   ├── blast_search.py
│   ├── result_parser.py
│   ├── annotation.py
│   ├── quality_control.py
│   ├── pipeline_manager.py
│   └── main.py
├── requirements.txt
├── .gitignore
└── README.md
