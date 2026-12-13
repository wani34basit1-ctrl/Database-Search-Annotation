
import os

# --------------------------------------------------
# GENERAL CONFIGURATION
# --------------------------------------------------

EMAIL = os.getenv("NCBI_EMAIL", "your_email@example.com")

GENE_NAME = os.getenv("GENE_NAME", "TP53")
ORGANISM = os.getenv("ORGANISM", "Homo sapiens")

DATABASE = "nuccore"
MAX_RECORDS = 20


# --------------------------------------------------
# GENE-SPECIFIC DIRECTORIES
# --------------------------------------------------

GENE_NAME = GENE_NAME.upper()

RAW_DIR = os.path.join("data", "raw", GENE_NAME)
RESULTS_DIR = os.path.join("results", GENE_NAME)

os.makedirs(RAW_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)


# --------------------------------------------------
# SEQUENCE RETRIEVAL
# --------------------------------------------------

OUTPUT_FASTA = os.path.join(RAW_DIR, "query.fasta")
OUTPUT_METADATA = os.path.join(RAW_DIR, "query_metadata.json")


# --------------------------------------------------
# BLAST CONFIGURATION
# --------------------------------------------------

BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"

BLAST_PROGRAM = "blastn"
BLAST_DATABASE = "nt"

EXPECT_VALUE = 10
HITLIST_SIZE = 100

BLAST_TOOL = "DatabaseSearchAnnotation"
BLAST_TIMEOUT = 3600

BLAST_OUTPUT = os.path.join(RESULTS_DIR, "blast_hits.csv")
BLAST_METADATA = os.path.join(RESULTS_DIR, "search_parameters.json")


# --------------------------------------------------
# BIOLOGICAL ANNOTATION
# --------------------------------------------------

ANNOTATION_INPUT = os.path.join(
    RESULTS_DIR,
    "processed_blast_hits.csv"
)

ANNOTATION_OUTPUT = os.path.join(
    RESULTS_DIR,
    "annotation_table.csv"
)

ANNOTATION_TOP_N = 20
ANNOTATION_BATCH_SIZE = 10

ANNOTATION_SUMMARY = os.path.join(
    RESULTS_DIR,
    "annotation_summary.json"
)

# --------------------------------------------------
# QUALITY CONTROL
# --------------------------------------------------

QC_REPORT = os.path.join(
    RESULTS_DIR,
    "quality_control_report.json"
)
