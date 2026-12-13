
import requests
import time
import re
import json
from pathlib import Path
from datetime import datetime, timezone

from Bio import SeqIO

from config import (
    GENE_NAME,
    EMAIL,
    OUTPUT_FASTA,
    BLAST_URL,
    BLAST_PROGRAM,
    BLAST_DATABASE,
    EXPECT_VALUE,
    HITLIST_SIZE,
    BLAST_TOOL,
    BLAST_OUTPUT,
    BLAST_METADATA,
    BLAST_TIMEOUT
)

from pipeline_manager import PipelineState


def get_with_retry(url, params, timeout=60, max_attempts=5):

    for attempt in range(max_attempts):

        try:

            response = requests.get(
                url,
                params=params,
                timeout=timeout
            )

            response.raise_for_status()

            return response

        except requests.exceptions.RequestException as error:

            if attempt == max_attempts - 1:

                raise RuntimeError(
                    f"GET request failed after "
                    f"{max_attempts} attempts: {error}"
                ) from error

            wait_seconds = min(5 * (2 ** attempt), 60)

            print(f"Temporary network error: {error}")
            print(f"Retrying in {wait_seconds} seconds...")

            time.sleep(wait_seconds)


def read_query():

    print("\n[1] Reading query FASTA...")

    fasta_path = Path(OUTPUT_FASTA)

    if not fasta_path.exists():
        raise FileNotFoundError("Query FASTA file not found.")

    sequence = SeqIO.read(fasta_path, "fasta")

    if len(sequence.seq) == 0:
        raise ValueError("Query sequence is empty.")

    print("Query ID:", sequence.id)
    print("Sequence length:", len(sequence.seq))

    return sequence.format("fasta")



def submit_blast(fasta_sequence):

    print("\n[2] Submitting sequence to NCBI BLAST...")

    parameters = {
        "CMD": "Put",
        "PROGRAM": BLAST_PROGRAM,
        "DATABASE": BLAST_DATABASE,
        "QUERY": fasta_sequence,
        "EXPECT": EXPECT_VALUE,
        "HITLIST_SIZE": HITLIST_SIZE,
        "TOOL": BLAST_TOOL,
        "EMAIL": EMAIL
    }

    # Retry temporary network and SSL failures
    max_attempts = 5
    response = None

    for attempt in range(max_attempts):
        try:
            response = requests.post(
                BLAST_URL,
                data=parameters,
                timeout=120
            )

            response.raise_for_status()
            break

        except requests.exceptions.RequestException as error:

            if attempt == max_attempts - 1:
                raise RuntimeError(
                    f"Unable to submit BLAST request after "
                    f"{max_attempts} attempts: {error}"
                ) from error

            wait_seconds = 5 * (2 ** attempt)

            print(f"Temporary network/SSL error: {error}")
            print(f"Retrying in {wait_seconds} seconds...")

            time.sleep(wait_seconds)

    response_text = response.text

    rid_match = re.search(
        r"RID\s*=\s*(\S+)",
        response_text
    )

    rtoe_match = re.search(
        r"RTOE\s*=\s*(\d+)",
        response_text
    )

    if not rid_match:
        raise RuntimeError(
            "Could not obtain BLAST Request ID. "
            + response_text[:1000]
        )

    rid = rid_match.group(1)

    rtoe = int(rtoe_match.group(1)) if rtoe_match else 60

    print("BLAST submission successful!")
    print("Request ID:", rid)
    print("Estimated execution time:", rtoe, "seconds")

    return rid, rtoe



def check_status(rid):

    parameters = {
        "CMD": "Get",
        "RID": rid,
        "FORMAT_OBJECT": "SearchInfo"
    }

    response = get_with_retry(
        BLAST_URL,
        params=parameters,
        timeout=60
    )

    status_text = response.text

    status_match = re.search(
        r"Status\s*=\s*(\w+)",
        status_text
    )

    hits_match = re.search(
        r"ThereAreHits\s*=\s*(\w+)",
        status_text
    )

    if not status_match:
        raise RuntimeError(
            "Could not determine BLAST search status. "
            + status_text[:1000]
        )

    status = status_match.group(1).upper()

    hits = (
        hits_match.group(1).upper() == "YES"
        if hits_match else None
    )

    return status, hits


def wait_for_blast(rid, rtoe):

    print("\n[3] Monitoring BLAST search...")

    start_time = time.monotonic()

    # Wait before the first status request
    initial_wait = max(rtoe, 10)

    print("Waiting", initial_wait, "seconds...")

    time.sleep(initial_wait)

    while True:

        elapsed = time.monotonic() - start_time

        if elapsed > BLAST_TIMEOUT:
            raise TimeoutError(
                "BLAST search exceeded maximum waiting time."
            )

        status, hits = check_status(rid)

        print("Current status:", status)

        if status == "READY":

            if hits == "no":
                print("BLAST completed, but no hits were found.")

            else:
                print("BLAST search completed successfully.")

            return hits

        elif status == "FAILED":

            raise RuntimeError("NCBI BLAST search failed.")

        elif status == "UNKNOWN":

            raise RuntimeError(
                "BLAST request ID is unknown or expired."
            )

        elif status == "WAITING":

            print("Search is still running.")
            print("Checking again in 60 seconds...")

            time.sleep(60)

        else:

            raise RuntimeError(
                f"Unexpected BLAST status: {status}"
            )



def retrieve_results(rid):

    print("\n[4] Retrieving BLAST results...")

    parameters = {
        "CMD": "Get",
        "RID": rid,
        "FORMAT_TYPE": "CSV",
        "ALIGNMENT_VIEW": "Tabular",
        "HITLIST_SIZE": HITLIST_SIZE
    }

    response = get_with_retry(
        BLAST_URL,
        params=parameters,
        timeout=120
    )

    result_text = response.text

    if not result_text.strip():
        raise RuntimeError("BLAST returned an empty response.")

    if "No hits found" in result_text:
        print("No matching sequences found.")

    elif "Error:" in result_text[:1000]:
        raise RuntimeError(
            "BLAST result retrieval error: " + result_text[:1000]
        )

    output_path = Path(BLAST_OUTPUT)

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    temporary_path = output_path.with_suffix(".tmp")

    with open(temporary_path, "w") as file:
        file.write(result_text)
        file.flush()

    temporary_path.replace(output_path)

    print("BLAST results saved to:", output_path)

    return result_text


def save_metadata(rid, rtoe, hits):

    metadata = {

        "search_date_utc": datetime.now(
            timezone.utc
        ).isoformat(),

        "query_file": OUTPUT_FASTA,

        "program": BLAST_PROGRAM,

        "database": BLAST_DATABASE,

        "evalue_threshold": EXPECT_VALUE,

        "hitlist_size": HITLIST_SIZE,

        "request_id": rid,

        "estimated_execution_time": rtoe,

        "search_status": "READY",

        "hits_found": hits

    }

    output_path = Path(BLAST_METADATA)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w") as file:
        json.dump(metadata, file, indent=4)

    print("Search metadata saved:", output_path)




def main():

    print("=" * 55)
    print("AUTOMATED NCBI BLAST SEARCH")
    print("=" * 55)

    state = PipelineState(GENE_NAME)

    fasta_sequence = read_query()

    blast_state = state.get_blast_request()

    rid = blast_state.get("rid")
    rtoe = blast_state.get("rtoe") or 60
    hits = blast_state.get("hits_found")
    status = blast_state.get("status")

    # Check whether a completed BLAST result already exists
    output_path = Path(BLAST_OUTPUT)

    if (
        state.is_stage_completed("blast")
        and output_path.exists()
        and output_path.stat().st_size > 0
    ):

        print("Existing completed BLAST results found.")
        print("Skipping new BLAST submission.")

        return

    # Resume an existing BLAST request
    if rid and status in ("waiting", "ready"):

        print("\nExisting BLAST request detected.")
        print("Request ID:", rid)
        print("Saved status:", status)

        current_status, current_hits = check_status(rid)

        print("NCBI status:", current_status)

        if current_status == "WAITING":

            print("Resuming existing BLAST request.")

            hits = wait_for_blast(rid, 60)

        elif current_status == "READY":

            print("Existing BLAST request has completed.")

            hits = current_hits

        elif current_status == "FAILED":

            raise RuntimeError(
                "The existing NCBI BLAST request failed. "
                "Inspect the request before submitting another."
            )

        elif current_status == "UNKNOWN":

            raise RuntimeError(
                "The saved BLAST RID is unknown or expired. "
                "Manual verification is required before resubmission."
            )

        else:

            raise RuntimeError(
                f"Unexpected BLAST status: {current_status}"
            )

    else:

        # Submit only when no recoverable request exists
        print("\nNo recoverable BLAST request found.")

        rid, rtoe = submit_blast(fasta_sequence)

        # Persist RID immediately
        state.save_blast_request(rid, rtoe)

        print("BLAST RID saved:", rid)

        hits = wait_for_blast(rid, rtoe)

    # Save completed status
    state.update_blast_status("ready", hits)

    # Retrieve the completed results
    retrieve_results(rid)

    # Save metadata
    save_metadata(rid, rtoe, hits)

    # Mark the stage completed only after retrieval
    state.mark_stage("blast", "completed")

    print("\n" + "=" * 55)
    print("BLAST PIPELINE COMPLETED")
    print("=" * 55)


if __name__ == "__main__":
    main()

