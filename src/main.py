
import argparse
import os
import subprocess
import sys
from pathlib import Path

from pipeline_manager import PipelineState


PROJECT_ROOT = Path(__file__).resolve().parent.parent


def parse_arguments():

    parser = argparse.ArgumentParser(
        description="Automated NCBI Database Search and Annotation Pipeline"
    )

    parser.add_argument(
        "--gene",
        required=True,
        help="Gene name, for example TP53 or BRCA1"
    )

    parser.add_argument(
        "--organism",
        default="Homo sapiens",
        help="Organism name"
    )

    return parser.parse_args()


def run_module(module_name, environment):

    module_path = PROJECT_ROOT / "src" / module_name

    print("\n" + "=" * 60)
    print("RUNNING:", module_name)
    print("=" * 60)

    subprocess.run(
        [sys.executable, str(module_path)],
        cwd=PROJECT_ROOT,
        env=environment,
        check=True
    )

    print("\nCompleted:", module_name)


def output_exists(output_path):

    path = PROJECT_ROOT / output_path

    return (
        path.is_file()
        and path.stat().st_size > 0
    )


def reset_downstream_stages(state, stage_order, current_index):

    for stage in stage_order[current_index:]:

        state.mark_stage(
            stage["key"],
            "pending"
        )


def main():

    os.chdir(PROJECT_ROOT)

    args = parse_arguments()

    gene = args.gene.upper()

    print("=" * 60)
    print("DATABASE SEARCH AND ANNOTATION PIPELINE")
    print("=" * 60)

    print("Gene:", gene)
    print("Organism:", args.organism)

    state = PipelineState(
        gene,
        organism=args.organism
    )

    environment = os.environ.copy()

    environment["GENE_NAME"] = gene
    environment["ORGANISM"] = args.organism

    stage_order = [
        {
            "key": "sequence_retrieval",
            "module": "sequence_retrieval.py",
            "output": f"data/raw/{gene}/query.fasta"
        },
        {
            "key": "blast",
            "module": "blast_search.py",
            "output": f"results/{gene}/blast_hits.csv"
        },
        {
            "key": "result_parser",
            "module": "result_parser.py",
            "output": f"results/{gene}/processed_blast_hits.csv"
        },
        {
            "key": "annotation",
            "module": "annotation.py",
            "output": f"results/{gene}/annotation_table.csv"
        },
        {
            "key": "quality_control",
            "module": "quality_control.py",
            "output": f"results/{gene}/quality_control_report.json"
        }
    ]

    try:

        for index, stage in enumerate(stage_order):

            stage_key = stage["key"]
            module_name = stage["module"]
            expected_output = stage["output"]

            completed = state.is_stage_completed(stage_key)

            valid_output = state.is_stage_output_valid(
                stage_key,
                expected_output
            )

            # Skip only if checkpoint and checksum are valid.
            if completed and valid_output:

                print("\nSkipping verified stage:", stage_key)
                print("Output:", expected_output)

                continue

            if completed and not valid_output:

                print("\nOutput integrity validation failed:", stage_key)
                print("Stage will be executed again.")

            elif not completed and output_exists(expected_output):

                print(
                    "\nExisting output has no valid checkpoint:",
                    expected_output
                )

            # Invalidate current and downstream checkpoints.
            reset_downstream_stages(
                state,
                stage_order,
                index
            )

            print("\nStarting stage:", stage_key)

            run_module(
                module_name,
                environment
            )

            # BLAST updates state inside its own subprocess.
            if stage_key == "blast":

                state = PipelineState(
                    gene,
                    organism=args.organism
                )

                if not state.is_stage_completed("blast"):

                    raise RuntimeError(
                        "BLAST module finished without marking "
                        "the BLAST stage as completed."
                    )

            # Record and verify output for every stage.
            state.record_stage_output(
                stage_key,
                expected_output
            )

        print("\n" + "=" * 60)
        print("PIPELINE COMPLETED SUCCESSFULLY")
        print("=" * 60)

        print("\nFinal outputs:")

        print(
            PROJECT_ROOT
            / "results"
            / gene
            / "annotation_table.csv"
        )

        print(
            PROJECT_ROOT
            / "results"
            / gene
            / "quality_control_report.json"
        )

    except subprocess.CalledProcessError as error:

        print("\nPIPELINE FAILED!")
        print("Module returned an error:", error.returncode)

        sys.exit(error.returncode)

    except Exception as error:

        print("\nPIPELINE FAILED!")
        print("Error:", error)

        sys.exit(1)


if __name__ == "__main__":
    main()

