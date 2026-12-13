
import hashlib
import json
import os
from pathlib import Path
from datetime import datetime, timezone


class PipelineState:

    STAGES = [
        "sequence_retrieval",
        "blast",
        "result_parser",
        "annotation",
        "quality_control"
    ]

    def __init__(self, gene, organism=None):

        self.gene = gene.upper()

        import config

        self.organism = organism or config.ORGANISM

        self.state_dir = Path("state") / self.gene
        self.state_dir.mkdir(parents=True, exist_ok=True)

        self.state_file = self.state_dir / "pipeline_state.json"

        self.configuration = self.build_configuration(config)

        self.fingerprint = self.create_fingerprint(
            self.configuration
        )

        self.data = self.load_state()

        self.validate_configuration()

    def build_configuration(self, config):

        return {
            "pipeline_version": 3,
            "gene": self.gene,
            "organism": self.organism,
            "database": config.DATABASE,
            "max_records": config.MAX_RECORDS,
            "sequence_type": "mRNA",
            "sequence_source": "RefSeq",
            "selection_policy": "first_matching_NM_accession",
            "blast_program": config.BLAST_PROGRAM,
            "blast_database": config.BLAST_DATABASE,
            "expect_value": config.EXPECT_VALUE,
            "hitlist_size": config.HITLIST_SIZE
        }

    @staticmethod
    def create_fingerprint(configuration):

        configuration_text = json.dumps(
            configuration,
            sort_keys=True
        )

        return hashlib.sha256(
            configuration_text.encode("utf-8")
        ).hexdigest()

    @staticmethod
    def timestamp():

        return datetime.now(
            timezone.utc
        ).isoformat()

    def new_state(self):

        return {
            "gene": self.gene,
            "organism": self.organism,
            "created_at": self.timestamp(),
            "updated_at": self.timestamp(),

            "configuration": self.configuration,
            "fingerprint": self.fingerprint,

            "stages": {
                stage: "pending"
                for stage in self.STAGES
            },

            "outputs": {},

            "blast": {
                "rid": None,
                "rtoe": None,
                "hits_found": None,
                "status": "not_submitted"
            }
        }

    def load_state(self):

        if self.state_file.exists():

            with open(self.state_file, "r") as file:
                data = json.load(file)

            if data.get("gene") == self.gene:

                print("Existing pipeline state loaded.")

                # Support older checkpoint files.
                data.setdefault("outputs", {})

                return data

        return self.new_state()

    def validate_configuration(self):

        previous_fingerprint = self.data.get("fingerprint")

        if previous_fingerprint != self.fingerprint:

            print("\nConfiguration change detected.")
            print("Invalidating previous pipeline checkpoints.")

            self.data = self.new_state()

            self.save()

            print("New configuration fingerprint saved.")

    def save(self):

        self.data["updated_at"] = self.timestamp()

        temporary_file = self.state_file.with_suffix(".tmp")

        with open(temporary_file, "w") as file:

            json.dump(
                self.data,
                file,
                indent=4
            )

            file.flush()
            os.fsync(file.fileno())

        os.replace(
            temporary_file,
            self.state_file
        )

    @staticmethod
    def calculate_file_hash(file_path):

        sha256 = hashlib.sha256()

        with open(file_path, "rb") as file:

            for chunk in iter(
                lambda: file.read(1024 * 1024),
                b""
            ):
                sha256.update(chunk)

        return sha256.hexdigest()

    def record_stage_output(self, stage, output_path):

        if stage not in self.STAGES:
            raise ValueError(f"Unknown pipeline stage: {stage}")

        path = Path(output_path)

        if not path.is_file():
            raise FileNotFoundError(
                f"Output file not found: {path}"
            )

        if path.stat().st_size == 0:
            raise ValueError(
                f"Output file is empty: {path}"
            )

        self.data["outputs"][stage] = {
            "path": str(path),
            "size_bytes": path.stat().st_size,
            "sha256": self.calculate_file_hash(path),
            "recorded_at": self.timestamp()
        }

        self.data["stages"][stage] = "completed"

        self.save()

        print(f"Output integrity recorded: {path}")

    def is_stage_output_valid(self, stage, output_path):

        if stage not in self.STAGES:
            raise ValueError(f"Unknown pipeline stage: {stage}")

        if not self.is_stage_completed(stage):
            return False

        record = self.data.get("outputs", {}).get(stage)

        if not record:
            print(f"No output checksum recorded for: {stage}")
            return False

        path = Path(output_path)

        if not path.is_file() or path.stat().st_size == 0:
            print(f"Missing or empty output for: {stage}")
            return False

        if record.get("path") != str(path):
            print(f"Output path mismatch for: {stage}")
            return False

        if record.get("size_bytes") != path.stat().st_size:
            print(f"Output size mismatch for: {stage}")
            return False

        current_hash = self.calculate_file_hash(path)

        if record.get("sha256") != current_hash:
            print(f"Output checksum mismatch for: {stage}")
            return False

        return True

    def mark_stage(self, stage, status):

        if stage not in self.data["stages"]:
            raise ValueError(
                f"Unknown pipeline stage: {stage}"
            )

        if status not in ["pending", "completed", "failed"]:
            raise ValueError(
                f"Invalid stage status: {status}"
            )

        self.data["stages"][stage] = status

        if status != "completed":
            self.data.get("outputs", {}).pop(stage, None)

        self.save()

    def save_blast_request(self, rid, rtoe):

        self.data["blast"]["rid"] = rid
        self.data["blast"]["rtoe"] = rtoe
        self.data["blast"]["status"] = "waiting"

        self.save()

    def update_blast_status(self, status, hits=None):

        self.data["blast"]["status"] = status

        if hits is not None:
            self.data["blast"]["hits_found"] = hits

        self.save()

    def get_blast_request(self):

        return self.data["blast"]

    def is_stage_completed(self, stage):

        return self.data["stages"].get(stage) == "completed"

