"""Read the successful draws exported alongside Synthea's baseline observations."""
from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

FILENAME = "breast_cancer_gene_selection.csv"
FIELDS = ("gene_selection_source", "treatment_group", "association", "draw_number")


@dataclass(frozen=True)
class Selection:
    gene_selection_source: str
    treatment_group: str = ""
    association: str = ""
    draw_number: str = ""
    # Derived after joining all visits. Never read this from the baseline export.
    release_reason: str = ""

    @property
    def general(self) -> bool:
        return self.gene_selection_source == "general"

    @property
    def released(self) -> bool:
        return bool(self.release_reason)


@lru_cache(maxsize=1)
def draw_pools() -> dict[Selection, set[str]]:
    """Validate possible assignments against the module, without replaying its decisions."""
    module = (Path(__file__).resolve().parents[2] / "src/main/resources/modules"
              / "breast_cancer/tumor_driver_assignment.json")
    states = json.loads(module.read_text(encoding="utf-8"))["states"]
    pools = {}
    for state in states.values():
        if state.get("attribute") != "current_driver_draw":
            continue
        tag = state["value"]
        route = (Selection("general") if tag == "general"
                 else Selection("treatment_related", *tag.split(":")))
        pools[route] = {
            # Each distribution targets Check_GENE or Check_GENE_<draw>.
            choice["transition"].split("_")[1]
            for choice in state["distributed_transition"]
        }
    return pools


def load_selections(path: Path, baselines: dict[tuple[str, str], str]) -> dict[tuple[str, str], Selection]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing {path}. Export the gene selections and observations "
                                "together with the updated Synthea module.")
    result = {}
    used_draws = set()
    outcomes = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = {"patient_id", "gene", "baseline_date", *FIELDS}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for row in reader:
            where = f"{path}:{reader.line_num}"
            if None in row or any(row[k] is None for k in required):
                raise ValueError(f"{where}: malformed selection row")
            patient, gene = row["patient_id"].strip(), row["gene"].strip()
            key = (patient, gene)
            if key in result:
                raise ValueError(f"{where}: duplicate gene selection for {key}")
            if not patient or not gene or baselines.get(key) != row["baseline_date"].strip():
                raise ValueError(f"{where}: selection does not match the baseline for {key}")
            selection = Selection(*(row[k].strip() for k in FIELDS))
            if gene not in draw_pools().get(selection, set()):
                raise ValueError(f"{where}: invalid selection for {key}: {selection}")
            if not selection.general:
                if (patient, selection) in used_draws:
                    raise ValueError(f"{where}: repeated treatment draw for {patient}: {selection}")
                used_draws.add((patient, selection))
                if outcomes.setdefault(patient, selection.association) != selection.association:
                    raise ValueError(f"{where}: inconsistent outcome branches for {patient}")
            result[key] = selection
    missing = baselines.keys() - result.keys()
    if missing:
        raise ValueError(f"{path}: {len(missing)} missing baseline selections, e.g. {min(missing)}")
    return result
