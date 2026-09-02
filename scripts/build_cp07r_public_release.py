#!/usr/bin/env python3
"""Build the deidentified aggregate CP07-R tables for public release."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("source_root", type=Path, help="Private analysis checkout containing results/tables")
    parser.add_argument("--output", type=Path, default=Path("results/corrective"))
    args = parser.parse_args()
    source = args.source_root / "results" / "tables"

    history = read_tsv(source / "cp07r_historical_vs_corrected.tsv")
    history_names = {
        "HISTORICAL_CP07": "Historical analysis",
        "CORRECTED_CP07R": "Corrected analysis",
    }
    history_rows = [
        {
            "analysis": history_names[row["analysis"]],
            "baseline_mae": row["baseline_mae"],
            "extended_mae": row["extended_mae"],
            "baseline_minus_extended_mae": row["delta_mae"],
            "relative_error_reduction": row["relative_improvement"],
            "bootstrap_95_ci_lower": row["bootstrap_ci_lower"],
            "bootstrap_95_ci_upper": row["bootstrap_ci_upper"],
            "historical_patient_label_tail_fraction": (
                row["complete_pipeline_null"] if row["analysis"] == "HISTORICAL_CP07" else ""
            ),
            "fixed_universe_tail_fraction": (
                row["fixed_universe_null"] if row["analysis"] == "CORRECTED_CP07R" else ""
            ),
            "complete_pipeline_tail_fraction": (
                row["complete_pipeline_null"] if row["analysis"] == "CORRECTED_CP07R" else ""
            ),
        }
        for row in history
    ]
    write_tsv(
        args.output / "historical_and_corrected_summary.tsv",
        list(history_rows[0]),
        history_rows,
    )

    sensitivity = read_tsv(source / "cp07r_corrected_sensitivity_summary.tsv")
    sensitivity_names = {
        "WITHOUT_PATIENT_GENE_VARIANT_COUNT_CONTROL": "Without patient-gene variant-count control",
        "WITHOUT_DIRECT_CNA_REENTRY": "Without direct copy-number feature",
        "REMOVE_TP53_RB1": "Excluding TP53 and RB1",
        "FORWARD_ONLY_EVO2": "Forward orientation only",
        "REVERSE_COMPLEMENT_ONLY_EVO2": "Reverse-complement orientation only",
        "STRAND_CONCORDANT_ONLY": "Strand-concordant variants only",
    }
    sensitivity_rows = [
        {
            "analysis": sensitivity_names[row["mode"]],
            "patients": row["patients"],
            "patient_gene_records": row["paired_patient_gene_rows"],
            "baseline_mae": row["baseline_mae"],
            "extended_mae": row["extended_mae"],
            "baseline_minus_extended_mae": row["delta_mae"],
            "patients_with_lower_error": row["patients_positive"],
            "patients_with_higher_or_unchanged_error": row["patients_negative_or_zero"],
        }
        for row in sensitivity
    ]
    write_tsv(
        args.output / "corrected_sensitivity_summary.tsv",
        list(sensitivity_rows[0]),
        sensitivity_rows,
    )

    permutation = read_tsv(source / "cp07r_corrected_permutation_summary.tsv")
    permutation_names = {
        "fixed_universe": "Fixed evaluation universe",
        "complete_pipeline": "Complete analysis pipeline",
    }
    permutation_rows = [
        {
            "analysis": permutation_names[row["mode"]],
            "completed_permutations": row["completed_repetitions"],
            "maximum_permutations": row["maximum_repetitions"],
            "exceedances": row["exceedances"],
            "add_one_one_sided_tail_fraction": row["add_one_empirical_p_at_stop"],
            "paired_record_minimum": row["paired_row_min"],
            "paired_record_maximum": row["paired_row_max"],
        }
        for row in permutation
    ]
    write_tsv(
        args.output / "corrected_permutation_summary.tsv",
        list(permutation_rows[0]),
        permutation_rows,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
