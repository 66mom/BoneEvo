#!/usr/bin/env python3
"""Evaluate frozen CP07 outer predictions through point estimate and bootstrap only."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from boneevo_openonly.cp06 import canonical_json_bytes, deterministic_gzip, sha256_file, tsv_bytes, write_bytes
from boneevo_openonly.cp07.evaluate import (
    bootstrap_patient_delta_mae,
    gene_influence,
    patient_delta_mae,
    patient_influence,
    patient_weighted_delta_mae,
    patient_weighted_mae_pair,
    percentile_interval,
    read_predictions,
)


def evaluate(root: Path, config_path: Path) -> dict[str, object]:
    root = root.resolve()
    config = yaml.safe_load(config_path.resolve().read_text("utf-8"))
    if not isinstance(config, dict):
        raise ValueError("cp07_config_invalid")
    model = config["model"]
    if not isinstance(model, dict):
        raise ValueError("cp07_model_config_invalid")
    seed = int(config["analysis_seed"])
    repetitions = int(model["bootstrap_repetitions"])
    prediction_path = root / "results/tables/cp07_outer_predictions.tsv.gz"
    prediction_manifest_path = root / "reports/checkpoints/CP07/primary_prediction_manifest.json"
    prediction_manifest = json.loads(prediction_manifest_path.read_text("utf-8"))
    if (
        prediction_manifest.get("status") != "CP07_PRIMARY_PREDICTIONS_COMPLETE"
        or sha256_file(prediction_path)
        != prediction_manifest.get("outputs", {}).get("outer_predictions_sha256")
    ):
        raise ValueError("cp07_prediction_manifest_invalid")
    rows = read_predictions(prediction_path)
    observed = patient_weighted_delta_mae(rows)
    baseline_mae, extended_mae = patient_weighted_mae_pair(rows)
    bootstrap = bootstrap_patient_delta_mae(rows, repetitions=repetitions, seed=seed)
    ci_lower, ci_upper = percentile_interval(bootstrap)
    patient_deltas = patient_delta_mae(rows)
    patient_loo = patient_influence(rows)
    gene_loo = gene_influence(rows)

    metrics_path = root / "results/tables/cp07_primary_metrics.tsv"
    bootstrap_path = root / "results/tables/cp07_patient_bootstrap.tsv.gz"
    patient_path = root / "results/tables/cp07_patient_influence.tsv"
    gene_path = root / "results/tables/cp07_gene_influence.tsv.gz"
    write_bytes(
        metrics_path,
        tsv_bytes(
            [
                {
                    "analysis": "primary_patient_weighted_delta_mae",
                    "analysis_patients": len(patient_deltas),
                    "paired_patient_gene_rows": len(rows),
                    "baseline_mae": baseline_mae,
                    "extended_mae": extended_mae,
                    "delta_mae": observed,
                    "bootstrap_repetitions": repetitions,
                    "bootstrap_ci_lower": ci_lower,
                    "bootstrap_ci_upper": ci_upper,
                    "bootstrap_lower_gt_zero": str(ci_lower > 0.0).lower(),
                    "permutation_status": "PENDING",
                    "gate_c_status": "PENDING_PERMUTATION_AND_ROBUSTNESS",
                }
            ],
            (
                "analysis",
                "analysis_patients",
                "paired_patient_gene_rows",
                "baseline_mae",
                "extended_mae",
                "delta_mae",
                "bootstrap_repetitions",
                "bootstrap_ci_lower",
                "bootstrap_ci_upper",
                "bootstrap_lower_gt_zero",
                "permutation_status",
                "gate_c_status",
            ),
        ),
    )
    write_bytes(
        bootstrap_path,
        deterministic_gzip(
            tsv_bytes(
                ({"replicate": index, "delta_mae": value} for index, value in enumerate(bootstrap, 1)),
                ("replicate", "delta_mae"),
            )
        ),
    )
    write_bytes(
        patient_path,
        tsv_bytes(
            (
                {
                    "patient_id": patient,
                    "patient_delta_mae": patient_deltas[patient],
                    "delta_mae_without_patient": patient_loo[patient],
                }
                for patient in sorted(patient_deltas)
            ),
            ("patient_id", "patient_delta_mae", "delta_mae_without_patient"),
        ),
    )
    write_bytes(
        gene_path,
        deterministic_gzip(
            tsv_bytes(
                (
                    {"gene_entrez_id": gene, "delta_mae_without_gene": gene_loo[gene]}
                    for gene in sorted(gene_loo, key=lambda value: (not value.isdigit(), value))
                ),
                ("gene_entrez_id", "delta_mae_without_gene"),
            )
        ),
    )
    result: dict[str, object] = {
        "schema_version": "boneevo.cp07.point-bootstrap-manifest.v1",
        "status": "CP07_POINT_BOOTSTRAP_COMPLETE",
        "gate_c_status": "PENDING_PERMUTATION_AND_ROBUSTNESS",
        "analysis_seed": seed,
        "counts": {
            "analysis_patients": len(patient_deltas),
            "paired_patient_gene_predictions": len(rows),
            "bootstrap_repetitions": repetitions,
            "patient_influence_rows": len(patient_loo),
            "gene_influence_rows": len(gene_loo),
        },
        "primary": {
            "baseline_patient_weighted_mae": baseline_mae,
            "extended_patient_weighted_mae": extended_mae,
            "delta_mae": observed,
            "bootstrap_ci_lower": ci_lower,
            "bootstrap_ci_upper": ci_upper,
            "bootstrap_lower_gt_zero": ci_lower > 0.0,
        },
        "outputs": {},
    }
    for label, path in {
        "primary_metrics": metrics_path,
        "patient_bootstrap": bootstrap_path,
        "patient_influence": patient_path,
        "gene_influence": gene_path,
    }.items():
        result["outputs"][label] = path.relative_to(root).as_posix()  # type: ignore[index]
        result["outputs"][f"{label}_sha256"] = sha256_file(path)  # type: ignore[index]
    manifest_path = root / "reports/checkpoints/CP07/point_bootstrap_manifest.json"
    write_bytes(manifest_path, canonical_json_bytes(result))
    print(json.dumps(result, sort_keys=True))
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config/cp07.yaml"))
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    try:
        evaluate(args.root, args.config)
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"status": "FAIL_CP07_POINT_BOOTSTRAP", "reason": str(exc)}, sort_keys=True))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
