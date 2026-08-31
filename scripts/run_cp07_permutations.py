#!/usr/bin/env python3
"""Run frozen complete-pipeline CP07 patient-label permutations."""

from __future__ import annotations

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import json
import math
import multiprocessing
import os
from pathlib import Path
from typing import Any

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")

import yaml

from boneevo_openonly.cp06 import canonical_json_bytes, deterministic_gzip, sha256_file, tsv_bytes, write_bytes
from boneevo_openonly.cp07.evaluate import PredictionRow, empirical_p, patient_weighted_delta_mae
from boneevo_openonly.cp07.features import Occurrence, read_occurrences
from boneevo_openonly.cp07.io import MolecularData, load_molecular_data
from boneevo_openonly.cp07.permutation import permute_occurrence_profiles
from boneevo_openonly.cp07.pipeline import run_outer_fold


_CONTEXT: dict[str, Any] = {}


def _initialize_worker(root_text: str, config_text: str) -> None:
    root = Path(root_text)
    config = yaml.safe_load(Path(config_text).read_text("utf-8"))
    start_gate = json.loads((root / "reports/checkpoints/CP07_start/start_gate.json").read_text("utf-8"))
    sources = config["source_files"]
    occurrence_path = root / start_gate["outputs"]["variant_occurrences"]
    occurrences = read_occurrences(occurrence_path)
    molecular = load_molecular_data(
        root / sources["rna_tpm"],
        root / sources["gene_level_cna"],
        root / sources["clinical_sample"],
    )
    occurrence_patients = {row.patient_id for row in occurrences}
    patients = tuple(sorted(occurrence_patients & molecular.rna_patients & molecular.cna_patients))
    _CONTEXT.update(
        {
            "occurrences": occurrences,
            "molecular": molecular,
            "patients": patients,
            "penalties": tuple(float(value) for value in config["model"]["penalties"]),
            "seed": int(config["analysis_seed"]),
            "inner_folds": int(config["model"]["inner_folds"]),
            "min_training_n": int(config["target"]["min_complete_training_patients"]),
        }
    )


def _replicate(payload: tuple[int, bool]) -> tuple[int, float, int, int]:
    repetition, stratified = payload
    occurrences: tuple[Occurrence, ...] = _CONTEXT["occurrences"]
    molecular: MolecularData = _CONTEXT["molecular"]
    patients: tuple[str, ...] = _CONTEXT["patients"]
    permuted = permute_occurrence_profiles(
        occurrences,
        patients,
        seed=_CONTEXT["seed"],
        repetition=repetition,
        stratified=stratified,
    )
    rows: list[PredictionRow] = []
    for held_out in patients:
        predictions, audit = run_outer_fold(
            permuted,
            molecular,
            patients,
            held_out_patient=held_out,
            penalties=_CONTEXT["penalties"],
            seed=_CONTEXT["seed"],
            inner_folds=_CONTEXT["inner_folds"],
            min_training_n=_CONTEXT["min_training_n"],
        )
        if audit.patient_overlap_count != 0:
            raise ValueError("permutation_patient_overlap")
        rows.extend(
            PredictionRow(
                patient_id=row.patient_id,
                gene_entrez_id=row.gene_entrez_id,
                target=row.target,
                prediction_baseline=row.prediction_baseline,
                prediction_extended=row.prediction_extended,
            )
            for row in predictions
        )
    patient_count = len({row.patient_id for row in rows})
    if patient_count != len(patients):
        raise ValueError("permutation_patient_coverage_failure")
    value = patient_weighted_delta_mae(tuple(rows))
    if not math.isfinite(value):
        raise ValueError("permutation_nonfinite")
    return repetition, value, len(rows), patient_count


def _read_existing(path: Path, mode: str) -> dict[int, dict[str, object]]:
    if not path.exists():
        return {}
    result: dict[int, dict[str, object]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", strict=True):
            if row["mode"] != mode:
                raise ValueError("permutation_checkpoint_mode_mismatch")
            repetition = int(row["repetition"])
            result[repetition] = {
                "mode": mode,
                "repetition": repetition,
                "delta_mae": float(row["delta_mae"]),
                "paired_patient_gene_rows": int(row["paired_patient_gene_rows"]),
                "patients": int(row["patients"]),
            }
    return result


def _write_checkpoint(path: Path, rows: dict[int, dict[str, object]]) -> None:
    write_bytes(
        path,
        deterministic_gzip(
            tsv_bytes(
                (rows[index] for index in sorted(rows)),
                ("mode", "repetition", "delta_mae", "paired_patient_gene_rows", "patients"),
            )
        ),
    )


def run(
    root: Path,
    config_path: Path,
    *,
    mode: str,
    repetitions: int,
    workers: int,
    resume: bool,
) -> dict[str, object]:
    root = root.resolve()
    config_path = config_path.resolve()
    if mode not in {"ordinary", "burden_stratified"} or repetitions <= 0 or workers <= 0:
        raise ValueError("permutation_run_arguments_invalid")
    config = yaml.safe_load(config_path.read_text("utf-8"))
    expected = int(config["evaluation"][f"{mode}_permutation_repetitions"])
    if repetitions > expected:
        raise ValueError("permutation_repetitions_exceed_freeze")
    suffix = "" if mode == "ordinary" else "_burden_stratified"
    output_path = root / f"results/tables/cp07_patient_permutations{suffix}.tsv.gz"
    rows = _read_existing(output_path, mode) if resume else {}
    if output_path.exists() and not resume:
        raise ValueError("permutation_output_exists_use_resume")
    pending = [index for index in range(1, repetitions + 1) if index not in rows]
    print(
        json.dumps(
            {
                "status": "CP07_PERMUTATIONS_START",
                "mode": mode,
                "requested": repetitions,
                "already_complete": len(rows),
                "pending": len(pending),
                "workers": workers,
            },
            sort_keys=True,
        ),
        flush=True,
    )
    if pending:
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(
            max_workers=workers,
            mp_context=context,
            initializer=_initialize_worker,
            initargs=(str(root), str(config_path)),
        ) as pool:
            futures = {pool.submit(_replicate, (index, mode == "burden_stratified")): index for index in pending}
            for future in as_completed(futures):
                repetition, delta, row_count, patient_count = future.result()
                rows[repetition] = {
                    "mode": mode,
                    "repetition": repetition,
                    "delta_mae": delta,
                    "paired_patient_gene_rows": row_count,
                    "patients": patient_count,
                }
                _write_checkpoint(output_path, rows)
                print(
                    f"CP07 {mode} permutation {len(rows)}/{repetitions}: replicate={repetition}",
                    flush=True,
                )
    if len(rows) != repetitions:
        raise ValueError("permutation_run_incomplete")
    point_manifest = json.loads((root / "reports/checkpoints/CP07/point_bootstrap_manifest.json").read_text("utf-8"))
    observed = float(point_manifest["primary"]["delta_mae"])
    null_values = tuple(float(rows[index]["delta_mae"]) for index in sorted(rows))
    p_value = empirical_p(observed, null_values)
    gate_evaluable = repetitions == expected
    result: dict[str, object] = {
        "schema_version": "boneevo.cp07.permutation-manifest.v1",
        "status": "CP07_PERMUTATIONS_COMPLETE" if gate_evaluable else "CP07_PERMUTATION_SMOKE_COMPLETE",
        "mode": mode,
        "analysis_seed": int(config["analysis_seed"]),
        "repetitions": repetitions,
        "observed_delta_mae": observed,
        "null_exceedances": sum(value >= observed for value in null_values),
        "add_one_one_sided_empirical_p": p_value if gate_evaluable else None,
        "permutation_gate_evaluable": gate_evaluable,
        "permutation_gate_pass": (p_value <= 0.05) if gate_evaluable else None,
        "output": output_path.relative_to(root).as_posix(),
        "output_sha256": sha256_file(output_path),
    }
    manifest_path = root / f"reports/checkpoints/CP07/permutation_manifest{suffix}.json"
    write_bytes(manifest_path, canonical_json_bytes(result))
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config/cp07.yaml"))
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--mode", choices=("ordinary", "burden_stratified"), required=True)
    parser.add_argument("--repetitions", type=int, required=True)
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    try:
        run(
            args.root,
            args.config,
            mode=args.mode,
            repetitions=args.repetitions,
            workers=args.workers,
            resume=args.resume,
        )
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"status": "FAIL_CP07_PERMUTATIONS", "reason": str(exc)}, sort_keys=True))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
