#!/usr/bin/env python3
"""Run CP07-R fixed-universe or complete-pipeline profile-exchange null."""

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
from boneevo_openonly.cp07.evaluate import PredictionRow, patient_weighted_delta_mae
from boneevo_openonly.cp07.permutation import permute_occurrence_profiles
from boneevo_openonly.cp07r.permutation import sequential_decision
from boneevo_openonly.cp07r.run import load_context, run_all_outer_folds
from boneevo_openonly.cp07r.target_bank import TargetBank


ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config/cp07r_corrective.yaml"
PRIMARY = ROOT / "data/manifests/cp07r_corrected_primary_prediction_manifest.json"
POINT = ROOT / "data/manifests/cp07r_corrective_point_manifest.json"
_CONTEXT: dict[str, Any] = {}


def _read_fixed_keys(path: Path) -> frozenset[tuple[str, str]]:
    with gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="") as handle:
        rows = tuple(csv.DictReader(handle, delimiter="\t", strict=True))
    keys = frozenset((row["patient_id"], row["gene_entrez_id"]) for row in rows)
    if len(keys) != len(rows) or not keys:
        raise ValueError("cp07r_fixed_universe_invalid")
    return keys


def _initialize_worker(mode: str) -> None:
    primary = json.loads(PRIMARY.read_text("utf-8"))
    context, _ = load_context(ROOT, CONFIG)
    bank = TargetBank(
        ROOT / primary["target_bank"]["path"],
        ROOT / primary["target_bank"]["metadata"],
    )
    fixed = (
        _read_fixed_keys(ROOT / primary["outputs"]["fixed_universe"])
        if mode == "fixed_universe"
        else None
    )
    _CONTEXT.update({"context": context, "bank": bank, "fixed": fixed, "mode": mode})


def _replicate(repetition: int) -> tuple[int, float, int, int]:
    context = _CONTEXT["context"]
    permuted = permute_occurrence_profiles(
        context.occurrences,
        context.patients,
        seed=context.seed,
        repetition=repetition,
        stratified=False,
    )
    predictions, _, _, _ = run_all_outer_folds(
        context,
        _CONTEXT["bank"],
        occurrences=permuted,
        fixed_keys=_CONTEXT["fixed"],
        progress_prefix=f"CP07-R null {_CONTEXT['mode']} rep={repetition}",
        collect_audits=False,
    )
    rows = tuple(
        PredictionRow(
            patient_id=row.patient_id,
            gene_entrez_id=row.gene_entrez_id,
            target=row.target,
            prediction_baseline=row.prediction_baseline,
            prediction_extended=row.prediction_extended,
        )
        for row in predictions
    )
    value = patient_weighted_delta_mae(rows)
    if not math.isfinite(value):
        raise ValueError("cp07r_permutation_nonfinite")
    return repetition, value, len(rows), len({row.patient_id for row in rows})


def _read_existing(path: Path, mode: str) -> dict[int, dict[str, object]]:
    if not path.exists():
        return {}
    with gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="") as handle:
        rows = tuple(csv.DictReader(handle, delimiter="\t", strict=True))
    result: dict[int, dict[str, object]] = {}
    for row in rows:
        if row["mode"] != mode:
            raise ValueError("cp07r_permutation_mode_drift")
        repetition = int(row["repetition"])
        result[repetition] = {
            "mode": mode,
            "repetition": repetition,
            "delta_mae": float(row["delta_mae"]),
            "paired_patient_gene_rows": int(row["paired_patient_gene_rows"]),
            "patients": int(row["patients"]),
        }
    return result


def _write(path: Path, rows: dict[int, dict[str, object]]) -> None:
    write_bytes(
        path,
        deterministic_gzip(
            tsv_bytes(
                (rows[index] for index in sorted(rows)),
                ("mode", "repetition", "delta_mae", "paired_patient_gene_rows", "patients"),
            )
        ),
    )


def run(mode: str, workers: int, resume: bool) -> dict[str, object]:
    if mode not in {"fixed_universe", "complete_pipeline"} or workers <= 0:
        raise ValueError("cp07r_permutation_arguments_invalid")
    config = yaml.safe_load(CONFIG.read_text("utf-8"))
    primary = json.loads(PRIMARY.read_text("utf-8"))
    point = json.loads(POINT.read_text("utf-8"))
    if point.get("status") != "CP07R_POINT_BOOTSTRAP_COMPLETE":
        raise ValueError("cp07r_point_manifest_invalid")
    observed = float(point["primary"]["delta_mae"])
    maximum = int(config["evaluation"]["null_maximum_repetitions"])
    futility = int(config["evaluation"]["null_sequential_futility_exceedances"])
    batch_size = int(config["evaluation"]["null_checkpoint_batch"])
    output = ROOT / f"results/tables/cp07r_corrected_permutations_{mode}.tsv.gz"
    if output.exists() and not resume:
        raise ValueError("cp07r_permutation_output_exists_use_resume")
    rows = _read_existing(output, mode) if resume else {}
    fixed_count = int(primary["counts"]["fixed_universe_rows"])

    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(
        max_workers=workers,
        mp_context=context,
        initializer=_initialize_worker,
        initargs=(mode,),
    ) as pool:
        while True:
            exceedances = sum(float(row["delta_mae"]) >= observed for row in rows.values())
            stop, reason = sequential_decision(
                completed=len(rows),
                exceedances=exceedances,
                maximum_repetitions=maximum,
                futility_exceedances=futility,
            )
            if stop:
                break
            pending = [index for index in range(1, maximum + 1) if index not in rows][:batch_size]
            futures = {pool.submit(_replicate, index): index for index in pending}
            for future in as_completed(futures):
                repetition, delta, row_count, patient_count = future.result()
                if patient_count != 65:
                    raise ValueError("cp07r_permutation_patient_coverage_failure")
                if mode == "fixed_universe" and row_count != fixed_count:
                    raise ValueError("cp07r_fixed_universe_denominator_drift")
                rows[repetition] = {
                    "mode": mode,
                    "repetition": repetition,
                    "delta_mae": delta,
                    "paired_patient_gene_rows": row_count,
                    "patients": patient_count,
                }
            _write(output, rows)
            print(
                json.dumps(
                    {
                        "mode": mode,
                        "completed": len(rows),
                        "exceedances": sum(
                            float(row["delta_mae"]) >= observed for row in rows.values()
                        ),
                    },
                    sort_keys=True,
                ),
                flush=True,
            )
    exceedances = sum(float(row["delta_mae"]) >= observed for row in rows.values())
    stop, reason = sequential_decision(
        completed=len(rows),
        exceedances=exceedances,
        maximum_repetitions=maximum,
        futility_exceedances=futility,
    )
    if not stop:
        raise ValueError("cp07r_permutation_incomplete")
    p_at_stop = (1.0 + exceedances) / (1.0 + len(rows))
    conservative_final_lower_bound = (1.0 + exceedances) / (1.0 + maximum)
    manifest = {
        "schema_version": "boneevo.cp07r.permutation-manifest.v1",
        "status": "CP07R_NULL_COMPLETE_UNDER_FROZEN_SEQUENTIAL_RULE",
        "mode": mode,
        "analysis_status": "POST_HOC_INTEGRITY_CORRECTION_NOT_CONFIRMATORY",
        "historical_gate_c": "FAIL_GATE_C_IMMUTABLE",
        "observed_delta_mae": observed,
        "completed_repetitions": len(rows),
        "maximum_repetitions": maximum,
        "exceedances": exceedances,
        "add_one_empirical_p_at_stop": p_at_stop,
        "conservative_add_one_lower_bound_at_10000": conservative_final_lower_bound,
        "stop_reason": reason,
        "paired_row_min": min(int(row["paired_patient_gene_rows"]) for row in rows.values()),
        "paired_row_max": max(int(row["paired_patient_gene_rows"]) for row in rows.values()),
        "output": output.relative_to(ROOT).as_posix(),
        "output_sha256": sha256_file(output),
    }
    manifest_path = ROOT / f"data/manifests/cp07r_corrective_permutation_{mode}.json"
    write_bytes(manifest_path, canonical_json_bytes(manifest))
    print(json.dumps(manifest, sort_keys=True))
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("fixed_universe", "complete_pipeline"), required=True)
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    run(args.mode, args.workers, args.resume)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
