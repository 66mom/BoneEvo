#!/usr/bin/env python3
"""Build the CP07 confirmed-failure benchmark/resource release package."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys
from typing import Callable, Iterable, Mapping, Sequence, TextIO

from boneevo_openonly.cp06 import canonical_json_bytes, sha256_file, tsv_bytes, write_bytes
from boneevo_openonly.cp07.evaluate import read_predictions
from boneevo_openonly.cp07.resource_pivot import (
    GATE_BOUNDARY_LABEL,
    POST_GATE_LABEL,
    PIVOT_STATUS,
    ResourcePivotError,
    patient_error_changes,
    pooled_error_change,
    quantile_summary,
    require_failed_gate,
)


CLOSEOUT = Path("reports/checkpoints/CP07_gate_c_closeout")
FIGURE_ROOT = Path("results/figures/cp07_resource_pivot")
SOURCE_ROOT = FIGURE_ROOT / "source_data"
FIGURE_STEMS = tuple(f"figure_{index}" for index in range(1, 7))


def _read_json(path: Path) -> dict[str, object]:
    value = json.loads(path.read_text("utf-8"))
    if not isinstance(value, dict):
        raise ResourcePivotError(f"json_object_required:{path}")
    return value


def _open_tsv(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="")
    return path.open("r", encoding="utf-8", errors="strict", newline="")


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with _open_tsv(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t", strict=True))


def _write_tsv(path: Path, rows: Iterable[Mapping[str, object]], header: Sequence[str]) -> None:
    write_bytes(path, tsv_bytes(rows, header))


def _copy_tsv_columns(
    source: Path,
    destination: Path,
    columns: Sequence[str],
    *,
    predicate: Callable[[Mapping[str, str]], bool] | None = None,
) -> int:
    rows = _read_tsv(source)
    if predicate is not None:
        rows = [row for row in rows if predicate(row)]
    _write_tsv(destination, rows, columns)
    return len(rows)


def _git_head(root: Path) -> str:
    return subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=root,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()


def _effect_outputs(root: Path) -> dict[str, object]:
    predictions = read_predictions(root / "results/tables/cp07_outer_predictions.tsv.gz")
    summary = pooled_error_change(predictions)
    changes = patient_error_changes(predictions)
    frozen_rows = _read_tsv(root / "results/tables/cp07_primary_metrics.tsv")
    if len(frozen_rows) != 1:
        raise ResourcePivotError("exactly_one_frozen_primary_metric_row_required")
    frozen = frozen_rows[0]
    frozen_values = {
        "baseline_mae": float(frozen["baseline_mae"]),
        "extended_mae": float(frozen["extended_mae"]),
        "delta_mae": float(frozen["delta_mae"]),
    }
    for key, frozen_value in frozen_values.items():
        if not math.isclose(float(summary[key]), frozen_value, rel_tol=0.0, abs_tol=1e-12):
            raise ResourcePivotError(f"frozen_primary_metric_mismatch:{key}")
    summary.update(frozen_values)
    summary["relative_improvement"] = (
        frozen_values["delta_mae"] / frozen_values["baseline_mae"]
    )
    delta_distribution = quantile_summary([row.delta_mae for row in changes])
    summary.update(
        {
            "patient_delta_minimum": delta_distribution["minimum"],
            "patient_delta_q1": delta_distribution["q1"],
            "patient_delta_median": delta_distribution["median"],
            "patient_delta_q3": delta_distribution["q3"],
            "patient_delta_maximum": delta_distribution["maximum"],
            "patient_delta_iqr": (
                float(delta_distribution["q3"]) - float(delta_distribution["q1"])
            ),
            "patients_improved_fraction": (
                int(summary["patients_improved"]) / int(summary["patients"])
            ),
        }
    )
    effect_path = root / "results/tables/cp07_effect_magnitude.tsv"
    patient_path = root / "results/tables/cp07_patient_error_changes.tsv"
    _write_tsv(
        effect_path,
        (
            {
                "analysis": "frozen_primary_patient_weighted_mae",
                **summary,
                "relative_improvement_percent": float(summary["relative_improvement"]) * 100.0,
                "analysis_status": "FROZEN_PRIMARY_RESULT",
                "gate_c_status": "FAIL_GATE_C",
                "interpretation": "BENCHMARK_RESOURCE_ONLY",
            },
        ),
        (
            "analysis", "patients", "paired_patient_gene_rows", "baseline_mae",
            "extended_mae", "delta_mae", "relative_improvement",
            "relative_improvement_percent", "patient_delta_minimum", "patient_delta_q1",
            "patient_delta_median", "patient_delta_q3", "patient_delta_maximum",
            "patient_delta_iqr", "patients_improved", "patients_worsened",
            "patients_tied", "patients_improved_fraction", "analysis_status",
            "gate_c_status", "interpretation",
        ),
    )
    _write_tsv(
        patient_path,
        (
            {
                "patient_id": row.patient_id,
                "paired_gene_rows": row.paired_gene_rows,
                "baseline_mae": row.baseline_mae,
                "extended_mae": row.extended_mae,
                "delta_mae": row.delta_mae,
                "relative_improvement": row.relative_improvement,
                "analysis_status": "FROZEN_PRIMARY_RESULT",
                "gate_c_status": "FAIL_GATE_C",
            }
            for row in changes
        ),
        (
            "patient_id", "paired_gene_rows", "baseline_mae", "extended_mae", "delta_mae",
            "relative_improvement", "analysis_status", "gate_c_status",
        ),
    )
    interpretation = [
        "# CP07 effect-magnitude interpretation",
        "",
        "The frozen extended model reduced patient-weighted MAE by "
        f"`{summary['delta_mae']}` from a baseline MAE of "
        f"`{summary['baseline_mae']}`. This is a relative improvement of "
        f"`{float(summary['relative_improvement']) * 100.0:.6f}%`.",
        "",
        f"At the patient level, `{summary['patients_improved']}` of `{summary['patients']}` patients improved "
        f"(`{float(summary['patients_improved_fraction']) * 100.0:.2f}%`), "
        f"`{summary['patients_worsened']}` worsened, and `{summary['patients_tied']}` tied. "
        f"Patient delta MAE had median `{summary['patient_delta_median']}`, IQR "
        f"`[{summary['patient_delta_q1']}, {summary['patient_delta_q3']}]`, and range "
        f"`[{summary['patient_delta_minimum']}, {summary['patient_delta_maximum']}]`.",
        "",
        "The per-patient baseline and extended errors are released as the residual diagnostic. "
        "A probability-calibration curve is not applicable to this continuous MAE endpoint.",
        "",
        "The positive 95% patient-bootstrap interval does not override the ordinary frozen "
        "permutation p value above 0.05 or the failed direction-stability requirements.",
        "",
        "The effect is therefore reported as small, detectable under the paired bootstrap, but not confirmatory under the full prespecified Gate C. It supports a benchmark/resource interpretation only.",
        "",
    ]
    write_bytes(
        root / CLOSEOUT / "effect_magnitude_interpretation.md",
        "\n".join(interpretation).encode("utf-8"),
    )
    return summary


def _closeout_registries(root: Path, acceptance: Mapping[str, object]) -> dict[str, object]:
    metrics = _read_tsv(root / "results/tables/cp07_primary_metrics.tsv")
    if len(metrics) != 1:
        raise ResourcePivotError("primary_metrics_row_count_invalid")
    metric = metrics[0]
    bootstrap = [
        float(row["delta_mae"])
        for row in _read_tsv(root / "results/tables/cp07_patient_bootstrap.tsv.gz")
    ]
    ordinary_manifest = _read_json(root / "reports/checkpoints/CP07/permutation_manifest.json")
    burden_manifest = _read_json(root / "reports/checkpoints/CP07/permutation_manifest_burden_stratified.json")
    robustness = _read_tsv(root / "results/tables/cp07_robustness.tsv")
    failures = acceptance.get("gate_c_failures")
    if not isinstance(failures, list):
        raise ResourcePivotError("gate_failure_list_invalid")

    primary_rows = (
        {
            "decision": "CONFIRM_FAIL_GATE_C",
            "status": PIVOT_STATUS,
            "gate_c_status": "FAIL_GATE_C",
            "analysis_patients": metric["analysis_patients"],
            "paired_patient_gene_rows": metric["paired_patient_gene_rows"],
            "baseline_mae": metric["baseline_mae"],
            "extended_mae": metric["extended_mae"],
            "delta_mae": metric["delta_mae"],
            "bootstrap_ci_lower": metric["bootstrap_ci_lower"],
            "bootstrap_ci_upper": metric["bootstrap_ci_upper"],
            "ordinary_permutation_p": metric["ordinary_permutation_p"],
            "burden_stratified_permutation_p": metric["burden_stratified_permutation_p"],
            "candidate_lock_authorized": "false",
        },
    )
    _write_tsv(
        root / CLOSEOUT / "primary_result_summary.tsv",
        primary_rows,
        tuple(primary_rows[0].keys()),
    )
    permutation_rows = (
        {
            "mode": "ordinary",
            "repetitions": ordinary_manifest["repetitions"],
            "add_one_one_sided_empirical_p": ordinary_manifest["add_one_one_sided_empirical_p"],
            "threshold": 0.05,
            "threshold_pass": str(float(ordinary_manifest["add_one_one_sided_empirical_p"]) <= 0.05).lower(),
            "confirmatory_role": "PRIMARY_FROZEN_PERMUTATION",
        },
        {
            "mode": "burden_stratified",
            "repetitions": burden_manifest["repetitions"],
            "add_one_one_sided_empirical_p": burden_manifest["add_one_one_sided_empirical_p"],
            "threshold": 0.05,
            "threshold_pass": str(float(burden_manifest["add_one_one_sided_empirical_p"]) <= 0.05).lower(),
            "confirmatory_role": "SENSITIVITY_ONLY_NOT_A_SUBSTITUTE",
        },
    )
    _write_tsv(
        root / CLOSEOUT / "permutation_summary.tsv",
        permutation_rows,
        tuple(permutation_rows[0].keys()),
    )
    boot = quantile_summary(bootstrap)
    boot_row = {
        "repetitions": len(bootstrap),
        **boot,
        "confidence_interval_lower": metric["bootstrap_ci_lower"],
        "confidence_interval_upper": metric["bootstrap_ci_upper"],
        "interval_lower_gt_zero": metric["bootstrap_lower_gt_zero"],
    }
    _write_tsv(
        root / CLOSEOUT / "bootstrap_summary.tsv", (boot_row,), tuple(boot_row.keys())
    )
    required = [row for row in robustness if row["required_for_gate_c"] == "true"]
    classes = [row for row in robustness if row["analysis_family"] == "variant_class_direction"]
    registry_columns = tuple(robustness[0].keys())
    _write_tsv(root / CLOSEOUT / "mandatory_robustness_registry.tsv", required, registry_columns)
    class_rows = [
        {
            **row,
            "analysis_status": POST_GATE_LABEL,
            "gate_boundary": GATE_BOUNDARY_LABEL,
            "confirmatory_inference_authorized": "false",
        }
        for row in classes
    ]
    _write_tsv(
        root / CLOSEOUT / "variant_class_exploratory_registry.tsv",
        class_rows,
        registry_columns + ("analysis_status", "gate_boundary", "confirmatory_inference_authorized"),
    )
    failure_rows = [
        {
            "failure_index": index,
            "gate_failure": failure,
            "resolved": "false",
            "reopen_gate_c": "false",
            "disposition": "RETAINED_IN_RESOURCE_BENCHMARK_BOUNDARY",
        }
        for index, failure in enumerate(failures, start=1)
    ]
    _write_tsv(
        root / CLOSEOUT / "gate_failure_ledger.tsv",
        failure_rows,
        tuple(failure_rows[0].keys()),
    )
    return {
        "primary_metric": metric,
        "bootstrap": boot,
        "ordinary_p": ordinary_manifest["add_one_one_sided_empirical_p"],
        "burden_p": burden_manifest["add_one_one_sided_empirical_p"],
        "robustness_rows": len(robustness),
        "mandatory_rows": len(required),
        "variant_class_rows": len(classes),
        "gate_failures": failures,
    }


def _claim_documents(root: Path, summary: Mapping[str, object], effect: Mapping[str, object]) -> None:
    metric = summary["primary_metric"]
    assert isinstance(metric, dict)
    failures = summary["gate_failures"]
    assert isinstance(failures, list)
    claim_boundary = [
        "# CP07 claim boundary",
        "",
        "## Authorized claims",
        "",
        "- Open-only, leakage-controlled benchmark and reusable variant-scoring resource.",
        "- Evo2 scoring validity, landscape, comparator agreement/discordance, and documented applicability limits.",
        "- A small positive frozen point estimate with a positive patient-bootstrap interval, accompanied by a failed ordinary permutation threshold and unstable mandatory sensitivities.",
        "- Outcome-blind discordant variants as hypotheses for future independent work, not validated candidates.",
        "",
        "## Prohibited claims",
        "",
        "- No candidate lock, pathogenicity, causal mechanism, clinical prediction, survival modelling, treatment selection, or wet-lab prioritization.",
        "- No claim that the burden-stratified sensitivity rescues or substitutes for the ordinary frozen permutation.",
        "- No confirmatory claim from post-gate TP53/RB1, strand, or variant-class subsets.",
        "- No reopening or redefinition of Gate C.",
        "",
        f"Immutable labels: `{POST_GATE_LABEL}` and `{GATE_BOUNDARY_LABEL}`.",
        "",
    ]
    write_bytes(root / CLOSEOUT / "claim_boundary.md", "\n".join(claim_boundary).encode("utf-8"))

    report = [
        "# CP07 Gate C independent acceptance report",
        "",
        "Decision: **CONFIRM_FAIL_GATE_C**  ",
        f"Status: **{PIVOT_STATUS}**",
        "",
        "## Frozen primary result",
        "",
        f"The analysis covered `{metric['analysis_patients']}` patients and `{metric['paired_patient_gene_rows']}` paired patient–gene predictions. Baseline MAE was `{metric['baseline_mae']}` and extended-model MAE was `{metric['extended_mae']}`, giving delta MAE `{metric['delta_mae']}` (relative improvement `{float(effect['relative_improvement']) * 100.0:.6f}%`). The 95% patient-bootstrap interval was `[{metric['bootstrap_ci_lower']}, {metric['bootstrap_ci_upper']}]`.",
        "",
        f"The ordinary frozen add-one one-sided empirical p value was `{summary['ordinary_p']}` and did not pass 0.05. The burden-stratified sensitivity p value was `{summary['burden_p']}` and passed 0.05, but it is a sensitivity analysis only and cannot substitute for the primary permutation.",
        "",
        "## Why Gate C remains failed",
        "",
    ]
    report.extend(f"- `{failure}`" for failure in failures)
    report.extend(
        [
            "",
            "## Disposition",
            "",
            "The candidate-confirmation route is stopped. The release pivots to a methods/resource paper centered on open data, strict governance, scoring validity, comparator benchmarking, discordant-hypothesis resources, and transparent negative incremental-value evidence. Post-gate analyses are explanatory only and do not reopen Gate C.",
            "",
            "Candidate lock: **not authorized**. Wet-lab escalation: **not authorized**. Survival modelling: **not authorized**.",
            "",
        ]
    )
    write_bytes(
        root / CLOSEOUT / "CP07_gate_c_acceptance_report.md",
        "\n".join(report).encode("utf-8"),
    )

    release = [
        "# BoneEvo benchmark/resource manuscript release plan",
        "",
        "Working article type: open-only computational methods/resource paper.",
        "",
        "## Core narrative",
        "",
        "1. Establish the open-only study design, governance, frozen gates, and no-leakage analysis chain.",
        "2. Document Evo2 scoring validity, strand behavior, repeatability, and the SNV/non-SNV landscape.",
        "3. Benchmark coverage, rank agreement, and top-k enrichment against conventional predictors.",
        "4. Release symmetric comparator-discordance hypotheses with explicit outcome-blind boundaries.",
        "5. Report the prespecified CP07 incremental-value failure without rescue analysis.",
        "6. Close with robustness failures, unavailable prespecified components, and the applicability boundary.",
        "",
        "## Release gates",
        "",
        "- Six figures, source data, legends, and statistical/reproducibility report must remain synchronized.",
        "- All hashes and manifests must verify on the committed artifact set.",
        "- Candidate confirmation, wet-lab escalation, and CP08–CP12 biology routes remain stopped.",
        "- Independent validation may be a future study; it is not represented as already completed.",
        "",
    ]
    write_bytes(root / CLOSEOUT / "resource_paper_release_plan.md", "\n".join(release).encode("utf-8"))


def _figure_source_data(root: Path) -> dict[str, int]:
    counts: dict[str, int] = {}
    acceptance = _read_json(root / "reports/checkpoints/CP07/final_acceptance_manifest.json")
    predictor = _read_tsv(root / "results/tables/variant_predictor_matrix.tsv.gz")
    snv = sum(row["event_class"] == "SNV" for row in predictor)
    non_snv = len(predictor) - snv
    workflow = (
        {"step": 1, "stage": "Open TARGET-OS cohort", "count": acceptance["counts"]["primary_occurrence_patients"], "unit": "patients with primary occurrences", "status": "OPEN_ONLY"},
        {"step": 2, "stage": "Evo2-scored variant resource", "count": len(predictor), "unit": "unique variants", "status": "COMPLETE"},
        {"step": 3, "stage": "Primary SNV population", "count": acceptance["counts"]["primary_eligible_occurrences"], "unit": "eligible occurrences", "status": "FROZEN"},
        {"step": 4, "stage": "CP07 analysis cohort", "count": acceptance["counts"]["analysis_patients"], "unit": "patients", "status": "COMPLETE"},
        {"step": 5, "stage": "Gate C", "count": 1, "unit": "prespecified decision", "status": "FAIL_GATE_C"},
        {"step": 6, "stage": "Resource pivot", "count": 1, "unit": "release route", "status": PIVOT_STATUS},
    )
    _write_tsv(root / SOURCE_ROOT / "figure1_workflow.tsv", workflow, tuple(workflow[0].keys()))
    modality = (
        {"modality": "SNV", "variants": snv, "primary_role": "PRIMARY_BENCHMARK"},
        {"modality": "non-SNV", "variants": non_snv, "primary_role": "SECONDARY_RESOURCE"},
    )
    _write_tsv(root / SOURCE_ROOT / "figure1_modalities.tsv", modality, tuple(modality[0].keys()))
    counts["figure1_workflow_rows"] = len(workflow)

    controls_json = _read_json(root / "data/interim/cp04_evo2_formal_pilot_v2/runs/formal7b-pilot-20260824T131702Z/cp04_formal7b_results.json")
    controls = controls_json.get("control_results")
    if not isinstance(controls, list):
        raise ResourcePivotError("cp05_control_results_invalid")
    control_rows = [
        {
            "panel_id": row["panel_id"], "group": row["group"],
            "mean_delta": row["mean_delta"], "delta_fwd": row["delta_fwd"],
            "delta_rc": row["delta_rc"],
        }
        for row in controls if isinstance(row, dict)
    ]
    _write_tsv(root / SOURCE_ROOT / "figure2_brca1_controls.tsv", control_rows, tuple(control_rows[0].keys()))
    landscape_columns = (
        "variant_uid", "event_class", "variant_class", "consequence_group",
        "disruption_score", "delta_fwd", "delta_rc", "strand_difference", "sign_discordant",
    )
    _write_tsv(root / SOURCE_ROOT / "figure2_score_landscape.tsv", predictor, landscape_columns)
    counts["figure2_landscape_rows"] = len(predictor)
    counts["figure2_repeat_rows"] = _copy_tsv_columns(
        root / "results/tables/cp05_5_reference_scoring_concordance.tsv.gz",
        root / SOURCE_ROOT / "figure2_repeat_concordance.tsv",
        (
            "variant_id", "variant_class", "abs_diff_existing_manual_delta_fwd",
            "abs_diff_existing_manual_delta_rc", "abs_diff_existing_manual_mean_delta",
            "abs_diff_manual_canonical_mean_delta", "status",
        ),
    )

    counts["figure3_coverage_rows"] = _copy_tsv_columns(
        root / "results/tables/predictor_coverage_by_class.tsv",
        root / SOURCE_ROOT / "figure3_coverage.tsv",
        ("stratum_type", "stratum_value", "predictor", "total_n", "eligible_n", "scored_n", "coverage_fraction"),
        predicate=lambda row: row["stratum_type"] == "OVERALL",
    )
    counts["figure3_correlation_rows"] = _copy_tsv_columns(
        root / "results/tables/cp06_bootstrap_uncertainty.tsv",
        root / SOURCE_ROOT / "figure3_correlations.tsv",
        (
            "coherent_class", "predictor", "analysis_role", "common_n", "point_spearman_rho",
            "gene_block_ci_low", "gene_block_ci_high", "inferential_p_value_declared", "status",
        ),
        predicate=lambda row: row["coherent_class"] == "ALL_PRIMARY_COHERENT_CLASSES",
    )
    counts["figure3_topk_rows"] = _copy_tsv_columns(
        root / "results/tables/cp06_topk_null_calibration.tsv",
        root / SOURCE_ROOT / "figure3_topk.tsv",
        (
            "coherent_class", "predictor", "analysis_role", "fraction", "common_n", "k",
            "observed_deterministic_jaccard", "null_jaccard_mean", "null_jaccard_median",
            "null_jaccard_ci_low", "null_jaccard_ci_high", "normalized_enrichment_over_null_median",
            "null_tail_fraction_descriptive", "inferential_p_value_declared", "status",
        ),
        predicate=lambda row: row["coherent_class"] == "ALL_PRIMARY_COHERENT_CLASSES",
    )

    counts["figure4_unique_rows"] = _copy_tsv_columns(
        root / "results/tables/cp06_discordant_unique_variants.tsv.gz",
        root / SOURCE_ROOT / "figure4_discordant_unique.tsv",
        tuple(_read_tsv(root / "results/tables/cp06_discordant_unique_variants.tsv.gz")[0].keys()),
    )
    counts["figure4_direction_rows"] = _copy_tsv_columns(
        root / "results/tables/cp06_discordant_direction_records.tsv.gz",
        root / SOURCE_ROOT / "figure4_direction_records.tsv",
        tuple(_read_tsv(root / "results/tables/cp06_discordant_direction_records.tsv.gz")[0].keys()),
    )

    for source, target in (
        ("results/tables/cp07_patient_error_changes.tsv", "figure5_patient_errors.tsv"),
        ("results/tables/cp07_patient_bootstrap.tsv.gz", "figure5_bootstrap.tsv"),
        ("results/tables/cp07_patient_permutations.tsv.gz", "figure5_ordinary_permutation.tsv"),
        ("results/tables/cp07_patient_permutations_burden_stratified.tsv.gz", "figure5_burden_permutation.tsv"),
    ):
        rows = _read_tsv(root / source)
        _write_tsv(root / SOURCE_ROOT / target, rows, tuple(rows[0].keys()))
        counts[target] = len(rows)
    primary = _read_tsv(root / CLOSEOUT / "primary_result_summary.tsv")
    _write_tsv(root / SOURCE_ROOT / "figure5_primary_summary.tsv", primary, tuple(primary[0].keys()))

    robustness = _read_tsv(root / "results/tables/cp07_robustness.tsv")
    _write_tsv(root / SOURCE_ROOT / "figure6_robustness.tsv", robustness, tuple(robustness[0].keys()))
    postgate = _read_tsv(root / "results/tables/cp07_post_gate_mode_summary.tsv")
    _write_tsv(root / SOURCE_ROOT / "figure6_post_gate_modes.tsv", postgate, tuple(postgate[0].keys()))
    counts["figure6_robustness_rows"] = len(robustness)
    return counts


def _figure_documents(root: Path) -> None:
    legends = [
        "# Figure legends",
        "",
        "## Figure 1 | Open-only study design and governance",
        "The flow diagram summarizes the open TARGET-OS analysis chain, Evo2-scored resource, frozen CP07 cohort, failed Gate C, and the resulting benchmark/resource pivot. Counts are descriptive and no candidate-selection route is authorized.",
        "",
        "## Figure 2 | Evo2 scoring validity and landscape",
        "BRCA1 control mean ΔLL distributions, pooled SNV/non-SNV score landscape, forward-versus-reverse-complement behavior, and deterministic rescoring differences document scoring behavior and reproducibility. Mean ΔLL is shown directly; no pathogenicity threshold is inferred.",
        "",
        "## Figure 3 | Comparator benchmark",
        "Overall predictor coverage, pooled Spearman rank correlations with gene-block bootstrap intervals, and observed versus matched-null top-k Jaccard overlap compare Evo2 with conventional predictors. Tail fractions are descriptive and are not presented as inferential p values.",
        "",
        "## Figure 4 | Comparator-discordance resource",
        "The outcome-blind set of 23 unique discordant variants is summarized symmetrically by direction, predictor, class, recurrence, and rank position. These records are hypotheses, not validated candidates.",
        "",
        "## Figure 5 | Prespecified CP07 incremental-value test",
        "Patient-paired baseline and extended MAE, within-patient delta MAE, the frozen 2,000-replicate patient bootstrap, and the two 1,000-replicate permutation distributions are shown. The ordinary p value is primary; the burden-stratified p value is sensitivity-only. Gate C remains failed.",
        "",
        "## Figure 6 | Robustness and applicability boundary",
        "Mandatory robustness estimates, strand modes, TP53/RB1 removal, exploratory variant-class directions, unavailable prespecified components, and the claim boundary explain the failed direction-stability requirement. Post-gate analyses are explicitly non-confirmatory.",
        "",
    ]
    write_bytes(root / CLOSEOUT / "figure_legends.md", "\n".join(legends).encode("utf-8"))
    stats = (
        {"figure": 1, "panel": "all", "data_role": "descriptive governance", "statistic": "counts/status", "inferential": "false", "multiplicity": "not applicable"},
        {"figure": 2, "panel": "all", "data_role": "scoring validity", "statistic": "raw distributions/pairwise differences", "inferential": "false", "multiplicity": "not applicable"},
        {"figure": 3, "panel": "correlation", "data_role": "benchmark", "statistic": "Spearman rho + 95% gene-block bootstrap CI", "inferential": "descriptive uncertainty", "multiplicity": "no p-value claims"},
        {"figure": 3, "panel": "top-k", "data_role": "benchmark", "statistic": "observed/matched-null Jaccard", "inferential": "false", "multiplicity": "tail fraction descriptive"},
        {"figure": 4, "panel": "all", "data_role": "outcome-blind hypothesis resource", "statistic": "counts/ranks", "inferential": "false", "multiplicity": "not applicable"},
        {"figure": 5, "panel": "bootstrap", "data_role": "frozen primary", "statistic": "patient-weighted delta MAE + percentile CI", "inferential": "prespecified", "multiplicity": "single primary endpoint"},
        {"figure": 5, "panel": "ordinary permutation", "data_role": "frozen primary", "statistic": "add-one one-sided empirical p", "inferential": "prespecified", "multiplicity": "single primary permutation"},
        {"figure": 5, "panel": "burden permutation", "data_role": "sensitivity", "statistic": "add-one one-sided empirical p", "inferential": "sensitivity only", "multiplicity": "not a substitute"},
        {"figure": 6, "panel": "robustness", "data_role": "mandatory/failure-mode", "statistic": "delta MAE + existing bootstrap CI", "inferential": "mixed frozen/exploratory", "multiplicity": "no post-hoc rescue"},
    )
    _write_tsv(root / CLOSEOUT / "figure_statistics.tsv", stats, tuple(stats[0].keys()))
    reproducibility = [
        "# Figure QA and reproducibility report",
        "",
        "- Rendering script: `scripts/plot_cp07_resource_figures.R`.",
        "- Source data: `results/figures/cp07_resource_pivot/source_data/`.",
        "- Outputs: vector PDF plus 300-dpi PNG for each of six figures.",
        "- Typography baseline: Arial/Helvetica-compatible sans-serif, 8-pt base, 7-pt axes, 6.5-pt legends.",
        "- Palette: colorblind-safe blue/orange/green with neutral grey; no rainbow scales.",
        "- P-value policy: exact values, no significance stars; sensitivity status shown explicitly.",
        "- Visual QA: inspect all six PNG renderings at full-page and panel scale before acceptance.",
        "- Statistical source rows are copied deterministically from committed tables; no figure-only tests are added.",
        "",
    ]
    write_bytes(
        root / CLOSEOUT / "figure_qa_and_reproducibility.md",
        "\n".join(reproducibility).encode("utf-8"),
    )


def _finalize_manifest(
    root: Path,
    *,
    summary: Mapping[str, object],
    effect: Mapping[str, object],
    figure_counts: Mapping[str, int],
    require_figures: bool,
) -> dict[str, object]:
    figure_paths = [root / FIGURE_ROOT / f"{stem}.{suffix}" for stem in FIGURE_STEMS for suffix in ("pdf", "png")]
    if require_figures and any(not path.is_file() for path in figure_paths):
        missing = [path.relative_to(root).as_posix() for path in figure_paths if not path.is_file()]
        raise ResourcePivotError("required_figures_missing:" + ",".join(missing))

    artifact_paths = sorted(
        {
            *[path for path in (root / CLOSEOUT).glob("*") if path.is_file() and path.name not in {"final_acceptance_manifest.json", "sha256sums.txt"}],
            *[path for path in (root / SOURCE_ROOT).glob("*.tsv") if path.is_file()],
            *[path for path in figure_paths if path.is_file()],
            root / "results/tables/cp07_effect_magnitude.tsv",
            root / "results/tables/cp07_patient_error_changes.tsv",
            root / "results/tables/cp07_post_gate_mode_summary.tsv",
            root / "results/tables/cp07_post_gate_patient_mode_errors.tsv.gz",
            root / "results/tables/cp07_post_gate_gene_mode_deltas.tsv.gz",
            root / "results/tables/cp07_post_gate_strand_variant_summary.tsv.gz",
        }
    )
    artifacts = {
        path.relative_to(root).as_posix(): {
            "path": path.relative_to(root).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
        for path in artifact_paths
    }
    manifest: dict[str, object] = {
        "schema_version": "boneevo.cp07.resource-pivot-acceptance.v1",
        "status": PIVOT_STATUS,
        "decision": "CONFIRM_FAIL_GATE_C",
        "gate_c_status": "FAIL_GATE_C",
        "interpretation": "BENCHMARK_RESOURCE_ONLY",
        "analysis_status": POST_GATE_LABEL,
        "gate_boundary": GATE_BOUNDARY_LABEL,
        "source_commit": _git_head(root),
        "candidate_lock_authorized": False,
        "wet_lab_escalation_authorized": False,
        "survival_modelling_authorized": False,
        "gate_c_reopened": False,
        "independent_validation_performed": False,
        "primary": {
            "baseline_mae": effect["baseline_mae"],
            "extended_mae": effect["extended_mae"],
            "delta_mae": effect["delta_mae"],
            "relative_improvement": effect["relative_improvement"],
            "bootstrap_ci_lower": summary["primary_metric"]["bootstrap_ci_lower"],
            "bootstrap_ci_upper": summary["primary_metric"]["bootstrap_ci_upper"],
            "ordinary_permutation_p": summary["ordinary_p"],
            "burden_stratified_permutation_p": summary["burden_p"],
        },
        "gate_c_failures": summary["gate_failures"],
        "figure_source_counts": dict(figure_counts),
        "figure_pairs_complete": all(path.is_file() for path in figure_paths),
        "artifacts": artifacts,
    }
    manifest_path = root / CLOSEOUT / "final_acceptance_manifest.json"
    write_bytes(manifest_path, canonical_json_bytes(manifest))
    inventory = [
        f"{sha256_file(path)}  {path.relative_to(root).as_posix()}"
        for path in artifact_paths + [manifest_path]
    ]
    write_bytes(root / CLOSEOUT / "sha256sums.txt", ("\n".join(inventory) + "\n").encode("ascii"))
    return manifest


def run(root: Path, *, require_figures: bool) -> dict[str, object]:
    root = root.resolve()
    acceptance = _read_json(root / "reports/checkpoints/CP07/final_acceptance_manifest.json")
    require_failed_gate(acceptance)
    postgate = _read_json(root / CLOSEOUT / "post_gate_failure_mode_manifest.json")
    if postgate.get("status") != POST_GATE_LABEL or postgate.get("gate_boundary") != GATE_BOUNDARY_LABEL:
        raise ResourcePivotError("post_gate_failure_manifest_invalid")
    effect = _effect_outputs(root)
    summary = _closeout_registries(root, acceptance)
    _claim_documents(root, summary, effect)
    figure_counts = _figure_source_data(root)
    _figure_documents(root)
    manifest = _finalize_manifest(
        root,
        summary=summary,
        effect=effect,
        figure_counts=figure_counts,
        require_figures=require_figures,
    )
    print(json.dumps(manifest, sort_keys=True), flush=True)
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--require-figures", action="store_true")
    args = parser.parse_args()
    try:
        run(args.root, require_figures=args.require_figures)
    except (OSError, KeyError, TypeError, ValueError, ResourcePivotError, subprocess.CalledProcessError) as exc:
        print(json.dumps({"status": "FAIL_CP07_RESOURCE_PIVOT_BUILD", "reason": str(exc)}, sort_keys=True))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
