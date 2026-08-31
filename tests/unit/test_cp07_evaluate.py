from __future__ import annotations

import math

from boneevo_openonly.cp07.evaluate import (
    PredictionRow,
    bootstrap_patient_delta_mae,
    empirical_p,
    patient_influence,
    patient_weighted_delta_mae,
)


def _row(patient: str, gene: str, baseline_error: float, extended_error: float) -> PredictionRow:
    return PredictionRow(
        patient_id=patient,
        gene_entrez_id=gene,
        target=0.0,
        prediction_baseline=baseline_error,
        prediction_extended=extended_error,
    )


def test_patient_weighting_is_not_row_weighting() -> None:
    rows = (
        _row("P1", "1", 2.0, 0.0),
        _row("P2", "1", 0.0, 1.0),
        _row("P2", "2", 0.0, 1.0),
        _row("P2", "3", 0.0, 1.0),
    )
    assert patient_weighted_delta_mae(rows) == 0.5


def test_patient_bootstrap_is_deterministic_and_clustered() -> None:
    rows = (
        _row("P1", "1", 2.0, 0.0),
        _row("P2", "1", 0.0, 1.0),
        _row("P2", "2", 0.0, 1.0),
    )
    first = bootstrap_patient_delta_mae(rows, repetitions=10, seed=20260820)
    second = bootstrap_patient_delta_mae(rows, repetitions=10, seed=20260820)
    assert first == second
    assert len(first) == 10
    assert set(first) <= {-1.0, 0.5, 2.0}


def test_empirical_p_uses_add_one_correction() -> None:
    assert empirical_p(observed=2.0, null_values=(0.0, 1.0, 3.0)) == 0.5


def test_patient_influence_removes_complete_patient_cluster() -> None:
    rows = (
        _row("P1", "1", 2.0, 0.0),
        _row("P2", "1", 0.0, 1.0),
        _row("P2", "2", 0.0, 1.0),
    )
    influence = patient_influence(rows)
    assert influence["P1"] == -1.0
    assert influence["P2"] == 2.0
    assert all(math.isfinite(value) for value in influence.values())
