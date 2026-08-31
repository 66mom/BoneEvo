from __future__ import annotations

import math

import numpy as np

from boneevo_openonly.cp07.features import PatientGeneFeatures
from boneevo_openonly.cp07.model import DesignEncoder, assign_inner_folds, fit_ridge, patient_weighted_mae


def _feature(patient: str, value: float, label: str = "MODERATE") -> PatientGeneFeatures:
    return PatientGeneFeatures(
        patient_id=patient,
        gene_entrez_id="1",
        consequence_primary=label,
        consequence_severity=3.0,
        cadd_primary=value,
        phylop_primary=value + 1.0,
        recurrence_primary=1.0,
        mutation_burden_log1p=1.0,
        gene_level_cna=0.0,
        evo2_primary=value / 10.0,
        variant_count=1,
    )


def test_assign_inner_folds_is_seeded_balanced_and_deterministic() -> None:
    patients = tuple(f"P{i}" for i in range(11))
    first = assign_inner_folds(patients, seed=20260820, n_folds=5)
    second = assign_inner_folds(tuple(reversed(patients)), seed=20260820, n_folds=5)
    assert first == second
    counts = {fold: list(first.values()).count(fold) for fold in set(first.values())}
    assert max(counts.values()) - min(counts.values()) <= 1


def test_design_encoder_uses_training_statistics_only() -> None:
    train = [_feature("P1", 1.0), _feature("P2", 3.0)]
    heldout = [_feature("P3", 100.0)]
    encoder = DesignEncoder.fit(train, include_evo2=True)
    transformed = encoder.transform(heldout)
    cadd_index = encoder.column_names.index("cadd_primary")
    assert encoder.means["cadd_primary"] == 2.0
    assert transformed[0, cadd_index] > 50.0


def test_ridge_prediction_is_finite() -> None:
    features = [_feature("P1", 1.0), _feature("P2", 2.0), _feature("P3", 3.0)]
    targets = np.asarray([1.0, 2.0, 3.0])
    encoder, coefficients = fit_ridge(features, targets, penalty=0.1, include_evo2=False)
    predictions = encoder.transform(features) @ coefficients
    assert np.isfinite(predictions).all()


def test_patient_weighted_mae_does_not_row_weight_patients() -> None:
    rows = [
        ("P1", 0.0, 2.0),
        ("P1", 0.0, 2.0),
        ("P1", 0.0, 2.0),
        ("P2", 0.0, 0.0),
    ]
    assert math.isclose(patient_weighted_mae(rows), 1.0)
