from __future__ import annotations

from dataclasses import replace
import math

from boneevo_openonly.cp07.features import Occurrence, build_fold_features, empirical_percentile
from boneevo_openonly.cp07.io import MolecularData


def _occurrence(patient: str, uid: str, gene: str, disruption: float, cadd: float, phylop: float) -> Occurrence:
    return Occurrence(
        patient_id=patient,
        gene_entrez_id=gene,
        variant_uid=uid,
        variant_class="MISSENSE_SNV",
        consequence_group="MISSENSE_SNV",
        consequence_severity_label="MODERATE",
        consequence_severity=3.0,
        disruption_score=disruption,
        delta_fwd=-disruption,
        delta_rc=-disruption,
        strand_difference=0.0,
        sign_discordant=False,
        cadd_phred=cadd,
        phylop100way=phylop,
        multiple_mutation_samples_for_patient=False,
    )


def _molecular() -> MolecularData:
    return MolecularData(
        expression_by_gene={},
        cna_by_gene={"1": {"P1": 0.0, "P2": 1.0, "P3": -1.0}},
        rna_patients=frozenset({"P1", "P2", "P3"}),
        cna_patients=frozenset({"P1", "P2", "P3"}),
        excluded_gene_reasons={},
    )


def test_empirical_percentile_uses_training_average_ranks() -> None:
    assert empirical_percentile([0.0, 1.0, 1.0], 1.0) == 0.75
    assert empirical_percentile([0.0, 1.0], -1.0) == 0.0
    assert empirical_percentile([0.0, 1.0], 2.0) == 1.0


def test_unseen_heldout_variant_recurrence_is_zero() -> None:
    occurrences = (
        _occurrence("P1", "U1", "1", 0.2, 10.0, 1.0),
        _occurrence("P2", "U1", "1", 0.2, 10.0, 1.0),
        _occurrence("P3", "U2", "1", 0.8, 20.0, 2.0),
    )
    result = build_fold_features(occurrences, ("P1", "P2"), ("P3",), _molecular())
    heldout = result.records[("P3", "1")]
    assert heldout.recurrence_primary == 0.0
    assert heldout.variant_count == 1
    assert math.isclose(heldout.mutation_burden_log1p, math.log1p(1))


def test_feature_level_maxima_can_come_from_different_variants() -> None:
    occurrences = (
        _occurrence("P1", "U1", "1", 0.1, 30.0, 1.0),
        _occurrence("P2", "U2", "1", 0.9, 5.0, 4.0),
        _occurrence("P3", "U1", "1", 0.1, 30.0, 1.0),
        _occurrence("P3", "U2", "1", 0.9, 5.0, 4.0),
    )
    result = build_fold_features(occurrences, ("P1", "P2"), ("P3",), _molecular())
    heldout = result.records[("P3", "1")]
    assert heldout.evo2_primary == 1.0
    assert heldout.cadd_primary == 30.0
    assert heldout.phylop_primary == 4.0
    assert heldout.variant_count == 2


def test_forward_and_reverse_score_modes_use_frozen_sign_convention() -> None:
    occurrences = (
        replace(_occurrence("P1", "U1", "1", 0.5, 10.0, 1.0), delta_fwd=-0.1, delta_rc=-0.9),
        replace(_occurrence("P2", "U2", "1", 0.5, 10.0, 1.0), delta_fwd=-0.9, delta_rc=-0.1),
        replace(_occurrence("P3", "U3", "1", 0.5, 10.0, 1.0), delta_fwd=-0.2, delta_rc=-0.8),
    )
    forward = build_fold_features(
        occurrences,
        ("P1", "P2"),
        ("P3",),
        _molecular(),
        evo2_score="forward",
    )
    reverse = build_fold_features(
        occurrences,
        ("P1", "P2"),
        ("P3",),
        _molecular(),
        evo2_score="reverse_complement",
    )
    assert math.isclose(forward.records[("P3", "1")].evo2_primary, 0.125)
    assert math.isclose(reverse.records[("P3", "1")].evo2_primary, 0.875)


def test_frozen_mean_and_top_two_sum_aggregations() -> None:
    occurrences = (
        _occurrence("P1", "U1", "1", 0.0, 10.0, 1.0),
        _occurrence("P2", "U2", "1", 1.0, 10.0, 1.0),
        _occurrence("P3", "U3", "1", 0.0, 10.0, 1.0),
        _occurrence("P3", "U4", "1", 0.5, 10.0, 1.0),
        _occurrence("P3", "U5", "1", 1.0, 10.0, 1.0),
    )
    mean = build_fold_features(
        occurrences,
        ("P1", "P2"),
        ("P3",),
        _molecular(),
        evo2_aggregation="mean",
    )
    top_two = build_fold_features(
        occurrences,
        ("P1", "P2"),
        ("P3",),
        _molecular(),
        evo2_aggregation="top_two_sum_zero_padded",
    )
    assert math.isclose(mean.records[("P3", "1")].evo2_primary, 0.5)
    assert math.isclose(top_two.records[("P3", "1")].evo2_primary, 1.5)
