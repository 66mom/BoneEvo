from __future__ import annotations

from boneevo_openonly.cp07.features import Occurrence
from boneevo_openonly.cp07.robustness import (
    exclude_gene_symbols,
    exclude_multi_sample_patients,
    gate_c_failures,
    select_index_sample_occurrences,
)


def _occurrence(
    patient: str,
    uid: str,
    *,
    samples: tuple[str, ...],
    multi: bool = False,
    gene_symbol: str = "GENE1",
) -> Occurrence:
    return Occurrence(
        patient_id=patient,
        gene_entrez_id="1",
        variant_uid=uid,
        variant_class="MISSENSE_SNV",
        consequence_group="MISSENSE_SNV",
        consequence_severity_label="MODERATE",
        consequence_severity=3.0,
        disruption_score=0.1,
        delta_fwd=-0.1,
        delta_rc=-0.1,
        strand_difference=0.0,
        sign_discordant=False,
        cadd_phred=20.0,
        phylop100way=2.0,
        multiple_mutation_samples_for_patient=multi,
        sample_ids=samples,
        gene_symbol=gene_symbol,
    )


def test_index_sample_sensitivity_uses_lexicographically_first_official_sample() -> None:
    rows = (
        _occurrence("P1", "U1", samples=("P1-02",), multi=True),
        _occurrence("P1", "U2", samples=("P1-01", "P1-02"), multi=True),
        _occurrence("P1", "U3", samples=("P1-01",), multi=True),
        _occurrence("P2", "U4", samples=("P2-01",)),
    )
    selected = select_index_sample_occurrences(rows)
    assert {(row.patient_id, row.variant_uid) for row in selected} == {
        ("P1", "U2"),
        ("P1", "U3"),
        ("P2", "U4"),
    }


def test_patient_and_gene_exclusions_are_complete() -> None:
    rows = (
        _occurrence("P1", "U1", samples=("P1-01",), multi=True),
        _occurrence("P2", "U2", samples=("P2-01",), gene_symbol="TP53"),
        _occurrence("P3", "U3", samples=("P3-01",), gene_symbol="RB1"),
        _occurrence("P4", "U4", samples=("P4-01",), gene_symbol="GENE1"),
    )
    assert {row.patient_id for row in exclude_multi_sample_patients(rows)} == {"P2", "P3", "P4"}
    assert {row.patient_id for row in exclude_gene_symbols(rows, {"TP53", "RB1"})} == {"P1", "P4"}


def test_gate_c_fails_when_ordinary_permutation_misses_threshold() -> None:
    failures = gate_c_failures(
        delta_mae=0.1,
        bootstrap_lower=0.01,
        ordinary_permutation_p=0.053,
        burden_permutation_p=0.04,
        required_robustness=(True, True),
        unavailable_required=(),
        stable_variant_class=True,
    )
    assert "ORDINARY_PERMUTATION_P_GT_0_05" in failures
