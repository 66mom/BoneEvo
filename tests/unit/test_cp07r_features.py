from __future__ import annotations

from boneevo_openonly.cp07.features import Occurrence
from boneevo_openonly.cp07.io import MolecularData
from boneevo_openonly.cp07r.features import build_features


def _occurrence(patient: str, gene: str, uid: str) -> Occurrence:
    return Occurrence(
        patient_id=patient,
        gene_entrez_id=gene,
        variant_uid=uid,
        variant_class="MISSENSE_SNV",
        consequence_group="MISSENSE_SNV",
        consequence_severity_label="MODERATE",
        consequence_severity=3.0,
        disruption_score=0.2,
        delta_fwd=-0.2,
        delta_rc=-0.2,
        strand_difference=0.0,
        sign_discordant=False,
        cadd_phred=20.0,
        phylop100way=2.0,
        multiple_mutation_samples_for_patient=False,
    )


def test_fixed_universe_absent_gene_gets_explicit_zero_features() -> None:
    patients = ("P1", "P2")
    molecular = MolecularData(
        expression_by_gene={"1": {"P1": 2.0, "P2": 2.1}, "2": {"P1": 1.0, "P2": 1.2}},
        cna_by_gene={"1": {"P1": 0.0, "P2": 0.0}, "2": {"P1": 1.0, "P2": 1.0}},
        rna_patients=frozenset(patients),
        cna_patients=frozenset(patients),
        excluded_gene_reasons={},
    )
    occurrences = (_occurrence("P1", "1", "U1"), _occurrence("P2", "1", "U2"))
    result = build_features(
        occurrences,
        ("P1",),
        ("P2",),
        molecular,
        fixed_keys=frozenset({("P2", "1"), ("P2", "2")}),
    )
    absent = result.records[("P2", "2")]
    assert absent.variant_count == 0
    assert absent.evo2_primary == 0.0
    assert absent.cadd_primary == 0.0
    assert absent.consequence_primary == "NO_ELIGIBLE_VARIANT"
