from __future__ import annotations

from boneevo_openonly.cp07.features import Occurrence
from boneevo_openonly.cp07.io import MolecularData
from boneevo_openonly.cp07.pipeline import run_outer_fold


def test_outer_fold_produces_paired_prediction_without_patient_overlap() -> None:
    patients = tuple(f"P{i:02d}" for i in range(26))
    cna = {patient: float(i % 3 - 1) for i, patient in enumerate(patients)}
    expression = {
        patient: 2.0 + 0.3 * cna[patient] + (0.2 if i % 2 else -0.2)
        for i, patient in enumerate(patients)
    }
    molecular = MolecularData(
        expression_by_gene={"1": expression},
        cna_by_gene={"1": cna},
        rna_patients=frozenset(patients),
        cna_patients=frozenset(patients),
        excluded_gene_reasons={},
    )
    occurrences = tuple(
        Occurrence(
            patient_id=patient,
            gene_entrez_id="1",
            variant_uid=f"U{i:02d}",
            variant_class="MISSENSE_SNV",
            consequence_group="MISSENSE_SNV",
            consequence_severity_label="MODERATE",
            consequence_severity=3.0,
            disruption_score=float(i) / 25.0,
            delta_fwd=-float(i) / 25.0,
            delta_rc=-float(i) / 25.0,
            strand_difference=0.0,
            sign_discordant=False,
            cadd_phred=10.0 + i,
            phylop100way=1.0 + i / 10.0,
            multiple_mutation_samples_for_patient=False,
        )
        for i, patient in enumerate(patients)
    )
    predictions, audit = run_outer_fold(
        occurrences,
        molecular,
        patients,
        held_out_patient="P25",
        penalties=(0.1, 1.0),
        seed=20260820,
        inner_folds=5,
        min_training_n=20,
    )
    assert len(predictions) == 1
    assert predictions[0].patient_id == "P25"
    assert predictions[0].target >= 0.0
    assert audit.patient_overlap_count == 0
    assert audit.eval_record_count == 1
    assert audit.baseline_penalty in {0.1, 1.0}
    assert audit.extended_penalty in {0.1, 1.0}
