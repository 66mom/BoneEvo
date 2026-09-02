from __future__ import annotations

from boneevo_openonly.cp07.features import Occurrence
from boneevo_openonly.cp07.io import MolecularData
from boneevo_openonly.cp07r.pipeline import run_outer_fold
from boneevo_openonly.cp07r.target_bank import TargetBank, build_split_specs, build_target_bank


def test_corrected_pipeline_has_crossfit_targets_and_patient_equal_weights(tmp_path) -> None:
    patients = tuple(f"P{i:02d}" for i in range(31))
    cna = {patient: float(i % 3 - 1) for i, patient in enumerate(patients)}
    expression = {
        patient: 2.0 + 0.3 * cna[patient] + (0.2 if i % 2 else -0.2) + i * 0.001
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
            disruption_score=float(i) / 30.0,
            delta_fwd=-float(i) / 30.0,
            delta_rc=-float(i) / 30.0,
            strand_difference=0.0,
            sign_discordant=False,
            cadd_phred=10.0 + i,
            phylop100way=1.0 + i / 10.0,
            multiple_mutation_samples_for_patient=False,
        )
        for i, patient in enumerate(patients)
    )
    specs = build_split_specs(patients, seed=20260901, inner_folds=5)
    bank_path = tmp_path / "target.npy"
    metadata_path = tmp_path / "target.json"
    build_target_bank(
        molecular,
        patients,
        ("1",),
        specs,
        min_training_n=20,
        bank_path=bank_path,
        metadata_path=metadata_path,
    )
    predictions, fold, target_audit, weight_audit = run_outer_fold(
        occurrences,
        molecular,
        patients,
        held_out_patient="P30",
        penalties=(0.1, 1.0),
        seed=20260901,
        inner_folds=5,
        target_bank=TargetBank(bank_path, metadata_path),
    )
    assert len(predictions) == 1
    assert fold.include_variant_count is True
    assert all(item.self_target_inclusion_violations == 0 for item in target_audit)
    assert all(item.validation_rna_isolation_violations == 0 for item in target_audit)
    assert all(abs(item.patient_weight_sum - 1.0) <= 1e-12 for item in weight_audit)
