from __future__ import annotations

import json
import math

import numpy as np

from boneevo_openonly.cp07.io import MolecularData
from boneevo_openonly.cp07.target import fit_apply_targets
from boneevo_openonly.cp07r.target_bank import TargetBank, build_split_specs, build_target_bank


def _molecular(n: int = 26) -> MolecularData:
    patients = tuple(f"P{i:02d}" for i in range(n))
    cna = {patient: float(i % 4 - 1) for i, patient in enumerate(patients)}
    expression = {
        patient: 2.0 + 0.35 * cna[patient] + (0.18 if i % 2 else -0.13) + 0.001 * i
        for i, patient in enumerate(patients)
    }
    return MolecularData(
        expression_by_gene={"1": expression},
        cna_by_gene={"1": cna},
        rna_patients=frozenset(patients),
        cna_patients=frozenset(patients),
        excluded_gene_reasons={},
    )


def _bank(tmp_path, molecular: MolecularData) -> TargetBank:
    patients = tuple(sorted(molecular.rna_patients))
    specs = build_split_specs(patients, seed=20260901, inner_folds=5)
    bank = tmp_path / "targets.npy"
    metadata = tmp_path / "targets.json"
    build_target_bank(
        molecular,
        patients,
        ("1",),
        specs,
        min_training_n=20,
        bank_path=bank,
        metadata_path=metadata,
    )
    assert json.loads(metadata.read_text())["shape"] == [156, 26, 1]
    return TargetBank(bank, metadata)


def test_outer_evaluation_target_matches_original_out_of_sample_fit(tmp_path) -> None:
    molecular = _molecular()
    bank = _bank(tmp_path, molecular)
    patients = tuple(sorted(molecular.rna_patients))
    fitting = tuple(patient for patient in patients if patient != "P25")
    expected = fit_apply_targets(
        molecular,
        fitting,
        (("P25", "1"),),
        min_training_n=20,
    )[("P25", "1")].target
    observed = bank.target("outer=P25|stage=final", "P25", "1")
    assert expected is not None and observed is not None
    assert math.isclose(observed, expected, rel_tol=0.0, abs_tol=1e-10)


def test_outer_test_rna_cannot_change_training_targets(tmp_path) -> None:
    molecular = _molecular()
    first = _bank(tmp_path / "first", molecular)
    changed_values = {gene: dict(values) for gene, values in molecular.expression_by_gene.items()}
    changed_values["1"]["P25"] = 1e6
    changed = MolecularData(
        expression_by_gene=changed_values,
        cna_by_gene=molecular.cna_by_gene,
        rna_patients=molecular.rna_patients,
        cna_patients=molecular.cna_patients,
        excluded_gene_reasons=molecular.excluded_gene_reasons,
    )
    second = _bank(tmp_path / "second", changed)
    for patient in tuple(f"P{i:02d}" for i in range(25)):
        a = first.target("outer=P25|stage=final", patient, "1")
        b = second.target("outer=P25|stage=final", patient, "1")
        assert a is not None and b is not None
        assert math.isclose(a, b, rel_tol=0.0, abs_tol=1e-10)
    assert not np.isclose(
        first.target("outer=P25|stage=final", "P25", "1"),
        second.target("outer=P25|stage=final", "P25", "1"),
    )
