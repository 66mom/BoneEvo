from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

import pytest

from boneevo_openonly.cp07.target import TargetRecord


ROOT = Path(__file__).resolve().parents[2]
SCRIPT_PATH = ROOT / "scripts/audit_cp07_targets.py"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def audit():
    return _load("cp07_target_audit_test", SCRIPT_PATH)


def _record(patient: str, gene: str, available: bool, reason: str = "") -> TargetRecord:
    return TargetRecord(
        patient_id=patient,
        gene_entrez_id=gene,
        target=0.5 if available else None,
        status="TARGET_AVAILABLE" if available else "TARGET_UNAVAILABLE_IN_FOLD",
        reason=reason,
        training_n=20,
        training_coefficients=(1.0, 2.0) if available else (),
        training_residual_location=0.0 if available else None,
        training_residual_scale=1.0 if available else None,
    )


def test_summary_reports_availability_without_target_values(audit) -> None:
    records = [
        _record("P1", "1", True),
        _record("P1", "2", False, "DESIGN_NOT_FULL_RANK"),
        _record("P2", "1", True),
    ]
    summary = audit.summarize_records(records, analysis_patient_count=2)
    assert summary["counts"]["patient_gene_records"] == 3
    assert summary["counts"]["target_available_records"] == 2
    assert summary["counts"]["patients_with_available_target"] == 2
    assert summary["unavailable_reasons"] == {"DESIGN_NOT_FULL_RANK": 1}
    assert "target" not in summary


def test_summary_fails_when_no_target_is_available(audit) -> None:
    records = [_record("P1", "1", False, "DESIGN_NOT_FULL_RANK")]
    with pytest.raises(audit.CP07TargetGateError, match="NO_AVAILABLE_TARGET_RECORDS"):
        audit.summarize_records(records, analysis_patient_count=1)
