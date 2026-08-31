from __future__ import annotations

import math

import pytest

from boneevo_openonly.cp07.evaluate import PredictionRow
from boneevo_openonly.cp07.resource_pivot import (
    ResourcePivotError,
    patient_error_changes,
    pooled_error_change,
    quantile_summary,
    require_failed_gate,
)


def _rows() -> tuple[PredictionRow, ...]:
    return (
        PredictionRow("P1", "1", 1.0, 0.0, 0.5),
        PredictionRow("P1", "2", 2.0, 3.0, 2.0),
        PredictionRow("P2", "1", 1.0, 1.5, 2.0),
    )


def test_require_failed_gate_is_fail_closed() -> None:
    require_failed_gate(
        {
            "status": "CP07_COMPLETE",
            "gate_c_status": "FAIL_GATE_C",
            "decision": "FAIL_GATE_C_BENCHMARK_RESOURCE",
            "candidate_lock_authorized": False,
        }
    )
    with pytest.raises(ResourcePivotError, match="confirmed_fail"):
        require_failed_gate(
            {
                "status": "CP07_COMPLETE",
                "gate_c_status": "PASS_GATE_C",
                "decision": "PASS_GATE_C",
                "candidate_lock_authorized": True,
            }
        )


def test_patient_and_pooled_error_change() -> None:
    changes = patient_error_changes(_rows())
    assert len(changes) == 2
    assert changes[0].baseline_mae == 1.0
    assert changes[0].extended_mae == 0.25
    assert changes[0].delta_mae == 0.75
    pooled = pooled_error_change(_rows())
    assert pooled["patients"] == 2
    assert pooled["paired_patient_gene_rows"] == 3
    assert pooled["baseline_mae"] == 0.75
    assert pooled["extended_mae"] == 0.625
    assert pooled["delta_mae"] == 0.125
    assert math.isclose(float(pooled["relative_improvement"]), 1.0 / 6.0)


def test_quantile_summary_uses_linear_interpolation() -> None:
    summary = quantile_summary((1.0, 2.0, 3.0, 4.0))
    assert summary["q1"] == 1.75
    assert summary["median"] == 2.5
    assert summary["q3"] == 3.25
