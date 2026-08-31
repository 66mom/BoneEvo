from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/finalize_cp07.py"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def finalizer():
    return _load("cp07_finalizer_test", SCRIPT)


def test_cp07_failure_closes_as_benchmark_resource(finalizer) -> None:
    assert finalizer.acceptance_decision("FAIL_GATE_C") == "FAIL_GATE_C_BENCHMARK_RESOURCE"
    assert finalizer.acceptance_decision("PASS_GATE_C") == "PASS_GATE_C"
    with pytest.raises(finalizer.CP07FinalizationError, match="gate_c_status_invalid"):
        finalizer.acceptance_decision("PENDING")


def test_sha_inventory_detects_drift(finalizer, tmp_path: Path) -> None:
    artifact = tmp_path / "artifact.txt"
    artifact.write_text("frozen\n", encoding="utf-8")
    inventory = tmp_path / "sha256sums.txt"
    inventory.write_text(
        f"{finalizer.sha256_file(artifact)}  artifact.txt\n",
        encoding="ascii",
    )
    finalizer.verify_sha256_inventory(tmp_path, inventory)
    artifact.write_text("drifted\n", encoding="utf-8")
    with pytest.raises(finalizer.CP07FinalizationError, match="sha256_inventory_mismatch"):
        finalizer.verify_sha256_inventory(tmp_path, inventory)
