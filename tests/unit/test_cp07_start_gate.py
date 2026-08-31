from __future__ import annotations

import importlib.util
import gzip
from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[2]
SCRIPT_PATH = ROOT / "scripts/validate_cp07_start.py"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def cp07():
    return _load("cp07_start_gate_test", SCRIPT_PATH)


def _membership(primary: bool = True) -> dict[str, str]:
    return {
        "variant_uid": "GRCh38.d1.vd1:1:10:A:G",
        "cp06_primary_nonsplice_snv": "true" if primary else "false",
        "cp06_splice_guarded": "false",
        "event_class": "SNV",
        "variant_class": "MISSENSE_SNV",
    }


def _predictor() -> dict[str, str]:
    return {
        "variant_uid": "GRCh38.d1.vd1:1:10:A:G",
        "event_class": "SNV",
        "variant_class": "MISSENSE_SNV",
        "evo2_status": "PASS",
        "disruption_score": "0.5",
        "cadd_status": "SCORED",
        "cadd_phred": "20",
        "phylop_status": "SCORED",
        "phylop100way": "2.5",
        "consequence_severity_status": "SCORED",
        "consequence_severity": "4",
        "consequence_severity_label": "MISSENSE",
        "gene": "GENE1",
    }


def test_construct_snv_uid_uses_frozen_build(cp07) -> None:
    row = {
        "Chromosome": "chr1",
        "Start_Position": "10",
        "Reference_Allele": "A",
        "Tumor_Seq_Allele2": "G",
    }
    assert cp07.construct_snv_uid(row) == "GRCh38.d1.vd1:1:10:A:G"


def test_read_gzip_tsv(cp07, tmp_path: Path) -> None:
    path = tmp_path / "rows.tsv.gz"
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        handle.write("a\tb\n1\t2\n")
    assert cp07._read_tsv(path, compressed=True) == [{"a": "1", "b": "2"}]


def test_matrix_duplicate_conflict_is_returned_for_gene_exclusion(cp07, tmp_path: Path) -> None:
    path = tmp_path / "matrix.txt"
    path.write_text("Entrez_Gene_Id\tS1\n1\t2\n1\t3\n2\t4\n", encoding="utf-8")
    axis, audit, conflicting = cp07._matrix_axis_and_duplicate_audit(path)
    assert axis == ["S1"]
    assert audit["duplicate_conflicting_rows"] == 1
    assert conflicting == {"1"}


def test_resolve_variant_gene_rejects_conflicting_entrez(cp07) -> None:
    rows = [{"Entrez_Gene_Id": "1"}, {"Entrez_Gene_Id": "2"}]
    with pytest.raises(cp07.CP07GateError, match="GENE_MAPPING_CONFLICT"):
        cp07.resolve_variant_gene(rows)


def test_primary_backbone_excludes_splice_and_nonsnv(cp07) -> None:
    uid = "GRCh38.d1.vd1:1:10:A:G"
    union = [{"patient_id": "P1", "variant_id": uid, "sample_ids": "S1"}]
    rows = cp07.build_occurrence_backbone_rows(
        union_rows=union,
        membership_by_uid={uid: _membership()},
        predictor_by_uid={uid: _predictor()},
        gene_by_uid={uid: "1"},
    )
    assert len(rows) == 1
    assert rows[0]["event_class"] == "SNV"
    assert rows[0]["cp06_primary_nonsplice_snv"] == "true"

    splice = _membership()
    splice["cp06_splice_guarded"] = "true"
    with pytest.raises(cp07.CP07GateError, match="PRIMARY_SPLICE_LEAKAGE"):
        cp07.build_occurrence_backbone_rows(
            union_rows=union,
            membership_by_uid={uid: splice},
            predictor_by_uid={uid: _predictor()},
            gene_by_uid={uid: "1"},
        )


def test_primary_backbone_marks_missing_universal_predictor_ineligible(cp07) -> None:
    uid = "GRCh38.d1.vd1:1:10:A:G"
    predictor = _predictor()
    predictor["phylop_status"] = "MISSING"
    predictor["phylop100way"] = ""
    rows = cp07.build_occurrence_backbone_rows(
        union_rows=[{"patient_id": "P1", "variant_id": uid, "sample_ids": "S1"}],
        membership_by_uid={uid: _membership()},
        predictor_by_uid={uid: predictor},
        gene_by_uid={uid: "1"},
    )
    assert rows[0]["primary_model_eligible"] == "false"
    assert rows[0]["primary_ineligibility_reason"] == "PHYLOP_UNSUPPORTED"
