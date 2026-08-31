from __future__ import annotations

from pathlib import Path

from boneevo_openonly.cp07.io import load_molecular_data


def test_na_molecular_value_is_missing_not_zero(tmp_path: Path) -> None:
    clinical = tmp_path / "clinical.txt"
    clinical.write_text("PATIENT_ID\tSAMPLE_ID\nP1\tS1\nP2\tS2\n", encoding="utf-8")
    rna = tmp_path / "rna.txt"
    rna.write_text("Entrez_Gene_Id\tS1\tS2\n1\t3\t7\n", encoding="utf-8")
    cna = tmp_path / "cna.txt"
    cna.write_text("Entrez_Gene_Id\tS1\tS2\n1\tNA\t1\n", encoding="utf-8")
    data = load_molecular_data(rna, cna, clinical)
    assert "P1" not in data.cna_by_gene["1"]
    assert data.cna_by_gene["1"]["P2"] == 1.0
    assert data.expression_by_gene["1"] == {"P1": 2.0, "P2": 3.0}
