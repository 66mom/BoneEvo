"""Deterministic CP06 comparator-benchmark primitives."""

from __future__ import annotations

from dataclasses import dataclass
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import re
from typing import Iterable, Mapping, Sequence


VARIANT_UID = re.compile(
    r"^GRCh38\.d1\.vd1:(?P<chrom>(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)):(?P<pos>[1-9][0-9]*):(?P<ref>[ACGT]+):(?P<alt>[ACGT]+)$"
)
ANNOTATED_NUMBER = re.compile(r"^[^()]*(?:\((?P<score>(?:0(?:\.\d+)?|1(?:\.0+)?))\))$")


class CP06Error(RuntimeError):
    """Fail-closed CP06 data-contract violation."""


@dataclass(frozen=True, order=True)
class VariantKey:
    chrom: str
    pos1: int
    ref: str
    alt: str


def parse_variant_uid(value: str) -> VariantKey:
    match = VARIANT_UID.fullmatch(value)
    if match is None:
        raise CP06Error("variant_uid_invalid")
    return VariantKey(
        chrom=match.group("chrom"),
        pos1=int(match.group("pos")),
        ref=match.group("ref"),
        alt=match.group("alt"),
    )


def chrom_sort_key(chrom: str) -> tuple[int, str]:
    if chrom.isdigit():
        return int(chrom), ""
    return {"X": (23, ""), "Y": (24, ""), "MT": (25, "")}.get(chrom, (99, chrom))


def variant_sort_key(uid: str) -> tuple[int, str, int, str, str]:
    key = parse_variant_uid(uid)
    chrom_number, suffix = chrom_sort_key(key.chrom)
    return chrom_number, suffix, key.pos1, key.ref, key.alt


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def canonical_json_bytes(value: object) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True) + "\n").encode("ascii")


def deterministic_gzip(payload: bytes) -> bytes:
    output = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=output, mtime=0) as handle:
        handle.write(payload)
    return output.getvalue()


def tsv_bytes(rows: Iterable[Mapping[str, object]], header: Sequence[str]) -> bytes:
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=list(header), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({field: row.get(field, "") for field in header})
    return output.getvalue().encode("utf-8")


def write_bytes(path: Path, payload: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(payload)
    path.chmod(0o600)


def read_gzip_tsv(path: Path) -> list[dict[str, str]]:
    with gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", strict=True))


def parse_annotated_number(value: str) -> tuple[str, float | None]:
    raw = value.strip()
    if not raw:
        return "", None
    match = ANNOTATED_NUMBER.fullmatch(raw)
    if match is None:
        return raw, None
    number = float(match.group("score"))
    return raw, number if math.isfinite(number) else None


def unique_value(values: Iterable[str]) -> tuple[str, str]:
    unique = sorted({value.strip() for value in values if value.strip()})
    if not unique:
        return "", "UNSUPPORTED_OR_MISSING"
    if len(unique) > 1:
        return ";".join(unique), "AMBIGUOUS_MULTIMATCH"
    return unique[0], "EXACT_SINGLE_VALUE"


def consequence_lookup(config: Mapping[str, object]) -> dict[str, tuple[str, str]]:
    groups = config.get("consequence_severity")
    if not isinstance(groups, dict):
        raise CP06Error("consequence_config_missing")
    lookup: dict[str, tuple[str, str]] = {}
    group_values = {
        "score_4_high": ("HIGH", "4"),
        "score_3_moderate": ("MODERATE", "3"),
        "score_2_low": ("LOW", "2"),
        "score_1_modifier": ("MODIFIER", "1"),
    }
    for group, score in group_values.items():
        labels = groups.get(group)
        if not isinstance(labels, list) or any(not isinstance(label, str) for label in labels):
            raise CP06Error("consequence_config_invalid")
        for label in labels:
            if label in lookup:
                raise CP06Error("consequence_label_duplicate")
            lookup[label] = score
    return lookup


def read_maf_source_rows(path: Path, source_rows: set[int]) -> dict[int, dict[str, str]]:
    found: dict[int, dict[str, str]] = {}
    header: list[str] | None = None
    with path.open("r", encoding="utf-8", errors="strict", newline="") as handle:
        for line_number, raw in enumerate(handle, start=1):
            if raw.startswith("#"):
                continue
            values = next(csv.reader([raw], delimiter="\t", strict=True))
            if header is None:
                header = values
                continue
            if line_number not in source_rows:
                continue
            if len(values) != len(header):
                raise CP06Error("maf_row_width_invalid")
            if line_number in found:
                raise CP06Error("maf_source_row_duplicate")
            found[line_number] = dict(zip(header, values, strict=True))
    if set(found) != source_rows:
        raise CP06Error("maf_source_row_missing")
    return found
