"""Fail-closed data-path policy shared by CP00 and CP01."""

from __future__ import annotations

from pathlib import PurePosixPath
from urllib.parse import parse_qsl, urlsplit

FORBIDDEN_SUFFIXES = frozenset(
    {
        ".bam",
        ".cram",
        ".fastq",
        ".fq",
        ".sra",
        ".key",
        ".pem",
        ".token",
    }
)
FORBIDDEN_COMPONENT_PREFIXES = (
    "controlled",
    "credential",
    "ega",
    "protected",
    "secret",
)
FORBIDDEN_QUERY_KEYS = frozenset(
    {"access_token", "api_key", "authorization", "cookie", "password", "token"}
)


def assert_open_only_path(path: str) -> None:
    """Reject path names that indicate a forbidden payload class."""

    if not path or path != path.strip() or "\x00" in path:
        raise ValueError("invalid_local_path")
    parsed = PurePosixPath(path.lower())
    if parsed.is_absolute() or any(part in {"", ".", ".."} for part in parsed.parts):
        raise ValueError("invalid_local_path")
    suffixes = set(parsed.suffixes)
    if suffixes & FORBIDDEN_SUFFIXES:
        raise ValueError("forbidden_payload_class")
    for part in parsed.parts:
        if any(part.startswith(prefix) for prefix in FORBIDDEN_COMPONENT_PREFIXES):
            raise ValueError("forbidden_payload_class")


def assert_open_source_url(url: str, *, allowed_hosts: frozenset[str]) -> None:
    """Require a credential-free HTTPS URL on an exact official-host allowlist."""

    parsed = urlsplit(url)
    if parsed.scheme != "https" or not parsed.hostname or parsed.hostname not in allowed_hosts:
        raise ValueError("unapproved_source_url")
    if parsed.username is not None or parsed.password is not None or parsed.fragment:
        raise ValueError("credential_or_fragment_in_source_url")
    query_keys = {key.lower() for key, _ in parse_qsl(parsed.query, keep_blank_values=True)}
    if query_keys & FORBIDDEN_QUERY_KEYS:
        raise ValueError("credential_in_source_url")
