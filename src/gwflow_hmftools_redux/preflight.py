"""Standalone header checks embedded in the tracked computation command."""

import subprocess
import sys
from pathlib import Path


def _records(text, record):
    for line in text.splitlines():
        kind, *fields = line.split("\t")
        if kind == record:
            yield dict(field.split(":", 1) for field in fields)


def _sequences(text, source):
    sequences = {}
    for fields in _records(text, "@SQ"):
        name = fields.get("SN")
        length = fields.get("LN", "")
        if not name or not length.isdecimal() or int(length) < 1 or name in sequences:
            raise ValueError(f"{source}: invalid or duplicate @SQ record for {name!r}")
        sequences[name] = (int(length), fields.get("M5"))
    if not sequences:
        raise ValueError(f"{source}: missing @SQ records")
    return sequences


def check_headers(dictionary, header, sample_name):
    reference = _sequences(dictionary, "reference.dict")
    standard = {str(n) for n in range(1, 23)} | {"X", "Y"}
    for name in reference:
        if name in standard or name in {"MT", "M", "chrMT"}:
            expected = f"chr{name}" if name in standard else "chrM"
            raise ValueError(f"reference.dict: GRCh38 expects {expected!r} instead of {name!r}")

    for name, (length, checksum) in _sequences(header, "input.cram").items():
        if name not in reference:
            raise ValueError(f"input.cram: contig {name!r} is missing from reference.dict")
        ref_length, ref_checksum = reference[name]
        if length != ref_length:
            raise ValueError(f"{name}: CRAM LN {length} differs from reference LN {ref_length}")
        if checksum and ref_checksum and checksum.lower() != ref_checksum.lower():
            raise ValueError(f"{name}: CRAM M5 differs from reference M5")

    groups = list(_records(header, "@RG"))
    if not groups:
        raise ValueError("input.cram: missing @RG records")
    for group in groups:
        if group.get("SM") != sample_name:
            raise ValueError(f"input.cram: @RG {group.get('ID')!r} has SM {group.get('SM')!r}, "
                             f"expected {sample_name!r}")


if __name__ == "__main__":
    header = subprocess.check_output(["samtools", "view", "-H", "--no-PG", "input.cram"], text=True)
    try:
        check_headers(Path("reference.dict").read_text(), header, sys.argv[1])
    except ValueError as error:
        sys.exit(f"REDUX input check failed: {error}")
