#!/usr/bin/env python3
"""Expose only the pinned public shape enumerator, without linking zkm-prover."""
import hashlib
import sys
from pathlib import Path

SOURCE_BLOB = "6146d7c98e4655991ea831000366739256328027"
GENERATED_BLOB = "01bd791ca1b699a8b428195cf2f8ad0d0c40724f"
HEADER = (
    "// Generated from ProjectZKM/Ziren crates/prover/src/shapes.rs at\n"
    "// d991994cb289fa335270f2b8f214132ddc1bc5f8 (MIT OR Apache-2.0).\n"
    "// Only the enum return wrapper is removed; the enumeration is unchanged.\n"
    "use std::collections::BTreeSet;\n"
    "use p3_koala_bear::KoalaBear;\n"
    "use zkm_pcs::shape::OrderedShape;\n\n"
)


def blob_id(data: bytes) -> str:
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def unique(text: str, marker: str) -> int:
    if text.count(marker) != 1:
        raise ValueError(f"Missing or repeated source marker: {marker}")
    return text.index(marker)


def adapt(text: str) -> str:
    h0 = unique(text, "pub type CoreMachine = zkm_pcs::StarkMachine<")
    h1 = unique(text, "/// Which prover sets a program's key up:")
    f0 = unique(text, "    pub fn generate_normalize(machine: &CoreMachine) -> Vec<Self> {")
    f1 = unique(text, "    /// The class of a real core shard at `rows`")
    if not h0 < h1 < f0 < f1:
        raise ValueError("Unexpected upstream source order")
    body = "\n".join(line[4:] if line.startswith("    ") else line
                     for line in text[f0:f1].split("\n"))
    before = "out.push(Self::Normalize(OrderedShape { inner: rows }));"
    if body.count(before) != 1 or body.count("-> Vec<Self>") != 1:
        raise ValueError("Unexpected enum adapter boundary")
    body = body.replace("-> Vec<Self>", "-> Vec<OrderedShape>")
    body = body.replace(before, "out.push(OrderedShape { inner: rows });")
    if "Self::" in body or "Vec<Self>" in body:
        raise ValueError("Unexpected remaining enum references")
    return HEADER + text[h0:h1] + body


def install_exact(path: Path, data: bytes) -> None:
    if path.is_symlink():
        raise ValueError("Unexpected symlink at generated source path")
    if path.exists():
        if not path.is_file() or path.read_bytes() != data:
            raise ValueError("Existing generated source differs; refusing to overwrite")
        return
    with path.open("xb") as output:
        output.write(data)


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit("usage: extract_normalize.py SOURCE DESTINATION")
    source, destination = map(Path, sys.argv[1:])
    data = source.read_bytes()
    if blob_id(data) != SOURCE_BLOB:
        raise SystemExit("Unexpected upstream shape enumerator blob")
    result = adapt(data.decode("utf-8")).encode("utf-8")
    if blob_id(result) != GENERATED_BLOB:
        raise SystemExit("Unexpected generated shape enumerator blob")
    install_exact(destination, result)
    print(f"Verified extracted normalize enumerator: {GENERATED_BLOB}")


if __name__ == "__main__":
    main()
