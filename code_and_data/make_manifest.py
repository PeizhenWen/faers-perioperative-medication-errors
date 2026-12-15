#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_manifest.py — write DEPOSIT_MANIFEST.md: a file-level SHA-256 manifest of the code + frozen
artifacts in the code and data repository. Deterministic; excludes rendered binaries and itself so the
manifest is stable across re-renders."""
import os, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
INCLUDE_EXT = {".py", ".md", ".csv", ".json", ".bib", ".csl", ".ris", ".txt", ".typ"}
EXCLUDE = {"DEPOSIT_MANIFEST.md"}

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

def main():
    rows = []
    for name in sorted(os.listdir(HERE)):
        p = os.path.join(HERE, name)
        if not os.path.isfile(p) or name in EXCLUDE:
            continue
        if os.path.splitext(name)[1].lower() not in INCLUDE_EXT:
            continue
        rows.append((name, os.path.getsize(p), sha256(p)))
    lines = [
        "# Deposit manifest (SHA-256)",
        "",
        "File-level SHA-256 checksums of the code and frozen artifacts deposited for this study.",
        "Rendered binaries (`.docx`/`.pdf`) are intentionally excluded — they are regenerated from the",
        "sources listed here. Regenerate this manifest with `python make_manifest.py`.",
        "",
        f"Files: {len(rows)}",
        "",
        "| File | Bytes | SHA-256 |",
        "| --- | ---: | --- |",
    ]
    for name, size, digest in rows:
        lines.append(f"| `{name}` | {size} | `{digest}` |")
    out = os.path.join(HERE, "DEPOSIT_MANIFEST.md")
    open(out, "w").write("\n".join(lines) + "\n")
    print(f"wrote {out} ({len(rows)} files)")

if __name__ == "__main__":
    main()
