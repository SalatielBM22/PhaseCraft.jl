#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""Synchronization and integrity checker for docs/references/phasecraft.bib
against docs/references/bibliography.md.

Pure Python 3.11+ standard library. Exits non-zero on any drift or malformed BibTeX.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MD_PATH = ROOT / "docs" / "references" / "bibliography.md"
BIB_PATH = ROOT / "docs" / "references" / "phasecraft.bib"

ENTRY_START_RE = re.compile(r"^\s*@([A-Za-z]+)\s*\{\s*([^,\s]+)\s*,", re.MULTILINE)
FIELD_RE = re.compile(r"[ \t\r\n,]*([A-Za-z_][A-Za-z0-9_-]*)\s*=\s*")
MD_DOI_RE = re.compile(r"DOI\s+`([^`]+)`")


def parse_bib_entries(text: str) -> tuple[list[dict[str, object]], list[str]]:
    errors: list[str] = []
    entries: list[dict[str, object]] = []
    pos = 0
    n = len(text)

    while pos < n:
        m = ENTRY_START_RE.search(text, pos)
        if not m:
            break
        etype = m.group(1).lower()
        key = m.group(2).strip()
        start_brace = text.index("{", m.start())
        depth = 0
        i = start_brace
        end_idx = -1
        while i < n:
            ch = text[i]
            if ch == "\\" and i + 1 < n:
                i += 2
                continue
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth == 0:
                    end_idx = i
                    break
            i += 1
        if end_idx == -1:
            line = text.count("\n", 0, m.start()) + 1
            errors.append(f"{BIB_PATH.name}:{line}: Unbalanced braces in entry @{etype}{{{key}}}")
            break

        body = text[m.end() : end_idx]
        fields: dict[str, str] = {}
        fpos = 0
        bn = len(body)
        while fpos < bn:
            fm = FIELD_RE.match(body, fpos)
            if not fm:
                break
            fname = fm.group(1).lower()
            vstart = fm.end()
            while vstart < bn and body[vstart].isspace():
                vstart += 1
            if vstart >= bn:
                break
            if body[vstart] == "{":
                fdepth = 0
                j = vstart
                while j < bn:
                    if body[j] == "\\" and j + 1 < bn:
                        j += 2
                        continue
                    if body[j] == "{":
                        fdepth += 1
                    elif body[j] == "}":
                        fdepth -= 1
                        if fdepth == 0:
                            break
                    j += 1
                val = body[vstart + 1 : j].strip()
                fpos = j + 1
            elif body[vstart] == '"':
                j = vstart + 1
                while j < bn and body[j] != '"':
                    if body[j] == "\\" and j + 1 < bn:
                        j += 2
                        continue
                    j += 1
                val = body[vstart + 1 : j].strip()
                fpos = j + 1
            else:
                j = vstart
                while j < bn and body[j] not in ",\n}":
                    j += 1
                val = body[vstart:j].strip()
                fpos = j
            fields[fname] = val
            while fpos < bn and body[fpos] in " \t\r\n,":
                fpos += 1

        line = text.count("\n", 0, m.start()) + 1
        entries.append({"type": etype, "key": key, "line": line, "fields": fields})
        pos = end_idx + 1

    # Also verify global brace balance ignoring comments
    non_comment = "\n".join(
        ln for ln in text.splitlines() if not ln.lstrip().startswith("%")
    )
    depth = 0
    i = 0
    while i < len(non_comment):
        if non_comment[i] == "\\" and i + 1 < len(non_comment):
            i += 2
            continue
        if non_comment[i] == "{":
            depth += 1
        elif non_comment[i] == "}":
            depth -= 1
            if depth < 0:
                errors.append(f"{BIB_PATH.name}: Extra closing brace '}}' outside entry")
                break
        i += 1
    if depth != 0:
        errors.append(f"{BIB_PATH.name}: Unbalanced global braces (final depth={depth})")

    return entries, errors


def main() -> int:
    errors: list[str] = []
    if not MD_PATH.is_file():
        print(f"ERROR: Missing {MD_PATH}", file=sys.stderr)
        return 1
    if not BIB_PATH.is_file():
        print(f"ERROR: Missing {BIB_PATH}", file=sys.stderr)
        return 1

    md_text = MD_PATH.read_text(encoding="utf-8")
    bib_text = BIB_PATH.read_text(encoding="utf-8")

    md_items = [ln for ln in md_text.splitlines() if ln.startswith("* ")]
    md_dois = set(MD_DOI_RE.findall("\n".join(md_items)))

    entries, parse_errors = parse_bib_entries(bib_text)
    errors.extend(parse_errors)

    seen_keys: dict[str, int] = {}
    bib_dois: set[str] = set()
    for ent in entries:
        key = str(ent["key"])
        line = int(ent["line"])
        fields = ent["fields"]
        assert isinstance(fields, dict)
        if key in seen_keys:
            errors.append(
                f"{BIB_PATH.name}:{line}: Duplicate citation key '{key}' (first seen on line {seen_keys[key]})"
            )
        else:
            seen_keys[key] = line

        if not any(k in fields and fields[k] for k in ("author", "organization", "editor")):
            errors.append(
                f"{BIB_PATH.name}:{line}: Entry '{key}' missing author/organization/editor"
            )
        for req in ("title", "year"):
            if req not in fields or not fields[req]:
                errors.append(
                    f"{BIB_PATH.name}:{line}: Entry '{key}' missing required field '{req}'"
                )
        if "doi" in fields and fields["doi"]:
            bib_dois.add(fields["doi"].strip())

    if len(entries) != len(md_items):
        errors.append(
            f"Entry count mismatch: bibliography.md has {len(md_items)} items, phasecraft.bib has {len(entries)} entries"
        )

    missing_in_bib = sorted(md_dois - bib_dois)
    extra_in_bib = sorted(bib_dois - md_dois)
    if missing_in_bib:
        errors.append(f"DOIs in bibliography.md missing from phasecraft.bib: {missing_in_bib}")
    if extra_in_bib:
        errors.append(f"DOIs in phasecraft.bib not found in bibliography.md: {extra_in_bib}")

    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1

    print(
        f"Bibliography sync passed: {len(entries)} entries, {len(bib_dois)} DOIs matched 1-to-1 with 0 drift."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
