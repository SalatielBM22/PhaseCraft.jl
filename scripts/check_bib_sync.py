#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""Synchronization and integrity checker for docs/references/phasecraft.bib
against docs/references/bibliography.md, and of author-year citations in the docs, `src/` and `test/`.

A pointer into a source ("Theorem 4.1", "§5.1") is accepted only if docs/references/provenance.csv says that its text
was read.

Pure Python 3.11+ standard library. Exits non-zero on any drift or malformed BibTeX.
"""

from __future__ import annotations

import csv
import re
import subprocess
import sys
import unicodedata
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MD_PATH = ROOT / "docs" / "references" / "bibliography.md"
BIB_PATH = ROOT / "docs" / "references" / "phasecraft.bib"

PROVENANCE_PATH = ROOT / "docs" / "references" / "provenance.csv"
MAX_ENTRIES = 40

ENTRY_START_RE = re.compile(r"^\s*@([A-Za-z]+)\s*\{\s*([^,\s]+)\s*,", re.MULTILINE)
FIELD_RE = re.compile(r"[ \t\r\n,]*([A-Za-z_][A-Za-z0-9_-]*)\s*=\s*")
MD_DOI_RE = re.compile(r"DOI\s+\[?`([^`]+)`")
LATEX_CMD_RE = re.compile(r"\\[a-zA-Z]+")
TOKEN_RE = re.compile(r"[a-z0-9]{3,}")
STOP_WORDS = {"the", "and", "for", "with", "from", "using", "via", "into", "based", "over"}


# Author-year citations in prose: "Filip (2016)", "(Wu, Boyd & Vandenberghe, 1996)", "Jiang et al., 2026".
# A capital inside a name ("McBride", "D'Appolito") belongs to it.
_WORD = r"[A-ZÀ-Ž][a-zß-ž'’]+(?:[A-ZÀ-Ž][a-zß-ž]+)?"
_NAME = rf"{_WORD}(?:-{_WORD})*"
CITATION_RE = re.compile(
    rf"(?<![\w`./-])({_NAME})((?:(?:, | & |, & |, and | and |–){_NAME})*)(?: et al\.|, (?:[A-Z]\. ?)+(?<! ))?,? \(?((?:18|19|20)\d\d)(?!\d| Hz)"
)
NOT_AUTHORS = {"edition", "schema", "draft", "rust"}  # "Edition 2024", "Draft 2020-12", ...


# What an entry of provenance.csv may say about how far a source was read; only the first three allow a pointer into it.
TEXT_READ = {"fulltext_verified", "book_checked", "standard_checked"}
ACCESS_LEVELS = TEXT_READ | {"abstract_only"}
POINTER_RE = re.compile(
    r"(?i:§+|\b(?:Eqs?|Eqn|Thm|Ch|Sec|Alg|Fig|Prop|Cor|App|Tab|Def)\.|"
    r"\b(?:Equation|Theorem|Lemma|Chapter|Section|Algorithm|Table|Figure|Proposition|Corollary|Clause|Annex|Appendix)s?)"
    r"\s*\(?(?:\d[\d.]*\d|\d|[IVX]+\b|[A-H]\b)"
)
STANDARD_RES = {
    "abnt2014nbr5891": re.compile(r"NBR 5891"),
    "abnt2024nbr14724": re.compile(r"NBR 14724"),
    "ieee2018std1800": re.compile(r"(?:Std|IEEE) 1800"),
    "ieee2019std754": re.compile(r"(?:Std|IEEE)[ -]754"),
    "itur2023bs1770": re.compile(r"BS\.1770"),
    "jcgm2008gum": re.compile(r"JCGM 100"),
}


def _fold(text: str) -> str:
    text = unicodedata.normalize("NFKD", text).replace("’", "'")
    return "".join(c for c in text if not unicodedata.combining(c)).lower()


def pointer_errors(line: str, cited: list[tuple[int, int, str]], levels: dict[str, str]) -> list[str]:
    """Pointers in `line` whose nearest citation, `(start, end, key)`, is a source that was not read in full.

    shortcut: a pointer and its citation must share a line and be at most 80 characters apart; parse paragraphs if
    pointers ever get wrapped away from their source.
    """
    errors: list[str] = []
    for p in POINTER_RE.finditer(line):
        near = [(max(start - p.end(), p.start() - end, 0), key) for start, end, key in cited]
        distance, key = min(near, default=(81, ""))
        if distance <= 80 and levels.get(key) not in TEXT_READ:
            errors.append(f"'{p.group(0)}' points into '{key}', which is {levels.get(key, 'not in provenance.csv')}")
    return errors


def self_check() -> None:
    levels = {"higham2002accuracy": "abstract_only"}
    for text in ("Higham (2002, lemma 3.5)", "Higham, N. J. (2002), Lemma 3.5", "Eq. (3.4) of Higham (2002)"):
        m = CITATION_RE.search(text)
        assert m and pointer_errors(text, [(m.start(), m.end(), "higham2002accuracy")], levels), f"a pointer escapes in: {text}"


def check_citations(
    root: Path, md_items: list[str], md_keys: dict[int, str], levels: dict[str, str]
) -> tuple[int, list[str]]:
    """Every author-year citation in tracked Markdown, `src/` and `test/` must have a bibliography.md entry."""
    folded = [_fold(item) for item in md_items]
    listed = subprocess.run(
        ["git", "-C", str(root), "ls-files", "*.md", "src/*.jl", "test/*.jl", "examples/*.toml"], check=True, capture_output=True, text=True
    ).stdout.split()
    count = 0
    errors: list[str] = []
    for rel in listed:
        if root / rel == MD_PATH:
            continue
        for lineno, line in enumerate((root / rel).read_text(encoding="utf-8").splitlines(), 1):
            cited = [(m.start(), m.end(), key) for key, rx in STANDARD_RES.items() for m in rx.finditer(line)]
            for m in CITATION_RE.finditer(line):
                names = [_fold(n) for n in re.findall(_NAME, m.group(1) + m.group(2))]
                if names[-1] in NOT_AUTHORS:
                    continue
                count += 1
                # Two trailing names suffice: prose such as "Linear Programming, Baran, 2010" may precede them.
                # An eponym such as "Linkwitz-Riley (1976)" needs only one of its parts.
                parts = ["|".join(re.escape(p) for p in n.split("-")) for n in names[-2:]]
                hits = [
                    i
                    for i, item in enumerate(folded)
                    if m.group(3) in item and all(re.search(rf"\b(?:{p})(?!\w)", item) for p in parts)
                ]
                if not hits:
                    errors.append(f"{rel}:{lineno}: citation '{m.group(0)}' has no entry in {MD_PATH.name}")
                cited += [(m.start(), m.end(), md_keys.get(i, "")) for i in hits]
            errors += [f"{rel}:{lineno}: {e}" for e in pointer_errors(line, cited, levels)]
    return count, errors


def read_provenance(path: Path, bib_keys: set[str]) -> tuple[dict[str, str], list[str]]:
    """Access level of every bibliography entry; the two files must list the same keys."""
    with path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    levels = {row["bib_key"]: row["access_level"] for row in rows}
    errors = [f"{path.name}: unknown access level '{v}' for '{k}'" for k, v in levels.items() if v not in ACCESS_LEVELS]
    errors += [f"{path.name}: '{k}' is missing" for k in sorted(bib_keys - levels.keys())]
    errors += [f"{path.name}: '{k}' is not in {BIB_PATH.name}" for k in sorted(levels.keys() - bib_keys)]
    if len(levels) != len(rows):
        errors.append(f"{path.name}: a key is listed twice")
    return levels, errors


def _norm_tokens(text: str) -> set[str]:
    clean = LATEX_CMD_RE.sub(" ", text).replace("{", " ").replace("}", " ").lower()
    return {t for t in TOKEN_RE.findall(clean) if t not in STOP_WORDS}


def _match_bib_to_md(entries: list[dict[str, object]], md_items: list[str]) -> tuple[dict[int, int], list[str]]:
    """Match each BibTeX entry index to a unique bullet line index in bibliography.md (DOI first, then author+title)."""
    errors: list[str] = []
    doi_to_md: dict[str, int] = {}
    for mi, ln in enumerate(md_items):
        m = MD_DOI_RE.search(ln)
        if m:
            doi_to_md[m.group(1).strip()] = mi

    matched: dict[int, int] = {}
    used_md: set[int] = set()
    for ei, ent in enumerate(entries):
        fields = ent["fields"]
        assert isinstance(fields, dict)
        doi = fields.get("doi", "").strip()
        if doi and doi in doi_to_md:
            mi = doi_to_md[doi]
            matched[ei] = mi
            used_md.add(mi)

    md_toks = [_norm_tokens(ln) for ln in md_items]
    for ei, ent in enumerate(entries):
        if ei in matched:
            continue
        fields = ent["fields"]
        assert isinstance(fields, dict)
        who = fields.get("author") or fields.get("organization") or fields.get("editor") or ""
        title_toks = _norm_tokens(fields.get("title", ""))
        who_toks = _norm_tokens(who)
        target = title_toks | who_toks
        best_mi, best_score = -1, 0.0
        for mi in range(len(md_items)):
            if mi in used_md:
                continue
            ov = len(target & md_toks[mi])
            t_ov = len(title_toks & md_toks[mi])
            w_ov = len(who_toks & md_toks[mi])
            score = (ov / max(len(target), 1)) + (0.2 if title_toks and t_ov == len(title_toks) else 0.0) + (0.15 if w_ov else 0.0)
            if score > best_score:
                best_score, best_mi = score, mi
        if best_mi >= 0 and best_score >= 0.45:
            matched[ei] = best_mi
            used_md.add(best_mi)
        else:
            errors.append(f"{BIB_PATH.name}:{ent['line']}: Could not match entry '{ent['key']}' to a bibliography.md bullet")
    return matched, errors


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
    self_check()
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

    # Verify year parity between each phasecraft.bib entry and its matching bibliography.md bullet
    matched, match_errors = _match_bib_to_md(entries, md_items)
    errors.extend(match_errors)
    year_checks = 0
    for ei, mi in matched.items():
        ent = entries[ei]
        fields = ent["fields"]
        assert isinstance(fields, dict)
        bib_year_raw = fields.get("year", "").strip()
        years = re.findall(r"\d{4}", bib_year_raw)
        if not years:
            continue
        md_line = md_items[mi]
        year_checks += 1
        missing_yrs = [y for y in years if not re.search(rf"(?<!\d){re.escape(y)}(?!\d)", md_line)]
        if missing_yrs:
            errors.append(
                f"{BIB_PATH.name}:{ent['line']}: Entry '{ent['key']}' year(s) {missing_yrs} "
                f"(from year={{{bib_year_raw}}}) missing in bibliography.md line: {md_line[:90]}"
            )

    if len(entries) > MAX_ENTRIES:
        errors.append(f"{BIB_PATH.name}: {len(entries)} entries, more than the {MAX_ENTRIES} this project keeps read and defensible")
    levels, provenance_errors = read_provenance(PROVENANCE_PATH, set(seen_keys))
    errors.extend(provenance_errors)
    md_keys = {mi: str(entries[ei]["key"]) for ei, mi in matched.items()}
    n_citations, citation_errors = check_citations(ROOT, md_items, md_keys, levels)
    errors.extend(citation_errors)

    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1

    print(
        f"Bibliography sync passed: {len(entries)} entries, {len(bib_dois)} DOIs, {year_checks} year checks matched 1-to-1 with 0 drift; "
        f"{n_citations} author-year citations resolved; "
        f"{sum(v in TEXT_READ for v in levels.values())} sources read in full, {sum(v not in TEXT_READ for v in levels.values())} by abstract only."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
