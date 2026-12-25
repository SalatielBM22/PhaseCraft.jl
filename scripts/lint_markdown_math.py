#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""Strict Markdown, GFM MathJax, Table, Link, and Mermaid linter for PhaseCraft.jl.

Scans all git-tracked Markdown files (or explicit paths passed on the CLI) using
Python 3.11+ standard library only and exits non-zero on any violation.
"""

from __future__ import annotations

import re
import subprocess
import sys
import urllib.parse
from dataclasses import dataclass
from pathlib import Path

BOX_DRAWING_CHARS = frozenset("┌┐└┘│─")
WIDE_BOX_MAX_COLS = 88

# LaTeX math commands that should not appear raw inside inline code spans (`...`).
LATEX_MATH_CMD_RE = re.compile(
    r"\\(?:"
    r"omega|Omega|epsilon|varepsilon|gamma|Gamma|tau|alpha|beta|delta|Delta|"
    r"phi|varphi|Phi|theta|Theta|lambda|Lambda|sigma|Sigma|mu|pi|Pi|rho|"
    r"le|leq|ge|geq|lt|gt|ne|neq|equiv|approx|sim|lesssim|gtrsim|"
    r"sum|prod|frac|tfrac|dfrac|sqrt|infty|cdot|times|pm|mp|to|mapsto|"
    r"lvert|rvert|lVert|rVert|lceil|rceil|lfloor|rfloor|"
    r"operatorname|mathbb|mathcal|Re|Im"
    r")(?![A-Za-z])"
)

# Explicit exceptions for literal LaTeX macro / command documentation in backticks.
LATEX_DOC_EXCEPTION_RE = re.compile(
    r"\\(?:PhaseCraft[A-Za-z0-9_]*|newcommand|renewcommand|input|usepackage|begin\{|end\{)"
)

# Windows-like paths or escape documentation (e.g. C:\foo, \n, \t)
WINDOWS_PATH_RE = re.compile(r"[A-Za-z]:\\")

# Trailing relational / assignment operator left dangling before closing `$`.
TRAILING_MATH_OP_RE = re.compile(
    r"(?:\\(?:le|leq|ge|geq|lt|gt|ne|neq|approx|equiv|lesssim|gtrsim|sim)|[<>=])\s*$"
)

# Unescaped `<` followed directly by a letter inside inline math (GFM HTML tag trap).
INLINE_LT_LETTER_RE = re.compile(r"(?<!\\)<[A-Za-z]")

# Non-ASCII math characters that should be proper LaTeX macros inside $...$ / $$...$$.
UNICODE_IN_MATH_CHARS = {
    "°": r"^\circ",
    "−": "-",
    "≤": r"\le",
    "≥": r"\ge",
    "≈": r"\approx",
    "×": r"\times",
}

# GitHub renders "The following macros are not allowed: ..." instead of the formula.
GITHUB_BLOCKED_MACRO_RE = re.compile(r"\\operatorname(?![A-Za-z])")

# Markdown consumes the backslash of `\,` `\{` `\|` ... inside `$...$` / `$$...$$` before MathJax sees it.
MARKDOWN_ESCAPE_IN_MATH_RE = re.compile(r"\\[!-/:-@\[-`{-~]")
MARKDOWN_ESCAPE_REPLACEMENT = {
    r"\{": r"\lbrace",
    r"\}": r"\rbrace",
    r"\,": r"\thinspace",
    r"\|": r"\lVert ... \rVert (or \lvert ... \rvert)",
}

MERMAID_DIRECTIVES = (
    "flowchart",
    "graph",
    "sequenceDiagram",
    "classDiagram",
    "stateDiagram",
    "stateDiagram-v2",
    "erDiagram",
    "gantt",
    "pie",
    "gitGraph",
    "mindmap",
    "timeline",
    "quadrantChart",
    "requirementDiagram",
    "C4Context",
    "xychart-beta",
    "block-beta",
    "architecture-beta",
)

# Matches Mermaid node definitions like `NodeID[label]` where label is not quoted.
MERMAID_RECT_NODE_RE = re.compile(r"\b[A-Za-z_][A-Za-z0-9_]*\[([^\[\]]+)\]")
MERMAID_SPECIAL_LABEL_RE = re.compile(r"[(){}<>;]")

FENCE_OPEN_RE = re.compile(r"^[ ]{0,3}(`{3,}|~{3,})(.*)$")
MD_LINK_RE = re.compile(r"!?\[(?:[^\[\]]|\\\[|\\\])*\]\(([^)]+)\)")


@dataclass(frozen=True)
class Violation:
    path: str
    line: int
    rule: str
    message: str


def repo_root() -> Path:
    res = subprocess.run(
        ["git", "rev-parse", "--show-toplevel"],
        check=True,
        capture_output=True,
        text=True,
    )
    return Path(res.stdout.strip())


def tracked_markdown_files(root: Path) -> list[Path]:
    res = subprocess.run(
        ["git", "-C", str(root), "ls-files", "*.md"],
        check=True,
        capture_output=True,
        text=True,
    )
    files = [root / line.strip() for line in res.stdout.splitlines() if line.strip()]
    return sorted(files)


def extract_code_spans(line: str) -> tuple[str, list[tuple[int, int, str]]]:
    """Return (masked_line, spans) where spans are (start, end, inner_text).

    Implements CommonMark multi-backtick code span matching so `` `a` `` and
    ``` ``a ` b`` ``` are handled without false positives.
    """
    n = len(line)
    i = 0
    out = list(line)
    spans: list[tuple[int, int, str]] = []
    while i < n:
        if line[i] == "`":
            j = i
            while j < n and line[j] == "`":
                j += 1
            tick_len = j - i
            # Find matching closing run of exact length tick_len
            k = j
            found = -1
            while k < n:
                if line[k] == "`":
                    m = k
                    while m < n and line[m] == "`":
                        m += 1
                    if m - k == tick_len:
                        found = k
                        end = m
                        break
                    k = m
                else:
                    k += 1
            if found != -1:
                inner = line[j:found]
                spans.append((i, end, inner))
                for idx in range(i, end):
                    out[idx] = " "
                i = end
            else:
                i = j
        else:
            i += 1
    return "".join(out), spans


def check_github_math(rel_path: str, lineno: int, math_body: str) -> list[Violation]:
    """Constructs that are valid LaTeX but that GitHub blocks or silently alters."""
    violations = [
        Violation(
            rel_path,
            lineno,
            "GITHUB_BLOCKED_MACRO",
            f"GitHub rejects {m.group(0)!r} in math; use '\\mathrm{{...}}' or plain LaTeX",
        )
        for m in GITHUB_BLOCKED_MACRO_RE.finditer(math_body)
    ]
    for m in MARKDOWN_ESCAPE_IN_MATH_RE.finditer(math_body):
        repl = MARKDOWN_ESCAPE_REPLACEMENT.get(m.group(0), "a named macro or a ```math fence")
        violations.append(
            Violation(
                rel_path,
                lineno,
                "MARKDOWN_ESCAPE_IN_MATH",
                f"Markdown strips the backslash of {m.group(0)!r} in math; use {repl}",
            )
        )
    return violations


def find_unescaped_dollars(text: str) -> list[tuple[int, int]]:
    """Return list of (index, count) for runs of unescaped '$' in text."""
    runs: list[tuple[int, int]] = []
    i = 0
    n = len(text)
    while i < n:
        if text[i] == "\\":
            i += 2
            continue
        if text[i] == "$":
            j = i
            while j < n and text[j] == "$":
                j += 1
            runs.append((i, j - i))
            i = j
        else:
            i += 1
    return runs


def count_table_columns(line: str) -> int:
    """Count GFM table columns on a raw (unmasked) line.

    Escaped pipes `\\|` do not split columns; raw `|` do, even inside `$...$` or a
    code span, matching GitHub's GFM parser behavior.
    """
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    # Strip trailing unescaped pipe
    if s.endswith("|"):
        bs = 0
        k = len(s) - 2
        while k >= 0 and s[k] == "\\":
            bs += 1
            k -= 1
        if bs % 2 == 0:
            s = s[:-1]

    pipes = 0
    i = 0
    n = len(s)
    while i < n:
        if s[i] == "\\" and i + 1 < n and s[i + 1] == "|":
            i += 2
            continue
        if s[i] == "|":
            pipes += 1
        i += 1
    return pipes + 1


def is_table_separator(masked_line: str) -> bool:
    s = masked_line.strip()
    if not s.startswith("|"):
        return False
    inner = s.strip("|")
    if not inner:
        return False
    cells = [c.strip() for c in inner.split("|")]
    return all(bool(re.fullmatch(r":?-{1,}:?", c)) for c in cells)


def check_mermaid_block(
    rel_path: str, start_line: int, block_lines: list[tuple[int, str]]
) -> list[Violation]:
    violations: list[Violation] = []
    first_directive: tuple[int, str] | None = None
    for lineno, raw in block_lines:
        stripped = raw.strip()
        if not stripped or stripped.startswith("%%"):
            continue
        first_directive = (lineno, stripped)
        break

    if first_directive is None:
        violations.append(
            Violation(rel_path, start_line, "INVALID_MERMAID", "Empty mermaid code block")
        )
        return violations

    dir_line, dir_text = first_directive
    first_tok = dir_text.split()[0]
    if first_tok not in MERMAID_DIRECTIVES:
        violations.append(
            Violation(
                rel_path,
                dir_line,
                "INVALID_MERMAID",
                f"Invalid or missing Mermaid directive: {first_tok!r}",
            )
        )

    for lineno, raw in block_lines:
        stripped = raw.strip()
        if not stripped or stripped.startswith("%%"):
            continue
        if stripped.count('"') % 2 != 0:
            violations.append(
                Violation(
                    rel_path,
                    lineno,
                    "INVALID_MERMAID",
                    "Unbalanced double quotes in Mermaid line",
                )
            )
        for m in MERMAID_RECT_NODE_RE.finditer(stripped):
            label = m.group(1).strip()
            # Skip already-quoted labels or Mermaid special bracket shapes like `([...])`, `[/.../]`
            if label.startswith('"') and label.endswith('"'):
                continue
            if (label.startswith("(") and label.endswith(")")) or (
                label.startswith("/") and label.endswith("/")
            ) or (label.startswith("\\") and label.endswith("\\")):
                continue
            if MERMAID_SPECIAL_LABEL_RE.search(label):
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "INVALID_MERMAID",
                        f"Unquoted Mermaid node label contains special characters: [{label}]",
                    )
                )
    return violations


def check_relative_links(
    root: Path, file_path: Path, rel_path: str, lineno: int, masked_line: str
) -> list[Violation]:
    violations: list[Violation] = []
    for m in MD_LINK_RE.finditer(masked_line):
        raw_target = m.group(1).strip()
        if not raw_target:
            continue
        # Strip optional title: target "title" or target 'title'
        if raw_target.startswith("<") and ">" in raw_target:
            target = raw_target[1 : raw_target.index(">")].strip()
        else:
            target = raw_target.split()[0]
        if (
            target.startswith(("http://", "https://", "mailto:", "ftp://", "#"))
            or "://" in target
        ):
            continue
        path_part = target.split("#", 1)[0].split("?", 1)[0]
        if not path_part:
            continue
        path_part = urllib.parse.unquote(path_part)
        resolved = (file_path.parent / path_part).resolve()
        try:
            resolved.relative_to(root.resolve())
        except ValueError:
            violations.append(
                Violation(
                    rel_path,
                    lineno,
                    "BROKEN_RELATIVE_LINK",
                    f"Relative link escapes repository root: {target!r}",
                )
            )
            continue
        if not resolved.exists():
            violations.append(
                Violation(
                    rel_path,
                    lineno,
                    "BROKEN_RELATIVE_LINK",
                    f"Broken relative link target: {target!r}",
                )
            )
    return violations


def lint_file(root: Path, file_path: Path) -> list[Violation]:
    rel_path = file_path.relative_to(root).as_posix()
    text = file_path.read_text(encoding="utf-8")
    lines = text.splitlines()
    violations: list[Violation] = []

    in_fence = False
    fence_char = ""
    fence_len = 0
    fence_lang = ""
    fence_start_line = 0
    mermaid_lines: list[tuple[int, str]] = []

    in_display_math = False
    display_math_start = 0

    # Active table block: list of (lineno, col_count, is_sep)
    table_rows: list[tuple[int, int, bool]] = []

    def flush_table() -> None:
        nonlocal table_rows
        if len(table_rows) >= 2 and any(is_sep for _, _, is_sep in table_rows):
            expected = table_rows[0][1]
            for r_line, r_cols, _ in table_rows[1:]:
                if r_cols != expected:
                    violations.append(
                        Violation(
                            rel_path,
                            r_line,
                            "TABLE_COL_MISMATCH",
                            f"Table row has {r_cols} columns; header has {expected} columns",
                        )
                    )
        table_rows = []

    for idx, line in enumerate(lines):
        lineno = idx + 1

        # Rule 6b: Wide ASCII boxes (> 88 cols with box-drawing characters) anywhere in file.
        if len(line) > WIDE_BOX_MAX_COLS and any(ch in BOX_DRAWING_CHARS for ch in line):
            violations.append(
                Violation(
                    rel_path,
                    lineno,
                    "WIDE_ASCII_BOX",
                    f"Wide ASCII box line ({len(line)} > {WIDE_BOX_MAX_COLS} cols); migrate to Mermaid or compact diagram",
                )
            )

        if in_fence:
            close_re = re.compile(rf"^[ ]{{0,3}}{re.escape(fence_char)}{{{fence_len},}}[ \t]*$")
            if close_re.match(line):
                if fence_lang == "mermaid":
                    violations.extend(
                        check_mermaid_block(rel_path, fence_start_line, mermaid_lines)
                    )
                in_fence = False
                fence_char = ""
                fence_len = 0
                fence_lang = ""
                mermaid_lines = []
            elif fence_lang == "mermaid":
                mermaid_lines.append((lineno, line))
            continue

        # Check for code fence opening (outside display math)
        if not in_display_math:
            m_fence = FENCE_OPEN_RE.match(line)
            if m_fence:
                flush_table()
                token = m_fence.group(1)
                info = m_fence.group(2).strip()
                # CommonMark: backtick info strings cannot contain backticks
                if token[0] == "`" and "`" in info:
                    pass
                else:
                    in_fence = True
                    fence_char = token[0]
                    fence_len = len(token)
                    fence_lang = info.split()[0].lower() if info else ""
                    fence_start_line = lineno
                    mermaid_lines = []
                    continue

        # Literal TAB outside code fences
        if "\t" in line:
            violations.append(
                Violation(
                    rel_path,
                    lineno,
                    "INLINE_MATH_SYNTAX",
                    "Literal TAB character outside code fence",
                )
            )

        # Display math block handling (`$$` on its own line)
        if in_display_math:
            if line.strip() == "$$":
                # Closing display math: require blank line after or EOF
                if idx + 1 < len(lines) and lines[idx + 1].strip() != "":
                    violations.append(
                        Violation(
                            rel_path,
                            lineno,
                            "MALFORMED_DISPLAY_MATH",
                            "Closing '$$' must be followed by a blank line or EOF",
                        )
                    )
                in_display_math = False
            else:
                violations.extend(check_github_math(rel_path, lineno, line))
                for ch, repl in UNICODE_IN_MATH_CHARS.items():
                    if ch in line:
                        violations.append(
                            Violation(
                                rel_path,
                                lineno,
                                "INLINE_MATH_SYNTAX",
                                f"Unicode symbol {ch!r} inside display math; use LaTeX {repl!r}",
                            )
                        )
            continue

        if line.strip() == "$$":
            flush_table()
            if idx > 0 and lines[idx - 1].strip() != "":
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "MALFORMED_DISPLAY_MATH",
                        "Opening '$$' must be preceded by a blank line or BOF",
                    )
                )
            in_display_math = True
            display_math_start = lineno
            continue

        # Mask inline code spans before inspecting Markdown/Math syntax
        masked, code_spans = extract_code_spans(line)

        # Rule 4: LaTeX math commands inside backticks
        for _, _, inner in code_spans:
            if LATEX_DOC_EXCEPTION_RE.search(inner) or WINDOWS_PATH_RE.search(inner):
                continue
            m_cmd = LATEX_MATH_CMD_RE.search(inner)
            if m_cmd:
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "LATEX_IN_BACKTICKS",
                        f"LaTeX math command {m_cmd.group(0)!r} inside inline code span `{inner}`",
                    )
                )

        # Rule 6c: Relative links
        violations.extend(check_relative_links(root, file_path, rel_path, lineno, masked))

        # Rule 2: Track Markdown table blocks
        is_table_row = masked.lstrip().startswith("|")
        if is_table_row:
            cols = count_table_columns(line)
            table_rows.append((lineno, cols, is_table_separator(masked)))
        else:
            flush_table()

        # Rule 5d: tilde directly adjacent to `$` (`~$`) triggers GFM strikethrough
        if "~$" in masked:
            violations.append(
                Violation(
                    rel_path,
                    lineno,
                    "INLINE_MATH_SYNTAX",
                    "Tilde immediately before '$' ('~$') risks GFM strikethrough; use '$\\approx ...$' or 'approx.'",
                )
            )

        # Inspect `$` runs on this line (outside code spans)
        dollar_runs = find_unescaped_dollars(masked)
        has_double_dollar = False
        single_positions: list[int] = []
        for pos, count in dollar_runs:
            if count >= 2:
                has_double_dollar = True
            else:
                single_positions.append(pos)

        if has_double_dollar:
            violations.append(
                Violation(
                    rel_path,
                    lineno,
                    "MALFORMED_DISPLAY_MATH",
                    "Inline or single-line '$$' block detected; use multi-line '$$' on its own lines with blank lines before and after",
                )
            )
            continue

        if len(single_positions) % 2 != 0:
            violations.append(
                Violation(
                    rel_path,
                    lineno,
                    "INLINE_MATH_SYNTAX",
                    f"Odd number of unescaped '$' ({len(single_positions)}) on line",
                )
            )
            continue

        for p_idx in range(0, len(single_positions), 2):
            start_d = single_positions[p_idx]
            end_d = single_positions[p_idx + 1]
            # Extract original text between start_d and end_d (using masked so code spans aren't mixed)
            math_body = masked[start_d + 1 : end_d]

            if not math_body:
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "INLINE_MATH_SYNTAX",
                        "Empty inline math span '$$'",
                    )
                )
                continue

            if math_body[0] == " " or math_body[-1] == " ":
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "INLINE_MATH_SYNTAX",
                        f"Whitespace adjacent to '$' delimiter in '${math_body}$'",
                    )
                )

            if INLINE_LT_LETTER_RE.search(math_body):
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "INLINE_MATH_SYNTAX",
                        f"'<' immediately followed by letter in '${math_body}$'; add space or use '\\lt'",
                    )
                )

            if TRAILING_MATH_OP_RE.search(math_body):
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "INLINE_MATH_SYNTAX",
                        f"Dangling trailing operator inside inline math '${math_body}$'",
                    )
                )

            violations.extend(check_github_math(rel_path, lineno, math_body))

            for ch, repl in UNICODE_IN_MATH_CHARS.items():
                if ch in math_body:
                    violations.append(
                        Violation(
                            rel_path,
                            lineno,
                            "INLINE_MATH_SYNTAX",
                            f"Unicode symbol {ch!r} inside inline math '${math_body}$'; use LaTeX {repl!r}",
                        )
                    )

            # Rule 5e: GitHub cmark-gfm rejects an opening '$' immediately after '-', '–', or '—'
            # (e.g. 'high-$Q$', 'Nyquist-$M$', '$8N$–$16N$', 'Reweighted-$L_1$')
            if start_d > 0 and masked[start_d - 1] in ("-", "\u2013", "\u2014"):
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "GFM_DASH_BEFORE_DOLLAR",
                        f"Opening '$' immediately after {masked[start_d - 1]!r} in '${math_body}$' fails on GitHub GFM; add a space or use '\\text{{--}}' inside one math span",
                    )
                )

            # Rule 5f: GitHub cmark-gfm rejects '($...)$)' where inline math ending in ')' is wrapped directly in '(...)'
            if (
                start_d > 0
                and masked[start_d - 1] == "("
                and end_d + 1 < len(masked)
                and masked[end_d + 1] == ")"
                and math_body.endswith(")")
            ):
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "GFM_DOUBLE_CLOSE_PAREN_MATH",
                        f"Inline math ending in ')' wrapped directly in '(${math_body}$)' fails on GitHub GFM; remove outer parentheses or use $`...`$",
                    )
                )

            # Rule 1: raw pipe inside `$...$` in a Markdown table row
            if is_table_row and re.search(r"(?<!\\)\|", math_body):
                violations.append(
                    Violation(
                        rel_path,
                        lineno,
                        "GFM_TABLE_PIPE_IN_MATH",
                        f"Raw '|' inside table math '${math_body}$'; use '\\lvert ... \\rvert' or '\\lVert ... \\rVert'",
                    )
                )

    flush_table()

    if in_fence:
        violations.append(
            Violation(
                rel_path,
                fence_start_line,
                "UNCLOSED_FENCE",
                "Code fence opened here is never closed",
            )
        )

    if in_display_math:
        violations.append(
            Violation(
                rel_path,
                display_math_start,
                "MALFORMED_DISPLAY_MATH",
                "Display math block opened here is never closed",
            )
        )

    return violations


def main(argv: list[str]) -> int:
    root = repo_root()
    if len(argv) > 1:
        files = [Path(arg).resolve() for arg in argv[1:]]
    else:
        files = tracked_markdown_files(root)

    all_violations: list[Violation] = []
    for f in files:
        all_violations.extend(lint_file(root, f))

    if all_violations:
        for v in all_violations:
            print(f"{v.path}:{v.line}: [{v.rule}] {v.message}", file=sys.stderr)
        print(
            f"\nMarkdown/MathJax lint failed: {len(all_violations)} issue(s) across {len(files)} file(s).",
            file=sys.stderr,
        )
        return 1

    print(f"Markdown/MathJax lint passed: 0 issues across {len(files)} file(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
