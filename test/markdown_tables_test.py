#!/usr/bin/env python3
"""Guard the repository Markdown tables against unescaped pipe characters.

GFM table cells are split on unescaped `|` even inside backtick code spans, so
a raw `|` such as `strandedness=forward|reverse` or `` `|` `` silently creates
extra cells and corrupts the table. Pipes inside table cells/code spans must
be escaped as `\\|` in the Markdown source.
"""
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent.parent
FILES = ("README.md", "PORTING.md")


def split_cells(row: str) -> list[str]:
    cells: list[str] = []
    cur: list[str] = []
    i = 0
    while i < len(row):
        ch = row[i]
        if ch == "\\" and i + 1 < len(row):
            cur.append(ch)
            cur.append(row[i + 1])
            i += 2
            continue
        if ch == "|":
            cells.append("".join(cur))
            cur = []
            i += 1
            continue
        cur.append(ch)
        i += 1
    cells.append("".join(cur))
    return cells


def row_cells(line: str) -> list[str]:
    row = line.strip()
    if row.startswith("|"):
        row = row[1:]
    if row.endswith("|") and not row.endswith("\\|"):
        row = row[:-1]
    return split_cells(row)


def check_file(path: Path) -> list[str]:
    errors: list[str] = []
    lines = path.read_text(encoding="utf-8").splitlines()
    in_fence = False
    block: list[tuple[int, str]] = []

    def validate(rows: list[tuple[int, str]]) -> None:
        if not rows:
            return
        counts = []
        for lineno, line in rows:
            cells = row_cells(line)
            counts.append(len(cells))
            for span in re.findall(r"`[^`\n]*`", line):
                if re.search(r"(?<!\\)\|", span[1:-1]):
                    errors.append(
                        f"{path.name}:{lineno}: unescaped '|' in code span {span!r}; "
                        "escape it as '\\|' inside Markdown tables"
                    )
        if len(set(counts)) > 1:
            errors.append(
                f"{path.name}:{rows[0][0]}: inconsistent table cell counts "
                f"{counts} (unescaped '|' inside a cell?)"
            )

    for lineno, line in enumerate(lines, 1):
        stripped = line.lstrip()
        if stripped.startswith("```"):
            validate(block)
            block = []
            in_fence = not in_fence
            continue
        if not in_fence and line.startswith("|"):
            block.append((lineno, line))
        else:
            validate(block)
            block = []
    validate(block)
    return errors


def main() -> int:
    errors: list[str] = []
    for name in FILES:
        errors.extend(check_file(ROOT / name))
    if errors:
        for err in errors:
            print(f"FAIL: {err}", file=sys.stderr)
        return 1
    print(f"PASS: Markdown table checks ({', '.join(FILES)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
