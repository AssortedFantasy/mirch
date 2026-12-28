"""Retain physical source spans. Include bindings are text, never paths."""
from dataclasses import dataclass
import re


@dataclass
class Statement:
    line: int
    end_line: int
    text: str
    scope: str = "deck"
    kind: str = "unknown"
    status: str = "blocked"
    detail: str = ""
    source: str = ""

    def location(self):
        return (self.source + ":" if self.source else "") + str(self.line)

    def mark(self, kind, status, detail):
        self.kind, self.status, self.detail = kind, status, detail


def lines(text, *, titled=False, source=""):
    rows = text.replace("\r\n", "\n").split("\n")
    title = rows[0] if titled else ""
    statements = []
    i = 1 if titled else 0
    while i < len(rows):
        start = i
        code = rows[i].strip(" \t")
        i += 1
        if not code or code.startswith("*"):
            continue
        if not code.startswith((";", "//", "$")):
            while i < len(rows) and rows[i].lstrip(" \t").startswith("+"):
                i += 1
        statements.append(Statement(start + 1, i, "\n".join(rows[start:i]), source=source))
    return title, statements


def _code(row):
    # Keep the original lines for review. Strip deck comments before joining
    # continuations. Quoted or dynamic expressions never translate.
    lines = [re.split(r";|//|(?<!\S)\$", line, 1)[0].strip()
             for line in row.text.split("\n")]
    return " ".join([lines[0]] + [s[1:].strip() for s in lines[1:]]).strip()


def looks_like_library(title, rows):
    # The default title rule is safe to relax only for an initial comment
    # or blank line, with definitions and no standalone deck terminator.
    if title.strip() and not title.lstrip().startswith("*"):
        return False
    def first(sequence):
        return next((words[0].lower() for row in sequence if (words := _code(row).split())), "")
    return first(rows) == ".subckt" and first(reversed(rows)) == ".ends"


def inventory(rows, hierarchy, includes, issues, depth=0):
    """Expand only caller-supplied text, after classifying each directive.

    In particular, a line inside a control block never selects an include.
    Consume each binding once to bound expansion by the total source size.
    """
    for row in rows:
        yield row
        if row.kind != "dependency":
            continue
        match = re.fullmatch(r'\.inc(?:lude)?\s+(?:"([^"]+)"|([^\s"\']+))', _code(row), re.I)
        if not match:
            continue
        name = match[1] or match[2]
        if name not in includes:
            row.detail += " Bind this exact name once with --include NAME=FILE."
            continue
        if depth >= 64:
            row.detail = "Include nesting exceeds 64 levels."
            continue
        row.mark("dependency", "mapped", f"Expand the supplied text for {name} in place.")
        _, nested = lines(includes.pop(name), source=name)
        enclosing = hierarchy.current
        yield from inventory(nested, hierarchy, includes, issues, depth + 1)
        if hierarchy.current is not enclosing:
            issues.append(f"{name} must balance its own .subckt and .ends delimiters.")
