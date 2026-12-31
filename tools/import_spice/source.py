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


def _uncomment(line):
    # Only outside a quoted filename does punctuation start a comment.
    for token in re.finditer(r"""'[^']*'|"[^"]*"|;|//|(?<!\S)\$""", line):
        if token[0] in (";", "//", "$"):
            return line[:token.start()]
    return line


def _code(row):
    # Keep the original lines for review. Strip deck comments before joining
    # continuations. Quoted or dynamic expressions never translate.
    lines = [_uncomment(line).strip() for line in row.text.split("\n")]
    return " ".join([lines[0]] + [s[1:].strip() for s in lines[1:]]).strip()


def looks_like_library(title, rows):
    # The default title rule is safe to relax only for an initial comment
    # or blank line, with definitions and no standalone deck terminator.
    if title.strip() and not title.lstrip().startswith("*"):
        return False
    def first(sequence):
        return next((words[0].lower() for row in sequence if (words := _code(row).split())), "")
    return first(rows) == ".subckt" and first(reversed(rows)) == ".ends"


class Includes:
    """Exact caller bindings. Each may be consumed only once."""

    def __init__(self, bindings):
        self.unused = dict(bindings or {})

    def take(self, name, parents, *, quoted=False):
        if name not in self.unused:
            raise ValueError(f"External dependency {name!r} left unopened. Bind the exact name once "
                             "with --include NAME=FILE or review the directory before --follow-includes.")
        return name, self.unused.pop(name)


def controls(rows, strip_control, issues):
    """Mark a whole block before any include in it can request file access.

    Each input owns its delimiters. A malformed block is never stripped,
    even when an apparent matching delimiter occurs in the next input.
    """
    block = []
    depth = 0
    problem = ""
    for row in rows:
        if not depth and not row.text.lstrip().startswith("."):
            continue
        code = _code(row).lower()
        token = code.split()[:1]
        delimiter = token and token[0] in {".control", ".endc"}
        if not depth and not delimiter:
            continue
        row.scope = "control"
        row.mark("control", "blocked", "Inert control text.")
        block.append(row)
        if not delimiter:
            continue
        if code != token[0] or row.line != row.end_line:
            problem = f"Expected a plain {token[0]} delimiter at {row.location()}."
            if depth and token[0] == ".endc":
                continue
        if token[0] == ".control":
            if depth:
                problem = f"Nested .control at {row.location()}. Review the block boundaries."
            depth += 1
            continue
        if not depth:
            problem = "Unexpected .endc without .control in this file."
        else:
            depth -= 1
        if depth:
            continue
        if problem:
            block[0].detail = problem
        elif strip_control:
            for item in block:
                item.status = "stripped"
            block[0].detail = (f"Omitted .control lines {block[0].location()}-{row.line}. "
                               "Recreate any edits, runs and outputs in the caller.")
        else:
            block[0].detail = ("Inert. Review this block before using --strip-control. "
                               "Move orchestration and reporting into the calling program.")
        block = []
        problem = ""
    if block:
        block[0].detail = problem or "Unclosed .control block. Expected .endc in this file."
        issues.append(f"Unclosed .control block at {block[0].location()}.")


def inventory(rows, hierarchy, includes, issues, strip_control, parents=("",)):
    """Only classified, active .include lines can select an input."""
    controls(rows, strip_control, issues)
    for row in rows:
        yield row
        if row.kind != "dependency":
            continue
        match = re.fullmatch(r"""\.inc(?:lude)?\s+(?:"([^"]+)"|'([^']+)'|([^\s"']+))""", _code(row), re.I)
        if not match:
            if _code(row).split()[0].lower() in (".inc", ".include"):
                row.detail = "Expected one literal .include path. Quote paths containing spaces."
            continue
        name = next(group for group in match.groups() if group is not None)
        if len(parents) > 64:
            row.detail = "Include nesting exceeds 64 levels."
            continue
        try:
            source, text = includes.take(name, parents, quoted=match[3] is None)
        except ValueError as exc:
            row.detail = str(exc)
            continue
        row.mark("dependency", "mapped", f"Expand {source!r} in place.")
        _, nested = lines(text, source=source)
        enclosing = hierarchy.current
        yield from inventory(nested, hierarchy, includes, issues, strip_control, (*parents, source))
        if hierarchy.current is not enclosing:
            issues.append(f"{source} must balance its own .subckt and .ends delimiters.")
