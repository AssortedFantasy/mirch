"""Find a topic, engineering question or implementation in the checkout."""

import argparse
import posixpath
import re
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LINK = re.compile(r"\[([^\]]+)\]\(([^)]+)\)")
FENCE = re.compile(r"^```.*?^```", re.M | re.S)


@dataclass
class Topic:
    title: str
    page: str
    example: str


def read_topics(path):
    topics = {}
    ideas = path.read_text(encoding="utf-8").partition("## Ideas\n")[2]
    for row in ideas.strip().split("\n\n")[0].splitlines()[2:]:
        cells = [c.strip() for c in row.strip().strip("|").split("|")]
        if len(cells) != 3 or not all(cells):
            raise ValueError(f"expected three populated columns in {row[:80]}")
        name, link, example = cells
        if not re.fullmatch("[A-Z][A-Z0-9_-]*", name) or name in topics:
            raise ValueError(f"invalid or duplicate topic {name!r}")
        match = LINK.fullmatch(link)
        if not match:
            raise ValueError(f"{name} needs a linked title")
        topics[name] = Topic(*match.groups(), example)
    if not topics:
        raise ValueError("missing or empty Ideas table")
    return topics


def read_questions(path):
    """Index the frontier in place. Keep the original line numbers for navigation."""
    questions = {}
    body = path.read_text(encoding="utf-8")
    masked = FENCE.sub(lambda m: " " * len(m[0]), body)
    for match in re.finditer(r"^### (Q\d+)\b.*?(?=^#{1,3} |\Z)", masked, re.M | re.S):
        name = match[1]
        line = body.count("\n", 0, match.start()) + 1
        if name in questions:
            raise ValueError(f"{path.name}:{line} duplicate question {name}")
        questions[name] = (line, body[match.start() + 4:match.end()].strip())
    if not questions:
        raise ValueError("missing frontier questions")
    return questions


def question_text(question):
    """Show links relative to the checkout, including the replay and next test."""
    def link(match):
        title, target = match.groups()
        if target.startswith("#"):
            target = "docs/frontier.md" + target
        elif not re.match(r"(https?://|mailto:)", target):
            target = posixpath.normpath("docs/" + target)
        return f"{title} ({target})"

    line, text = question
    return f"docs/frontier.md:{line}\n" + LINK.sub(link, text)


def check_links(root):
    """Follow inline local Markdown links from the two entry points."""
    pending = [root / "README.md", root / "AGENTS.md"]
    seen = set()
    while pending:
        path = pending.pop()
        if path in seen:
            continue
        seen.add(path)
        body = FENCE.sub("", path.read_text(encoding="utf-8"))
        # Mathematical expressions and C++ snippets may look like links.
        body = re.sub(r"(?<!\x60)(\x60+)(?!\x60).*?\1(?!\x60)", "", body)
        for _, link in LINK.findall(body):
            if re.match(r"(https?://|mailto:)", link):
                continue
            rel, _, anchor = link.partition("#")
            target = (path.parent / rel).resolve() if rel else path
            if not target.is_relative_to(root) or not target.is_file():
                raise ValueError(f"{path.relative_to(root)} has a broken link to {link}")
            if target.suffix == ".md":
                pending.append(target)
                if anchor:
                    titles = re.findall(r"^#+ (.+)$", target.read_text(encoding="utf-8"), re.M)
                    slugs = {re.sub(r"[^\w -]", "", t.lower()).replace(" ", "-") for t in titles}
                    if anchor not in slugs:
                        raise ValueError(f"{path.relative_to(root)} has a missing heading in {link}")
    for path in (root / "docs").rglob("*.md"):
        if path not in seen:
            raise ValueError(f"link {path.relative_to(root)} from the guide")
    for area in ("bench", "lab"):
        for path in sorted((root / area).rglob("README.md")):
            if path not in seen:
                print(f"guide: no link to {path.relative_to(root)} from the guide", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("view", nargs="?", help="a topic ID, a question such as Q31 or check")
    view = parser.parse_args().view
    topics = read_topics(ROOT / "docs/roadmap.md")
    if view == "check":
        read_questions(ROOT / "docs/frontier.md")
        check_links(ROOT)
    elif view is None:
        for name, topic in topics.items():
            print(f"{name:<9} {topic.title}")
    elif view.upper() in topics:
        topic = topics[view.upper()]
        print(f"{topic.title}\nRead docs/{topic.page}\n{topic.example}")
    elif re.fullmatch(r"Q\d+", view.upper()):
        questions = read_questions(ROOT / "docs/frontier.md")
        if view.upper() not in questions:
            parser.error(f"unknown question {view!r}, see docs/frontier.md")
        print(question_text(questions[view.upper()]))
    else:
        parser.error(f"unknown topic {view!r}, run without arguments to list IDs")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        sys.exit(f"guide: {error}")
