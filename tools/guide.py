"""Find a topic or check the local project guide offline."""

import argparse
import re
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LINK = re.compile(r"\[([^\]]+)\]\(([^)]+)\)")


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


def check_links(root):
    """Follow inline local Markdown links from the two entry points."""
    pending = [root / "README.md", root / "AGENTS.md"]
    seen = set()
    while pending:
        path = pending.pop()
        if path in seen:
            continue
        seen.add(path)
        body = re.sub(r"^```.*?^```", "", path.read_text(encoding="utf-8"), flags=re.M | re.S)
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("view", nargs="?", help="a topic ID or check")
    view = parser.parse_args().view
    topics = read_topics(ROOT / "docs/roadmap.md")
    if view == "check":
        check_links(ROOT)
    elif view is None:
        for name, topic in topics.items():
            print(f"{name:<9} {topic.title}")
    elif view.upper() in topics:
        topic = topics[view.upper()]
        print(f"{topic.title}\nRead docs/{topic.page}\n{topic.example}")
    else:
        parser.error(f"unknown topic {view!r}, run without arguments to list IDs")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        sys.exit(f"guide: {error}")
