"""Find a topic, engineering question or implementation in the checkout."""

import argparse
import posixpath
import re
import shlex
import subprocess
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
        # Leave a label for links whose entire title is inline code.
        body = re.sub(r"(?<!\x60)(\x60+)(?!\x60).*?\1(?!\x60)", "code", body)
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
    required = set((root / "docs").rglob("*.md"))
    if (root / ".git").exists():
        listing = subprocess.run(["git", "ls-files", "-z", "--", "*.md"], cwd=root,
                                 capture_output=True, text=True)
        if listing.returncode:
            raise ValueError(listing.stderr.strip())
        required.update(root / name for name in listing.stdout.split("\0")
                        if name and not name.startswith(".github/"))
    else:
        # Source archives have no index. Stay out of build and download trees.
        for area in ("bench", "lab", "tests", "examples", "models", "lib", "tools", "packaging", "python"):
            required.update((root / area).rglob("*.md"))
    if missing := sorted(required - seen):
        raise ValueError(f"link {missing[0].relative_to(root)} from the guide")


def check_references(root):
    """Check small, explicit indexes against what this checkout ships."""
    docs = root / "docs"

    def require(page, entries):
        body = (docs / page).read_text(encoding="utf-8")
        missing = sorted(entry for entry in entries if entry not in body)
        if missing:
            raise ValueError(f"document {', '.join(missing)} in docs/{page}")

    for folder in (docs, docs / "research"):
        index = folder / "README.md"
        linked = {target.partition("#")[0] for _, target in LINK.findall(index.read_text(encoding="utf-8"))}
        for page in sorted(folder.glob("*.md")):
            if page != index and page.name not in linked:
                raise ValueError(f"link {page.name} from {index.relative_to(root)}")
    require("core.md", (f"`{p.name}/`" for p in (root / "src").iterdir() if p.is_dir()))
    require("python.md", (f"`mirch.{p.stem}`" for p in (root / "python/mirch").glob("*.py")
                          if not p.name.startswith("_")))

    codes = set()
    for folder, extensions in (("src", (".cpp", ".hpp")), ("tools", (".py",))):
        for path in (root / folder).rglob("*"):
            if path.suffix in extensions and not path.name.startswith("test_"):
                codes.update(re.findall(r"\bE_[A-Z0-9_]+\b", path.read_text(encoding="utf-8")))
    listed = set(re.findall(r"`(E_[A-Z0-9_]+)`", (docs / "errors.md").read_text(encoding="utf-8")))
    if codes - listed:
        raise ValueError(f"document {', '.join(sorted(codes - listed))} in docs/errors.md")
    if listed - codes:
        raise ValueError(f"check obsolete codes in docs/errors.md: {', '.join(sorted(listed - codes))}")


def project_files(root):
    """Search the source, docs and experiments without walking build or download trees."""
    areas = ("src", "python", "tools", "models", "tests", "docs", "bench", "lab", "examples")
    for area in areas:
        for path in sorted((root / area).rglob("*")):
            if path.suffix not in (".cpp", ".hpp", ".py", ".md", ".mi", ".cir"):
                continue
            if path.is_file() and not path.is_symlink():
                yield str(path.relative_to(root)), path.read_text(encoding="utf-8")


def match_rank(path, match, query):
    """Prefer likely definitions, diagnostic origins and headings to mentions."""
    body = match.string
    start, end = match.span()
    left = body[body.rfind("\n", 0, start) + 1:start]
    right = body[end:end + 1]
    partial = bool(re.search(r"\w$", left) or re.match(r"\w", right))
    if path.endswith(".md"):
        if "tools/guide.py where" in left:
            return None
        primary = left.startswith("#")
        preferred = path.startswith("docs/")
    else:
        # Recognize common declarations like 'struct Signal', 'def f' and 'bool f('.
        primary = (re.fullmatch(r"\s*(?:enum class|class|struct|enum|def|async def)\s+", left)
                   or left.endswith('throw Error("')
                   or (right == "(" and re.fullmatch(
                       r"\s*(?!return\b)(?:[\w:<>*&]+\s+)+", left)))
        preferred = path.endswith(("/check.py", "/check.cpp"))
    wrong_case = query.isidentifier() and match[0] != query
    return partial, not primary, wrong_case, not preferred


def matches(files, query):
    """Prefer named files to incidental mentions. Treat the user's text literally."""
    if not query:
        raise ValueError("give a file, identifier or phrase to look up")
    name = posixpath.normpath(query)
    if "/" in name:
        if name not in files:
            raise ValueError(f"no indexed file {name!r}")
        return {name: 0}
    words = r"[\s_-]+".join(map(re.escape, query.split()))
    needle = re.compile(words, re.I)
    named = {p: 0 for p in files if name == Path(p).name or needle.fullmatch(Path(p).stem)}
    if named:
        return named
    if query.upper().startswith("E_"):
        needle = re.compile(r"\b" + words + r"\b", re.I)
    hits = {}
    for path, body in files.items():
        for match in needle.finditer(body):
            rank = match_rank(path, match, query)
            if rank is not None and (path not in hits or rank < hits[path][0]):
                hits[path] = rank, match.start()
                if not any(rank[:3]):
                    break
    if not hits:
        raise ValueError(f"no match for {query!r} in code, tests or experiment notes")
    return {path: files[path].count("\n", 0, hits[path][1]) + 1
            for path in sorted(hits, key=lambda p: hits[p][0])}


def includers(files, header):
    """Quoted includes search the including directory before the Makefile's -Isrc."""
    for path, body in files.items():
        if not path.endswith((".hpp", ".cpp")):
            continue
        for name in re.findall(r'^\s*#\s*include\s+"([^"]+)"', body, re.M):
            local = posixpath.normpath(posixpath.join(posixpath.dirname(path), name))
            target = local if local in files else posixpath.normpath("src/" + name)
            if target == header:
                yield path
                break


def backlinks(files, targets):
    for path, body in files.items():
        if path.endswith(".md"):
            for match in LINK.finditer(body):
                target = posixpath.join(posixpath.dirname(path), match[2].split("#")[0])
                if posixpath.normpath(target) in targets:
                    yield path, body.count("\n", 0, match.start()) + 1
                    break


def check_suggestions(runner, source, cases):
    """Prefer matching test drivers, then selectors for the first code hits."""
    lines = []
    checks = runner.catalog()
    by_name = runner.selectors(checks)
    first = []
    remaining = []
    reasons = {}
    drivers = [p for p in cases if p in by_name or not cases[p]]
    for path in drivers[:3] + list(source)[:3]:
        keys, reason = runner.recommendation(path, by_name)
        if reason:
            reasons[path] = reason
        # Give each file a place before a shared header fills the shortlist.
        checks_for_path = [check for key in keys for check in sorted(by_name[key])]
        if checks_for_path:
            first.append(checks_for_path[0])
            remaining.extend(checks_for_path[1:])
    selected = dict.fromkeys(first + remaining)
    if selected:
        lines.append("Try       " + shlex.join(["python3", "tools/test.py", *list(selected)[:6]]))
    for path, reason in reasons.items():
        lines.append(f"Partial   {path} ({reason})")
    if reasons or len(selected) > 6:
        path = next(iter(reasons or source or cases))
        lines.append("Inspect   " + shlex.join(["python3", "tools/test.py", "--why", path]))
    return lines, checks[first[0]].source if first else None


def where(root, query, runner):
    """Follow direct includes, Markdown links and the focused runner's current selectors."""
    files = dict(project_files(root))
    hits = matches(files, query.strip())
    source, cases, notes = {}, {}, {}
    for path, line in hits.items():
        if path.endswith(".md"):
            notes[path] = line
        elif path.startswith(("src/", "python/", "tools/", "models/")):
            source[path] = line
        else:
            cases[path] = line

    lines = []

    def show(label, rows, limit=3):
        for path, line in list(rows.items())[:limit]:
            location = path
            if line:
                snippet = files[path].splitlines()[line - 1].strip()
                location += f":{line}  {snippet[:88]}"
            lines.append(f"{label:<10}{location}")

    show("Code", source)
    # Show who includes the public header, including the implementation if queried by header.
    for path, line in source.items():
        header = Path(path).with_suffix(".hpp")
        if line or not path.endswith((".cpp", ".hpp")) or str(header) not in files:
            continue
        if str(header) not in source:
            lines.append(f"Header    {header}")
        show("Used by", {p: 0 for p in includers(files, str(header)) if p not in source})
        break
    show("Test", {p: n for p, n in cases.items() if p.startswith("tests/")})
    show("Case", {p: n for p, n in cases.items() if not p.startswith("tests/")}, 2)
    suggestions, driver = check_suggestions(runner, source, cases)
    lines.extend(suggestions)

    # Look for evidence linked to the primary check before suggesting nearby READMEs.
    targets = set(source) | set(cases) | {p for p in notes if not notes[p]}
    if targets:
        for path, line in backlinks(files, targets):
            notes.setdefault(path, line)
    related = set()
    if driver:
        for path, line in backlinks(files, {driver}):
            notes.setdefault(path, line)
        family = Path(driver).parent.name
        for candidate in (f"tests/{family}/README.md", f"bench/{family}/README.md",
                          f"lab/{family}/README.md", f"docs/{family}.md"):
            if candidate in files:
                notes.setdefault(candidate, 0)
                targets.add(candidate)
                related.add(candidate)
    # Keep historical replays discoverable without displacing the current contract.
    def rank(path):
        if path == "docs/errors.md" and query.upper().startswith("E_"):
            return 0
        if path.startswith(("docs/history/", "docs/research/")):
            return 5
        if path in hits:
            return 1 if path in related or path.startswith("docs/") else 2
        return 3 if path in related and notes[path] else 4

    show("Read", {path: notes[path] for path in sorted(notes, key=rank)})
    questions = []
    for _, text in read_questions(root / "docs/frontier.md").values():
        links = {posixpath.normpath("docs/" + link.split("#")[0]) for _, link in LINK.findall(text)}
        if links.intersection(targets) or ("docs/frontier.md" in hits and query.lower() in text.lower()):
            questions.append("Question  " + text.splitlines()[0])
    lines.extend(questions[:3])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("view", nargs="?", help="a topic ID, a question such as Q31, where or check")
    parser.add_argument("query", nargs="?", help="with where, a file, identifier or quoted phrase")
    args = parser.parse_args()
    view = args.view
    if view == "where":
        if not args.query:
            parser.error("where needs a file, identifier or quoted phrase")
        if __package__:
            from . import test as runner
        else:
            import test as runner
        print(where(ROOT, args.query, runner))
        return
    if args.query:
        parser.error("only where accepts a second argument")
    topics = read_topics(ROOT / "docs/roadmap.md")
    if view == "check":
        read_questions(ROOT / "docs/frontier.md")
        check_links(ROOT)
        check_references(ROOT)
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
