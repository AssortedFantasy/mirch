"""Import all 24 pinned ASAP7 r1p7 MOS cards into local Mirch libraries."""
import argparse
from hashlib import sha256
import math
from pathlib import Path
import re
from urllib.request import urlopen


REPO = "The-OpenROAD-Project/asap7_pdk_r1p7"
REVISION = "58d72c9d291e186a77468586ab0c43d8a21eda6a"
SOURCES = {REPO: REVISION}
CORNERS = ("tt", "ss", "ff")
FLAVORS = ("lvt", "rvt", "slvt", "sram")
DEVICES = tuple(f"{kind}_{vt}" for kind in ("nmos", "pmos") for vt in FLAVORS)
DIGESTS = {
    "LICENSE": "df0c04b7633a00c037310e9b7ee66d77edeb9c5be23879a3bad449f5bec140f6",
    "models/hspice/7nm_FF_160803.pm": "cdb1f67e81cbfb49cd9f570c276dcdbab860cd1f06deb1878d0e1137911c5b56",
    "models/hspice/7nm_SS_160803.pm": "ae06193a1a31e72d759a852dabda5b4c02b631068a34a02731e7285fa7e7b302",
    "models/hspice/7nm_TT_160803.pm": "684708eec0f7d5960be1df6a045de811c8dd2d6b0e1ed7d0f805a3f697f262fc",
}


def verified(relative, content):
    digest = sha256(content).hexdigest()
    if digest != DIGESTS[relative]:
        raise ValueError(f"wrong SHA256 for {relative}, got {digest}, expected {DIGESTS[relative]}")
    return content.decode("ascii")


def files(root: Path, fetch=False):
    for relative in DIGESTS:
        path = root / relative
        if not path.is_file() and fetch:
            url = f"https://raw.githubusercontent.com/{REPO}/{REVISION}/{relative}"
            with urlopen(url, timeout=45) as response:
                content = response.read()
            verified(relative, content)
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as output:
                output.write(content)
        if not path.is_file():
            raise ValueError(f"missing {path}. Run python3 bench/asap7/cards.py fetch {root}")
        verified(relative, path.read_bytes())
    return dict(DIGESTS)


def source(root, corner):
    if corner not in CORNERS:
        raise ValueError(f"unknown ASAP7 process corner {corner!r}, expected one of {CORNERS}")
    relative = f"models/hspice/7nm_{corner.upper()}_160803.pm"
    return verified(relative, (root / relative).read_bytes())


def parse(text):
    """Consume every noncomment token. Keep the original decimals and field order."""
    cards = {}
    fields = None
    for line in text.splitlines():
        if line.startswith("*") or not line.strip():
            continue
        header = re.fullmatch(r"\.model\s+(\w+)\s+(nmos|pmos)\s+(.*)", line)
        if header:
            name, kind, line = header.groups()
            if name not in DEVICES or not name.startswith(kind + "_") or name in cards:
                raise ValueError(f"unexpected ASAP7 card {name} {kind}")
            fields = cards[name] = {}
        elif fields is not None and line.startswith("+"):
            line = line[1:]
        else:
            raise ValueError(f"unsupported ASAP7 syntax {line!r}")
        for item in re.sub(r"\s*=\s*", "=", line).split():
            key, _, literal = item.partition("=")
            if not key.isidentifier() or key in fields or not math.isfinite(float(literal)):
                raise ValueError(f"invalid or duplicate {name} field {item}")
            fields[key] = literal
    if set(cards) != set(DEVICES):
        raise ValueError(f"missing ASAP7 cards {set(DEVICES) - set(cards)}")
    for name, fields in cards.items():
        if fields.pop("level", None) != "72" or fields.pop("version", None) != "107":
            raise ValueError(f"expected HSPICE level 72 version 107 for {name}")
    return cards


def library(root: Path, corner: str) -> str:
    text = source(root, corner)
    # Preserve the complete license and upstream version banner in local exports.
    lines = [text.partition(".model")[0].rstrip(), f"* {REPO} {REVISION} {corner}"]
    for name, fields in parse(text).items():
        kind = name.split("_")[0]
        params = " ".join(f"{k}={v}" for k, v in fields.items())
        lines.append(f".model {name} {kind} (level=107 {params})")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("fetch", "verify", "emit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--corner", choices=CORNERS, default="tt")
    args = parser.parse_args()
    try:
        files(args.root, args.action == "fetch")
        if args.action == "emit":
            print(library(args.root, args.corner), end="")
    except (OSError, ValueError) as error:
        raise SystemExit(f"ASAP7 import failed: {error}")
