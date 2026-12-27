"""Optional integration checks on the user's generated, editable designs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile


def invoke(exe, *argv, error=None):
    p = subprocess.run([exe, *argv], stdin=subprocess.DEVNULL, text=True,
                       capture_output=True, timeout=60)
    if error:
        assert p.returncode and error in p.stderr, (argv, p.returncode, p.stderr[:300])
        return
    if p.returncode:
        raise RuntimeError(f"{argv} failed with {p.returncode} {p.stderr.strip()}")
    return json.loads(p.stdout)


def test(exe, item, cache, root, show, *module):
    name = item["kit"]
    solver = ("--osdi", module[0]) if module else ()
    sections = item["corners"]
    compatibility = ("--ngspice47",) if item.get("compatibility") else ()
    all_dir = root / f"{name} all"
    all_deck = all_dir/"inverter.mi"
    all_lib = all_dir/"process.lib"
    all_manifest = all_dir/"process.json"
    flags = ("--corner", sections[-1]) if name in ("asap7", "sky130") else ()
    initial = sections[-1] if flags else sections[0]
    lock_all = invoke(exe, "pdk", "init", name, all_dir, "--all-corners", *flags, *compatibility,
                      "--json", "--cache", cache)
    verify_all = ("pdk", "verify", all_dir, "--json", "--cache", cache)
    assert lock_all == invoke(exe, *verify_all)
    assert lock_all["corner"] == initial and lock_all["sections"] == sections
    data = all_lib.read_bytes()
    assert lock_all["library_sha256"] == hashlib.sha256(data).hexdigest()
    assert not (all_dir/"process.inc").exists()
    starter = all_deck.read_text()
    declaration = f'models process from "process.lib" section {initial}'
    assert declaration in starter.splitlines()
    seen = set()
    expected = {}
    for corner in item["corners"]:
        dst = root / f"{name} {corner}"
        deck = dst/"inverter.mi"
        lib = dst/"process.inc"
        lock = invoke(exe, "pdk", "init", name, dst, "--json", "--corner", corner, "--cache", cache,
                      *compatibility)
        verify = ("pdk", "verify", dst, "--json", "--cache", cache)
        assert lock == invoke(exe, *verify)
        assert lock["library_sha256"] == hashlib.sha256(lib.read_bytes()).hexdigest()
        assert lock["corner"] == corner and lock["inputs_sha256"]
        assert lock["sources"] == item["sources"]
        assert "sections" not in lock and not (dst/"process.lib").exists()
        block = (f".lib {corner.upper()}\n".encode() + lib.read_bytes() +
                 f".endl {corner.upper()}\n".encode())
        assert data.count(block) == 1, (name, corner)
        # Edits to the circuit are intended. They must survive verification.
        deck.write_text(deck.read_text()+"\n# design edit\n")
        report = invoke(exe, *solver, "run", deck, "--record")
        assert any(i["sha256"] == lock["library_sha256"] for i in report["record"]["inputs"])
        values = report["results"]
        # Switch sections in the editable design. The same inputs in a
        # standalone .inc and a library section must give identical results.
        line = f'models process from "process.lib" section {corner}'
        all_deck.write_text(starter.replace(declaration, line))
        selected = invoke(exe, *solver, "run", all_deck, "--record")
        assert selected["results"] == values, (name, corner)
        assert any(i["sha256"] == lock_all["library_sha256"] for i in selected["record"]["inputs"])
        fall, rise = [values[d+"_delay"]["value"] for d in ("fall", "rise")]
        assert 0 < fall < 1e-9 and 0 < rise < 1e-9
        assert values["high"]["value"] > .5 and abs(values["low"]["value"]) < .05
        assert values["energy"]["value"] > 0
        seen.add((fall, rise))
        edited = invoke(exe, *solver, "run", deck, "load.value=10fF", "--json")
        expected[corner] = (values, edited["results"])
        for direction in ["fall", "rise"]:
            key = direction+"_delay"
            assert edited["results"][key]["value"] > values[key]["value"], (name, corner, key)
        if show:
            print(f"{name} {corner}  fall {fall*1e12:.6g} ps  rise {rise*1e12:.6g} ps", flush=True)
        if corner == item["corners"][0]:
            assert invoke(exe, *verify) == lock
            lib.write_bytes(lib.read_bytes()+b"* modified\n")
            invoke(exe, *verify, error="process.inc differs")
            lock["library_sha256"] = hashlib.sha256(lib.read_bytes()).hexdigest()
            (dst/"process.json").write_text(json.dumps(lock))
            invoke(exe, *verify, error="process.json differs")
    assert len(seen) == len(sections), (name, seen)
    # Apply corner and load edits to the original, unmodified starter with
    # frozen inputs. Every omission must reset to the source declaration.
    all_deck.write_text(starter)
    requests = [(None, False)]
    for section in reversed(sections):
        requests.extend([(section, True), (section, False)])
    requests.append((None, False))
    rows = []
    for i, (section, loaded) in enumerate(requests):
        path = json.dumps(str(all_deck), ensure_ascii=False) if i == 0 else "-"
        rows.append(f"{i} {path}" + (f" process.section={section}" if section else "") +
                    (" load.value=10fF" if loaded else ""))
    proc = subprocess.run([exe, *solver, "--stream", "--reuse", "--record"], text=True,
                          input="\n".join(rows)+"\n", timeout=90, capture_output=True)
    assert not proc.returncode, proc.stderr
    for i, (line, (section, loaded)) in enumerate(zip(proc.stdout.splitlines(), requests, strict=True)):
        report = json.loads(line)
        assert report["case"] == str(i) and report["results"] == expected[section or initial][loaded], (
            name, section, loaded, line[:400])
        assert report["record"]["inputs"][1]["sha256"] == lock_all["library_sha256"]
        imported = report["record"]["experiment"]["model_imports"]["process"]
        assert imported == {"path": str(all_lib), "section": section or initial}
    assert lock_all == invoke(exe, *verify_all)
    # Alter an inactive section and then forge a matching hash. Neither
    # edit should be hidden by leaving the active section untouched.
    other = sections[0]
    marker = f".lib {other.upper()}\n".encode()
    damaged = data.replace(marker, marker + b"* modified\n", 1)
    all_lib.write_bytes(damaged)
    invoke(exe, *verify_all, error="process.lib differs")
    forged = dict(lock_all, library_sha256=hashlib.sha256(damaged).hexdigest())
    all_manifest.write_text(json.dumps(forged))
    invoke(exe, *verify_all, error="process.json differs")
    # Even a legitimate single-corner export cannot attest to a coexisting .lib.
    (all_dir/"process.inc").write_bytes(lib.read_bytes())
    all_manifest.write_text(json.dumps(lock))
    invoke(exe, *verify_all, error="unexpected")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("--show", action="store_true")
    for kit in ("sky130", "gf180", "freepdk45"):
        parser.add_argument("--"+kit, nargs=1, metavar="CACHE", type=Path)
    for kit in ("sg13g2", "asap7"):
        parser.add_argument("--"+kit, nargs=2, metavar=("CACHE", "OSDI"), type=Path)
    args = parser.parse_args()
    catalog = invoke(args.solver, "pdk", "list", "--json")
    count = 0
    with tempfile.TemporaryDirectory(prefix="process µ ") as tmp:
        for entry in catalog:
            case = getattr(args, entry["kit"], None)
            if case:
                test(args.solver, entry, case[0], Path(tmp), args.show, *case[1:])
                count += 1
    if not count:
        parser.error("supply at least one process cache")
