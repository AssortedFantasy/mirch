"""Independent exact MNA checks for the single-resistor fault command."""
import json
import random
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bench" / "fault"))
from grid import grid


def exact(devices, probe, changed=None, edit=None):
    """Assemble the original circuit, including ideal source currents."""
    nodes = sorted({v for _, p, n, _ in devices for v in (p, n)} - {0})
    order = {node: i for i, node in enumerate(nodes)}
    branch = len(order)
    count = branch + sum(name[0] in "VL" for name, *_ in devices)
    a = [[Fraction() for _ in range(count + 1)] for _ in range(count)]
    for name, p, n, value in devices:
        terminals = [(order[node], sign) for node, sign in ((p, 1), (n, -1)) if node]
        value = Fraction(float(value))
        if name == changed:
            if edit == "open":
                continue
            key, number = edit.split("=")
            number = float(number)
            value = Fraction(number * float(value) if key == "factor" else number)
        if name[0] == "R":
            for i, si in terminals:
                for j, sj in terminals:
                    a[i][j] += si * sj / value
        if name[0] == "I":
            for i, sign in terminals:
                a[i][-1] -= sign * value
        if name[0] in "VL":
            for i, sign in terminals:
                a[branch][i] += sign
                a[i][branch] += sign
            a[branch][-1] = value if name[0] == "V" else Fraction()
            branch += 1

    # Gauss-Jordan on exact rational numbers, including singular candidates.
    for k in range(count):
        row = next((i for i in range(k, count) if a[i][k]), None)
        if row is None:
            return None
        a[k], a[row] = a[row], a[k]
        pivot = a[k][k]
        a[k] = [v / pivot for v in a[k]]
        for i in range(count):
            if i != k and a[i][k]:
                a[i] = [x - a[i][k]*y for x, y in zip(a[i], a[k])]
    value = lambda node: a[order[node]][-1] if node else Fraction()
    return value(probe[0]) - value(probe[1])


def run(binary, deck, edit, prefix="R", mode=""):
    cmd = [binary, "--fault", edit, "--fault-prefix", prefix]
    if mode:
        cmd.append(mode)
    cmd.append("-")
    proc = subprocess.run(cmd, input=deck, capture_output=True, text=True, timeout=20)
    try:
        data = json.loads(proc.stdout)
        assert (proc.returncode == 0) == (data["status"] == "ok")
        return data
    except Exception as e:
        raise AssertionError((cmd, deck, proc.stdout, proc.stderr)) from e


def enclosed(bounds, value):
    return Fraction(bounds[0]) <= value <= Fraction(bounds[1])


def audit(binary, devices, probe, edit="open", prefix="R", mode=""):
    deck = "".join(f"{name} {p} {n} {value}\n" for name, p, n, value in devices)
    deck += f".op\n.measure delta v({probe[0]},{probe[1]})\n"
    base = exact(devices, probe)
    assert base is not None, deck
    direct = {name: exact(devices, probe, name, edit) for name, *_ in devices
              if name.lower().startswith(prefix.lower())}
    floating = {name for name, value in direct.items() if value is None}
    connected = {name: value for name, value in direct.items() if name not in floating}
    data = run(binary, deck, edit, prefix, mode)
    try:
        f, stats = data["fault"], data["stats"]
        assert f["candidates"] == len(direct)
        assert set(f["disconnected"]) == floating
        assert stats["checked"] + stats["pruned"] == len(connected)
        assert enclosed(f["nominal_range_V"], base)
        if not connected:
            assert data["results"]["delta"]["status"] == "no_connected_edit"
            return
        score = max(abs(x-base) for x in connected.values())
        winners = {name for name, x in connected.items() if abs(x-base) == score}
        assert winners <= set(f["contenders"])
        assert enclosed(f["worst_abs_V"], score)
        witness = f["witness"]
        assert enclosed(f["edited_range_V"], connected[witness])
        assert enclosed(f["delta_range_V"], connected[witness]-base)
        if stats["pruned"]:
            assert stats["max_pruned_V"] < score
        if len(winners) > 1:
            assert data["results"]["delta"]["status"] == "ambiguous_winner"
        elif data["results"]["delta"]["status"] == "ok":
            assert witness in winners
            assert (data["status"] == "incomplete") == bool(floating)
            assert abs(data["results"]["delta"]["value"] - float(connected[witness])) <= (
                1e-8 * max(1, abs(float(connected[witness]))))
        else:
            assert data["results"]["delta"]["status"] in {"uncertain_voltage", "ambiguous_winner"}
    except Exception as e:
        raise AssertionError((deck, edit, prefix, mode, base, direct, data)) from e


def checked(binary):
    deck = Path(__file__).resolve().parents[2] / "bench/fault/divider.mi"

    def query(edit, *options, error=None):
        cmd = [binary, "fault", edit, str(deck), "--experiment", "operating",
               "--observe", "output", *options]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=20)
        data = json.loads(proc.stdout)
        if error:
            assert proc.returncode and data["error"]["code"] == error, (cmd, data)
            return
        assert proc.returncode == 0 and list(data["results"]) == ["output"], (cmd, data)
        return data["fault"]

    # Distinct segments with the same folded name. Check edits and paths.
    first = query("ohms=1MOhm", "--fault-prefix", "dut.Feed")
    assert first["candidates"] == 1 and first["witness"] == "dut.Feed"
    assert enclosed(first["edited_range_V"], Fraction(1, 1500))
    second = query("factor=2", "--fault-prefix", "dut.feed", "dut.load.value=2kOhm")
    assert second["candidates"] == 1 and second["witness"] == "dut.feed"
    assert enclosed(second["edited_range_V"], Fraction(1, 750))
    path = ("--wire", "dut.Feed,dut.feed")
    for target in [("--to-node", "dut.ref"), ("--wire", "dut.load")]:
        result = query("bridge=900uV", *path, *target)
        assert result["segment_pairs"] == 2
        assert enclosed(result["critical_ohm"], 2250000)
    query("factor=2V", error="E_UNIT")
    query("ohms=1V", error="E_UNIT")
    query("bridge=1kOhm", error="E_UNIT")
    query("bridge=900uV", *path, "--to-node", "dut.Ref", error="E_NODE")
    query("bridge=900uV", *path, "--wire", "dut.Load", error="E_FAULT_WIRE")


def main(binary, repeats=15):
    checked(binary)
    # A zero-current dangling branch still disconnects. The fixed rails are
    # one vertex for connectivity, including the negative supply polarity.
    audit(binary, [("V1", 0, 1, -1), ("R1", 1, 2, 1), ("R2", 2, 0, 2),
                   ("Rquiet", 2, 3, 7), ("Rfixed", 1, 0, 2)], (2, 0))
    audit(binary, [("I1", 0, 1, 1), ("R1", 1, 0, 1)], (1, 0))
    audit(binary, [("V1", 1, 0, 1), ("R1", 1, 0, 1)], (1, 0))
    audit(binary, [("I1", 0, 1, 1), ("R1", 1, 0, 1), ("R2", 1, 0, 1)], (1, 0))
    audit(binary, [("I1", 0, 1, 1), ("R1", 1, 0, 1), ("R2", 1, 0, 1e16)], (1, 0))
    audit(binary, [("I1", 0, 1, 1), ("R1", 1, 2, 2), ("R2", 2, 0, 3)], (2, 1), "factor=5")
    # Floating source, inductor short, open capacitor, equal-ended edit.
    mixed = [("V1", 1, 2, -2), ("V2", 2, 3, 1), ("L1", 1, 4, 1),
             ("R1", 1, 1, 3), ("R2", 4, 5, 2), ("R3", 5, 0, 3),
             ("R4", 1, 0, 4), ("R5", 2, 0, 1), ("C1", 3, 0, 1)]
    for mode in ("", "--scan", "--exhaustive"):
        for edit in ("open", "ohms=0.125", "factor=2.1", "factor=0.2", "factor=1"):
            audit(binary, mixed, (5, 3), edit, "r", mode)

    for seed in range(repeats):
        rng = random.Random(1909 + seed)
        n = rng.randrange(4, 10)
        devices = [("I1", 0, n, rng.choice([-3, 1])), ("V1", 1, seed % 3 and 2 or 0, 3)]
        edges = [(i, rng.randrange(i)) for i in range(1, n+1)]
        edges += [tuple(rng.sample(range(n+1), 2)) for _ in range(n)]
        for i, (p, q) in enumerate(edges):
            devices.append((f"Rx{i}", p, q, rng.choice((0.125, 1, 3, 9, 17))))
        rng.shuffle(devices)
        probe = tuple(rng.sample(range(n+1), 2))
        for edit in ("open", "factor=3.25", "ohms=0.6"):
            audit(binary, devices, probe, edit)

    for deck in ("R1 1 2 1\n.op\n.measure v v(1)\n",
                 "V1 1 0 1\nR1 1 0 1\n.op\n.measure i i(V1)\n",
                 "R1 1 0 1\n.tran to=1n\n.measure v v(1) at=0\n",
                 "R1 1 0 1\nD1 1 0 myd\n.model myd d\n.op\n.measure v v(1)\n"):
        assert run(binary, deck, "open")["status"] in {"invalid", "failed"}
    grouped = ("V1 rail 0 1\n.parallel 5 rail\nRa rail x 1k\nRb x 0 1k\n.endparallel\n"
               ".op\n.measure y v(x)\n")
    result = run(binary, grouped, "ohms=1k", "Ra")
    assert result["fault"]["scope"] == "synchronized_aggregates"
    assert abs(result["results"]["y"]["value"] - 1/6) < 1e-14

    for edit in ("factor=0", "ohms=-1", "factor=nan", "openall"):
        assert run(binary, grid(4), edit)["status"] == "invalid"
    for mode in ("", "--scan", "--exhaustive"):
        result = run(binary, grid(8), "open", "Rmesh", mode)
        assert result["status"] == "ok" and result["fault"]["witness"] == "Rmesh_62_63"
        assert abs(result["fault"]["delta_V"] - 0.867139043885) < 1e-9
        if not mode:
            assert result["stats"]["leverage_solves"] <= 2
            assert result["stats"]["pruned"] >= 110


if __name__ == "__main__":
    from bridge import main as bridge_checks
    from wire import main as wire_checks
    main(sys.argv[1], *(int(v) for v in sys.argv[2:]))
    bridge_checks(sys.argv[1])
    wire_checks(sys.argv[1])
