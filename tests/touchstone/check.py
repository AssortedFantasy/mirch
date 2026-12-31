"""Check Touchstone exchange, interconnections and rejection before partial output."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from channel import replay

args = [sys.argv[1], "ports", Path(__file__).with_name("buffer.cir"),
        "--port", "a,0,50", "--port", "b,0,75", "--touchstone"]


def sweep(first, second):
    return subprocess.run([*args, "--freq", first, "--freq", second],
                          text=True, capture_output=True, timeout=10)


run = sweep("1Meg", "10Meg")
assert run.returncode == 0, run.stderr
header, rows = run.stdout.split("[Network Data]\n")
assert "[Two-Port Data Order] 21_12\n" in header
assert "[Reference] 50 75\n" in header
low, high, end = rows.splitlines()
assert end == "[End]"
for line, hz in [(low, 1e6), (high, 1e7)]:
    freq, r11, i11, r21, i21, r12, i12, r22, i22 = map(float, line.split())
    assert freq == hz
    target = math.sqrt(50 / 75) / (1 + 1j * math.tau * freq * 100e-9)
    assert abs(complex(r21, i21) - target) < 1e-12, (line, target)
    for residual in [complex(r11, i11), complex(r12, i12), complex(r22, i22)]:
        assert abs(residual) < 1e-12, line

# A failed sweep must leave no plausible first point in redirected output.
for second in ["1Meg", "100k"]:
    failed = sweep("1Meg", second)
    assert failed.returncode != 0 and failed.stderr and not failed.stdout, failed


def measure(*options, deck=None, reject=None):
    cmd = [sys.argv[1], "ports"]
    if deck is not None:
        cmd.append("-")
    proc = subprocess.run([*cmd, *options], input=deck, text=True, capture_output=True, timeout=10)
    if reject:
        assert proc.returncode and reject in proc.stderr, proc
        if "--touchstone" in options:
            assert not proc.stdout, proc
        else:
            failure = json.loads(proc.stdout)
            assert failure["error"]["code"] == reject and "points" not in failure, failure
        return
    assert proc.returncode == 0, proc
    row = json.loads(proc.stdout)
    assert row["solve"] == "ok" and row["stats"]["method"] in {
        "ac-waves-network", "touchstone-direct"}, row
    return row


def check(point, expected):
    assert len(point["s"]) == len(expected)
    for row, target in zip(point["s"], expected):
        assert len(row) == len(target)
        for value, z in zip(row, target):
            assert abs(complex(*value)-z) < 5e-14, (point, expected)


with tempfile.TemporaryDirectory() as tmp:
    cable = Path(tmp)/"cable.s2p"
    pinout = ["--network", cable, "tx,0,rx,0"]
    tx, rx = ["--port", "tx,0,50"], ["--port", "rx,0,75"]
    cable.write_text(run.stdout)
    loaded = measure(*pinout, *tx, *rx)
    assert loaded["networks"][0]["ohms"] == [50, 75]
    assert loaded["stats"]["method"] == "touchstone-direct"
    assert loaded["stats"]["factors"] == 0
    mna = measure(*pinout, *tx, *rx, "--generic")
    assert mna["stats"]["method"] == "ac-waves-network"
    assert [p["hz"] for p in loaded["points"]] == [1e6, 10e6]
    for p, q in zip(loaded["points"], mna["points"], strict=True):
        gain = math.sqrt(50/75)/(1+1j*math.tau*p["hz"]*100e-9)
        for point in (p, q):
            check(point, [[0, 0], [gain, 0]])

    # Matched readback preserves weak reflections through permutations and
    # polarity changes. Computing a tiny reflection by cancellation need not.
    cable.write_text("# Hz S RI R 50 75\n1 1e-60 0 .5 .1 .4 .1 0 0\n")
    flipped = measure(*pinout, *rx, "--port", "0,tx,50")
    assert flipped["stats"]["method"] == "touchstone-direct"
    s = flipped["points"][0]["s"]
    assert s == [[[0, 0], [-.5, -.1]], [[-.4, -.1], [1e-60, 0]]], s

    # I+S and I-S are singular for an ideal connection. A second section
    # and reversed terminals must still give the normalized port waves.
    cable.write_text("# MHz S RI R 50\n0 0 0 1 0 1 0 0 0\n2 0 0 -1 0 -1 0 0 0\n")
    row = measure("--network", cable, "tx,0,mid,0", "--network", cable, "mid,0,0,rx", *tx, *rx)
    assert [p["hz"] for p in row["points"]] == [0, 2e6]
    for p in row["points"]:
        t = -2*math.sqrt(50*75)/125
        check(p, [[.2, t], [t, -.2]])

    # A coarse chord across half a cycle can erase the signal completely.
    # Report this interpolation even though both endpoint data are lossless.
    row = measure(*pinout, *tx, *rx, "--freq", "1Meg")
    assert row["networks"][0]["interpolated"] == 1
    check(row["points"][0], [[0, 0], [0, -.2]])
    # Supplying the known phase resolves the ambiguity for this fixture.
    delayed = measure(*pinout, "--network-delays", "100n,150n", *tx, *rx, "--freq", "1Meg")
    assert delayed["networks"][0]["port_delays_s"] == [1e-7, 1.5e-7]
    t = -2j*math.sqrt(50*75)/125
    check(delayed["points"][0], [[-.2, t], [t, -.2]])
    for delays in ["-1n,2n", "1n", "1n,2n,"]:
        measure(*pinout, "--network-delays", delays, *tx, reject="E_PORT")
    measure(*pinout, *tx, "--freq", "1Meg", "--freq", "3Meg", reject="E_TOUCHSTONE_RANGE")
    measure(*pinout, *tx, "--freq", "1Meg", "--freq", "3Meg", "--touchstone",
            reject="E_TOUCHSTONE_RANGE")
    measure("--network", cable, "tx,0", *tx, reject="E_PORT")
    measure(*pinout, "--port", "typo,0,50", reject="E_NODE")

    fixture = ["--network", cable, "@tx,0,rx,0", "--port", "@tx,0,50"]
    # After bias the AC port is loaded by a series RLC. A V branch and
    # the inductor occupy slots between the deck nodes and the new junction.
    cable.write_text("# GHz S RI R 50 75\n1 .1 0 .6 0 0 .3 -.2 0\n")
    net = "Vbias bias 0 1\nR1 bias a 90\nL1 a b 1n\nC1 b rx 2p\nR2 rx 0 1k\n.ac freq=1G\n"
    p = measure(*fixture, deck=net)["points"][0]
    omega = math.tau*1e9
    z = 1/(1/1e3+1/(90+1j*omega*1e-9+1/(1j*omega*2e-12)))
    gamma = (z-75)/(z+75)
    check(p, [[.1+.3j*.6*gamma/(1+.2*gamma)]])
    measure(*fixture, deck=net.replace("bias 0 1", "bias 0 1 ac 1"), reject="E_PORT_DRIVE")
    measure(*fixture, deck=net.replace("rx", "ry"), reject="E_NODE")
    typed = "net A\npart = R(A,0,75Ohm)\ntone = ac(freq=1GHz)\n"
    row = measure("--mi", "--network", cable, "@tx,0,part.p,0", "--port", "@tx,0,50Ohm", deck=typed)
    check(row["points"][0], [[.1]])

    # The coherent gain is 1.2 although each column norm is only 0.849.
    # Refuse even when the requested sample itself is passive.
    cable.write_text("# Hz S RI\n0 .6 0 0 .6 .6 0 0 .6\n1 0 0 .5 0 .5 0 0 0\n")
    measure(*pinout, *tx, "--freq", "1", reject="E_TOUCHSTONE_PASSIVITY")
    measure(*pinout, "--passivity-tol", "1e-3", *tx, "--freq", "1", reject="E_TOUCHSTONE_PASSIVITY")

    # Five-digit rounding of a matched 45 degree through adds 4.55 ppm.
    # Preserve the measured coefficient, including the small gain.
    matched = [*tx, "--port", "rx,0,50"]
    cable.write_text("# Hz S RI\n1 0 0 .70711 .70711 .70711 .70711 0 0\n2 0 0 1 0 1 0 0 0\n")
    measure(*pinout, *matched, reject="E_TOUCHSTONE_PASSIVITY")
    measure(*pinout, "--passivity-tol", "4e-6", *matched, reject="E_TOUCHSTONE_PASSIVITY")
    for extra in [[], ["--generic"]]:
        row = measure(*pinout, "--passivity-tol", "5e-6", *matched, *extra)
        info, = row["networks"]
        assert info["passivity"] == "tolerant" and info["passivity_gain_tolerance"] == 5e-6
        assert info["samples_over_default"] == 1
        z = .70711 + .70711j
        check(row["points"][0], [[0, z], [z, 0]])

    # Two identical complex columns give sigma_max = 2 * .50004.
    cable.write_text("# Hz S RI\n1 .50004 0 0 .50004 .50004 0 0 .50004\n")
    measure(*pinout, "--passivity-tol", "7e-5", *matched, reject="E_TOUCHSTONE_PASSIVITY")
    measure(*pinout, "--passivity-tol", "9e-5", *matched)
    for value in ["-1", "0", "nan", "inf", "1e-4dB", "1e-14", ""]:
        measure(*pinout, "--passivity-tol", value, *tx, reject="E_OPTION")
    for flags in [["--network-active"], ["--passivity-tol", "1e-4"]]:
        measure(*flags, *pinout, *tx, reject="E_OPTION")
        for first in [["--network-active"], ["--passivity-tol", "1e-4"]]:
            measure(*pinout, *first, *flags, *tx, reject="E_OPTION")

    # A unilateral gain stage followed by a matched 6 dB pad. Only
    # the stage may be active, regardless of where it occurs in argv.
    amp = Path(tmp)/"amp.s2p"
    stage = ["--network", amp, "tx,0,mid,0"]
    pad = ["--network", cable, "mid,0,rx,0"]
    amp.write_text("# Hz S RI\n1 0 0 0 4 0 0 0 0\n")
    cable.write_text("# Hz S RI\n1 0 0 .5 0 .5 0 0 0\n")
    measure(*stage, *pad, "--network-active", *matched, reject="E_TOUCHSTONE_PASSIVITY")
    row = measure(*stage, "--network-active", *pad, *matched)
    check(row["points"][0], [[0, 0], [2j, 0]])
    first, second = row["networks"]
    assert first["passivity"] == "active" and first["passivity_gain_tolerance"] is None
    assert second["passivity"] == "strict" and second["passivity_gain_tolerance"] == 1e-12
    measure(*stage, "--network-active", *pad, *matched, "--freq", "2", reject="E_TOUCHSTONE_RANGE")
    cable.write_text("# Hz S RI\n1 0 0 1.0001 0 1.0001 0 0 0\n")
    measure(*stage, "--network-active", *pad, *matched, reject="E_TOUCHSTONE_PASSIVITY")
    row = measure(*stage, "--network-active", *pad, "--passivity-tol", ".001", *matched)
    check(row["points"][0], [[0, 0], [4.0004j, 0]])

    # Nonzero reverse gain returns a signal through the AC load. The
    # 75 ohm termination reflects 1/5 back to the matched output.
    cable.write_text("# GHz S RI\n1 .1 0 0 4 .05 0 0 0\n")
    row = measure(*fixture, "--network-active", deck="Rload rx 0 75\n.ac freq=1G\n")
    check(row["points"][0], [[.1 + .05*4j/5]])
    cable.write_text("# Hz S RI\n1 0 0 nan 0 0 0 0 0\n")
    measure(*pinout, "--network-active", *matched, reject="E_TOUCHSTONE")
    # A DOS end-of-file character must not hide an invalid later sample.
    cable.write_bytes(b"# Hz S RI\r\n1 0 0 1 0 1 0 0 0\r\n\x1a\r\n2 0 0 nan 0 0 0 0 0\r\n")
    measure(*pinout, *matched, reject="E_TOUCHSTONE")
    # Even finite active RI inputs can overflow after a 45 degree rotation.
    huge = Path(tmp)/"huge.s1p"
    huge.write_text("# Hz S RI\n0 1.7e308 1.7e308\n2 1.7e308 -1.7e308\n")
    measure("--network", huge, "tx,0", "--network-active", "--network-delays", ".0625",
            *tx, "--freq", "1", reject="E_TOUCHSTONE_RANGE")

    # v1 with four ports uses receiver-major order. Directions differ.
    bus = Path(tmp)/"bus.s4p"
    bus.write_text("# Hz S RI\n1 0 0  .1 0  .2 0  .3 0\n  0 .2  0 0  0 0  0 0\n"
                   "  0 .1  0 0  0 0  0 0\n  0 .3  0 0  0 0  0 0\n")
    row = measure("--network", bus, "a,0,b,0,c,0,d,0",
                  "--port", "a,0,50", "--port", "b,0,50", "--port", "c,0,50", "--port", "d,0,50")
    check(row["points"][0], [[0, .1, .2, .3], [.2j, 0, 0, 0], [.1j, 0, 0, 0], [.3j, 0, 0, 0]])

replay(sys.argv[1])
