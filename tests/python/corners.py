"""One manifest, two aliases and a wrong decision from a partial corner edit."""
import hashlib
import json
from pathlib import Path

from mirch import ProcessCorners, study

LIBRARY = """.lib tt
.model n nmos level=1 vto=.5 kp=200u
.endl tt
.lib ss
.model n nmos level=1 vto=.6 kp=200u
.endl ss
"""
CIRCUIT = """models left from "process.lib" section tt
models right from "copy.lib" section tt
net bus
source = V(bus, 0, 1V)
a = MOS(d=bus, g=bus, s=0, b=0, model=left.n, w=1um, l=1um)
b = MOS(d=bus, g=bus, s=0, b=0, model=right.n, w=1um, l=1um)
bias = op()
draw = bias.i(source.p)
"""


def check(test, mirch):
    library = Path("process.lib")
    copy = Path("copy.lib")
    deck = Path("pair.mi")
    manifest = Path("process.json")
    library.write_text(LIBRARY)
    copy.write_text(LIBRARY)
    deck.write_text(CIRCUIT)
    data = dict(schema="mirch.pdk.v1", engine="MOS1", sections=["tt", "ss"],
                library_sha256=hashlib.sha256(library.read_bytes()).hexdigest())
    manifest.write_text(json.dumps(data))
    with study(deck, mirch=mirch, record=True) as base:
        nominal = base.ask()
        corners = ProcessCorners.bind(".", nominal)
        test.assertEqual(corners.namespaces, ("left", "right"))
        test.assertEqual(corners.sections, ("tt", "ss"))
        mixed = base.edit("left.section", "ss")
        partial = mixed.ask()
        with test.assertRaisesRegex(ValueError, "right.section"):
            corners.check(partial, "ss")
        with test.assertRaisesRegex(ValueError, "left.section"):
            corners.ask(mixed, "tt")
        with test.assertRaisesRegex(ValueError, "Unknown section"):
            corners.ask(base, "ff")
        # New bytes at an old path affect only the next study.
        copy.write_text(LIBRARY.replace(".6", ".7"))
        slow = corners.ask(base, "ss", rail="bias.v(bus)")
        test.assertEqual(slow.value("rail", "V"), 1)
        # For each branch Id = (200 µA/V² / 2) (1 V − Vth)².
        for answer, microamps in [(nominal, 50), (partial, 41), (slow, 32),
                                  (corners.ask(base, "tt"), 50)]:
            test.assertAlmostEqual(answer.value("draw", "A") * 1e6, -microamps)
        manifest.write_text(json.dumps(dict(data, module_sha256="a" * 64)))
        with test.assertRaisesRegex(ValueError, "OSDI module"):
            ProcessCorners.bind(".", nominal)
    manifest.write_text(json.dumps(data))
    with study(deck, mirch=mirch, record=True) as replacement:
        row = replacement.ask()
        test.assertEqual(row.row["results"], nominal.row["results"])
        with test.assertRaisesRegex(ValueError, "differ from the sample"):
            corners.check(row, "tt")
        with test.assertRaisesRegex(ValueError, "right does not use"):
            ProcessCorners.bind(".", row)
    with study(deck, mirch=mirch) as plain:
        with test.assertRaisesRegex(ValueError, "record=True"):
            ProcessCorners.bind(".", plain.ask())
