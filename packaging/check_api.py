"""Run under isolated Python, with no simulator on PATH."""
from concurrent.futures import ThreadPoolExecutor
from importlib import metadata
from pathlib import Path
from threading import Barrier
import math
import sys

_, archive, version, digest, kind, *modules = sys.argv
kit = Path(archive)
if kind == "archive":
    sys.path.insert(0, str(kit / "python"))

import mirch

package = Path(mirch.__file__).resolve().parent
if kind == "wheel":
    assert package.is_relative_to(Path(sys.prefix).resolve()), package
    assert metadata.version("mirch") == version
    runtime = package / "_runtime"
    for module in (kit / "python/mirch").glob("*.py"):
        assert (package / module.name).read_bytes() == module.read_bytes(), module
else:
    assert package == kit / "python/mirch", package
    runtime = kit
assert mirch.__version__ == version
assert mirch.find_mirch() == runtime / "bin" / ("mirch.exe" if sys.platform == "win32" else "mirch")

# Exercise the exact published example, including implicit library discovery.
readme = (runtime / "README.md").read_text(encoding="utf8")
exec(readme.split("```python\n")[1].split("```")[0])
assert math.isclose(voltage[0], 2/3, rel_tol=1e-10)
assert math.isclose(jacobian[0], -2/9000, rel_tol=1e-10)
library = {"win32": "libmirch.dll", "darwin": "libmirch.dylib"}.get(sys.platform, "libmirch.so")
assert Path(sim._lib._name) == runtime / "lib" / library
assert (runtime / "lib" / library).read_bytes() == (kit / "lib" / library).read_bytes()
with mirch.NativeSession(runtime / "examples/mirror.cir", ["Vout.dc"], {"drain": "A"}) as mirror:
    currents, _ = mirror.evaluate([0.8], jacobian=False)
    assert math.isclose(currents[0], -95.85622e-6, rel_tol=1e-5), currents
if modules:
    sys.path.insert(0, str(runtime))
    from tools import models
    from hashlib import sha256
    module = Path(modules[0])
    data = module.read_bytes()
    assert models.WINDOWS_X64 and models.native_module(module, sha256(data).hexdigest()) == data
    with mirch.NativeSession("flow.cir", ["N1.area"], {"v2": "V"},
                             osdi=modules) as device:
        voltage, jacobian = device.evaluate([1.0])
        assert math.isclose(voltage[0], 1.75) and math.isclose(jacobian[0], -.75, rel_tol=1e-8)
# The DLL runs under the host interpreter's code page. Deck paths use
# UTF-8 even when a narrow Windows file open would choose another encoding.
named = Path("café 測試.mi")
named.write_bytes((kit / "examples/filter.mi").read_bytes())
with mirch.NativeSession(named, ["rail"], {"final": "V"}, experiment="charge") as session:
    values, _ = session.evaluate([1.], jacobian=False)
    assert math.isclose(values[0], 1 - math.exp(-5), rel_tol=1e-5), values
with mirch.Differentiable(divider, ["R1.r"], {"v": "V"}) as solver:
    assert math.isclose(solver([1000.])[0][0], 2/3)

# Exercise parallel stream workers, including an invalid edit and recovery.
with mirch.study(divider, record=True) as base:
    cases = [base.edit("R1.r", r) for r in (500, 1000, "bad", 2000)]
    first, second, rejected, last = mirch.ask_many(cases, jobs=2)
    assert isinstance(rejected, mirch.CaseError) and rejected.solve == "not_run", rejected
    assert rejected.code == "E_NUMBER", rejected
    for row, expected in zip((first, second, last, base.ask()), (0.8, 2/3, 0.5, 2/3)):
        assert row.row["record"]["build"]["sha256"] == digest, row
        assert math.isclose(row.value("v", "V"), expected), row


ready = Barrier(2, timeout=20)


def concurrent_session(r):
    with mirch.NativeSession(divider, ["R1.r"], {"v": "V"}) as session:
        ready.wait()
        try:
            session.evaluate([-r])
        except mirch.NativeError as error:
            assert error.code == "E_RANGE" and "R1" in error.message, error
        else:
            raise AssertionError("negative resistance accepted")
        values, slopes = session.evaluate([r])
        assert math.isclose(values[0], 2000 / (r + 2000)), values
        assert math.isclose(slopes[0], -2000 / (r + 2000)**2), slopes


with ThreadPoolExecutor(max_workers=2) as workers:
    list(workers.map(concurrent_session, [500, 4000]))
