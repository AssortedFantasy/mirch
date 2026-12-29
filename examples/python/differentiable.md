# Fit a loaded RC filter from a single tone

A source drives a 2 kΩ load through a series resistor. A capacitor
shunts the load. At 132.629 kHz and 1 V drive, the measured amplitude
is about 282.84 mV and the phase is −45°. Can those two readings
determine both unknown parts?

For an ideal source, write `H = 1 / (1 + R/2000 + jωRC)`.
The real part of `1/H` determines R, then the imaginary part determines
C. With no resistive load, only the product RC would be observable.
Two measurements alone do not guarantee two independent constraints.

The [Python example](differentiable.py) starts at 1 kΩ and 3 nF.
SciPy uses both rows of the Jacobian to recover **3 kΩ and 1 nF**.
PyTorch and JAX differentiate the same loss at the starting point.
Run whichever libraries you have installed. The ordinary Mirch client
needs none of them.

```sh
make -sj4
export PYTHONPATH=python
python3 examples/python/differentiable.py scipy
python3 examples/python/differentiable.py torch
python3 examples/python/differentiable.py jax
```

For [in-process simulation](../../lib/README.md), build `make shared` and
append `--library out/libmirch.so` to a command above. The default uses a
persistent solver process. Both evaluate the measurements **with** the
Jacobian on the same trajectory. Use trusted decks and modules in process.

## One gradient through a real circuit

```python
import torch
from mirch import Differentiable

with Differentiable("examples/filter.mi", {"dut.r": "Ohm", "dut.c": "F"},
                    {"lag": "deg"}, experiment="bandwidth") as sim:
    x = torch.tensor([1000., 1e-9], dtype=torch.float64, requires_grad=True)
    sim.torch(x)[0].backward()
    print(x.grad)  # degrees per ohm and degrees per farad
```

`sim.torch(x)` takes a dense CPU float64 vector. `sim.jax(x)` takes a
float64 JAX vector with `jax_enable_x64` enabled. Both return a vector
in declared output order and support first-order reverse mode. The
pullback multiplies the incoming weights by the saved Jacobian. It does
not run the solver again. Avoid Hessian and forward-mode requests.

JAX uses a stateful host callback. Build and run JIT functions inside the
session and wait for their results before leaving it. Callbacks run on
the host even with accelerator arrays. A failed solve raises, possibly
wrapped by the framework. Inspect `sim.derivative_scope` after the solve
for numerical partials. See [units and event selection](../../docs/stream.md#read-a-jacobian-from-python).

## Cross-check the pullback

The example uses kΩ and nF as host coordinates and converts to Ω and F
inside the differentiated function. It divides the amplitude and phase
residuals by 0.4 V and 45° before forming half their squared norm.
Both frameworks give a loss of 0.05995395 and slopes 0.01060891 per kΩ
and 0.02679696 per nF at the starting point. The [independent check](../../tests/python/autograd.py)
also varies the load and verifies a non-square pullback at three points
from the analytic complex transfer. Run it with either backend.

```sh
python3 tests/python/autograd.py torch
python3 tests/python/autograd.py jax --library out/libmirch.so
python3 tests/python/native_diff.py out/mirch out/libmirch.so
```

## Does a FinFET receiver get faster with one more fin?

Try the [BSIM4 driver and FinFET receiver](../../models/mixed/buffer.cir)
with the [mixed build](../../docs/models.md) and its trusted BSIM-CMG
module. The same interface handles a first rising crossing.

```python
import torch
from mirch import Differentiable

with Differentiable("models/mixed/buffer.cir", ["Mfn.nfin", "Mbp.w"],
                    {"output_rise": "s"}, osdi="out/models/bsimcmg.osdi") as sim:
    x = torch.tensor([3., 2e-6], dtype=torch.float64, requires_grad=True)
    sim.torch(x)[0].backward()
    print(x.grad, sim.derivative_scope)
```

The first rise at 220.8775 ps is **later** for a larger receiver NMOS.
Both JAX and PyTorch gave a local slope of +0.4255 ps per fin and
+0.02345 ps per nm of driver PMOS width. Compact geometry partials
are numerical, and the fin-count model is continuous. The first slope
predicts a 0.4255 ps change. A fresh four-fin simulation gives 221.3127 ps,
a change of 0.4352 ps. These are model predictions at one bias and load.

The [check](../../tests/python/mixed_diff.py) perturbs each input ±0.1%,
re-solves with fresh time grids, compares all four slopes for both the
driver fall and the output rise, and checks a whole-fin edit. From the
checkout root, with `make shared NATIVE=models` completed, run

```sh
python3 tests/python/mixed_diff.py out/mirch out/models/bsimcmg.osdi --library out/libmirch.so
```

## How much time does the native interface save?

The [paired script](../../bench/gradients/python_session.py) builds a
loaded RC filter, selects Rin and C, requests values and their Jacobian,
then checks them against the complex divider or the charging exponential.
Each timed job starts and exits Python. A sweep keeps one session open for
64 design vectors. The edit job solves once, adds a parallel load and
opens a second session.

```sh
make -sj4 all shared NATIVE=core
python3 bench/gradients/python_session.py out/mirch out/libmirch.so --repeat 9
```

Median wall time in milliseconds across nine alternating pairs at
`625dc6e`, core build, GCC 13.3, Python 3.12 on one pinned x86-64
Linux CPU with warm filesystem caches. Each cell shows stream → native.

| Outputs | Single vector | 64 vectors | New load |
|---|---:|---:|---:|
| AC magnitude and phase | 40.0 → 34.8 | 49.8 → 36.8 | 48.2 → 37.0 |
| 1 µs transient sample | 45.9 → 38.2 | 74.0 → 49.8 | 53.3 → 39.4 |

All jobs completed. Both paths gave maximum relative errors below
7 × 10⁻¹⁶ for AC and 1.53 × 10⁻⁵ for the transient, including slopes.
Peak Python RSS reached 18 MiB for the stream client and 22.5 MiB in
process. The separate solver child also reported up to 18 MiB, which
can include inherited memory before exec. These peaks cannot be added
to infer simultaneous use.

On the AC sweep the median **after imports** was 15.7 → 2.9 ms.
The native backend can share a physical adjoint across these two
coordinates, while the stream requests them individually. The comparison
includes both that difference and communication. Large nonlinear circuits
can spend most of their time solving the equations.
