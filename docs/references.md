# Compare Mirch with other simulators

The core build and ordinary tests run offline. Start with a circuit that has
an independent answer. The [RC benchmark](../bench/rc/README.md) scores each
engine against the exact solution, checks current direction and tests whether
splitting a capacitor changes the answer.

```sh
make -j4
python3 bench/rc/run.py --engines mirch generic --show --waveforms
```

To add an external solver, use the steps below from the project root. All
generated files go under ignored `out/` by default. A sibling checkout is
unnecessary. For transistor models *inside* Mirch, use the separate
[model builder](models.md) and [process kit guide](pdk.md).

## Build ngspice 47

The builder supports Linux x86-64 and ARM64. On Ubuntu, the additional
build dependencies can be installed during environment setup with

```sh
sudo apt-get install build-essential git ca-certificates tar autoconf automake \
  libtool bison flex libreadline-dev libncurses-dev
```

Run the build as your regular user. Only `--fetch` requests network access.
It reuses the model builder's cache in `out/model-sources/ngspice` or fetches
the [upstream Git source](https://ngspice.sourceforge.io/gitaccess.html).
The install step runs the upstream build scripts and verifies the result.
You can rerun verification offline at any time.

```sh
python3 tools/references.py install --fetch -j4
python3 tools/references.py verify
python3 bench/rc/run.py --refs out/references/bin --engines mirch generic ngspice \
  --show --waveforms --output out/references/rc.jsonl
```

Look for zero failures and a worst score ≤ 1 in every row. Each score is the
largest absolute error divided by its budget. The default paths cover a cold
start, repeated parameter changes, edits to topology and a split capacitor.
The final waveform checks use two grids. This is an RC accuracy check. Use
[repeated runs at matched error](experiments.md) for performance claims.

* **Source.** The builder requires tag `ngspice-47`'s commit
  `a80f6e3e95d51534905b1f23410a951802666656` from [the model pin](../tools/models.py).
  It compiles a fresh Git archive of that commit, ignoring working tree edits.
  For a preloaded Git checkout at `DIR/ngspice`, replace `--fetch` with
  `--sources DIR`. Omit both to use the cache offline.
* **Recipe.** GCC `-O2` (also `-m64` on x86-64), KLU, XSPICE and OSDI,
  without X11 or FFTW3.
  One four-job build from cached sources took 84 seconds. The largest child
  used about 200 MiB of resident memory. Allow several hundred MiB of scratch
  disk space. The source cache and installation occupied about 90 and 9 MiB
  respectively after the build.
* **Evidence.** Keep `out/references/ngspice-47/build.json` alongside the
  comparison log. It records the revision, configure flags, compiler, version
  output and executable SHA-256. Build dates and paths can change the hash.
  `verify` checks the recorded digest and recipe, then runs the cold and split
  cases and requires an active KLU solver. Success is silent. This detects
  local drift. Use trusted sources and installations.
* **Troubleshooting.** The build prints its log path. To rebuild without
  disturbing an existing installation, pass a fresh `--prefix DIR` to
  `install` and `verify` and use `--refs DIR/bin` for the comparison. Choose
  a simple absolute path without spaces. The builder never replaces an
  existing installation. Run `python3 tools/references_test.py` to exercise
  its failure checks offline.

## Use an existing simulator or add Xyce

The RC runner accepts `--refs DIR` containing the executables named
`ngspice-47` and/or `Xyce-7.10.0`. Only the requested engines are needed.
For ngspice, check `-v` for 47 and KLU. For Xyce, use the serial 7.10.0
executable from [Sandia's downloads](https://xyce.sandia.gov/downloads/)
or follow the [build guide](https://xyce.sandia.gov/documentation-tutorials/building-guide/)
with [Release-7.10.0](https://github.com/Xyce/Xyce/tree/Release-7.10.0),
commit `a592a42ae7472151d1c8e3bca0ca62d27476f2f3`.

For example, if `Xyce` is on your path and `Xyce -v` reports 7.10.0, run

```sh
mkdir -p out/references/bin
ln -s "$(command -v Xyce)" out/references/bin/Xyce-7.10.0
python3 bench/rc/run.py --refs out/references/bin --engines mirch generic xyce \
  --show --waveforms --output out/references/rc-xyce.jsonl
```

Add `ngspice` to the engine list to compare both at once. For reproducible
reports, pass paths explicitly, include version output and record any wrapper
and underlying binary separately. A wrapper's digest covers only the wrapper.
`tools/references.py verify` covers the ngspice installation it built.

Without an explicit path, the RC runner looks for each engine first in
`out/references/bin` and then in the older local layout `../mirch-references/bin`.
Use `--refs out/references/bin` to limit lookup to one directory. An explicit
override allows other builds with a warning. Label the actual versions in
your report. Other benchmarks may take an executable path directly. See
each script's `--help`.

For upstream example decks, the source cache contains
`out/model-sources/ngspice/examples`. The optional
[sparse replay](../bench/linear/README.md) uses SuiteSparse development
files directly. Install `pkg-config` and `libsuitesparse-dev` on Ubuntu or
supply `--include DIR` containing `klu.h` and `--lib DIR` containing `libklu.so`.
