# A 4 Gb/s eye with crosstalk

Run [backplane.py](backplane.py) from the repository root after building
Mirch. The default run checks a stored [ngspice 47 replay](backplane-ng47.json).
Use the third command to regenerate the reference in a temporary directory.

```sh
python3 bench/line/backplane.py
python3 bench/line/backplane.py --generic
python3 bench/line/backplane.py --ngspice out/references/bin/ngspice-47 --step .025
```

Each design takes two cold processes. The timer starts before rendering
the first deck and ends after decoding and reducing both replies. It excludes
reference simulation and comparison. Add `--json` for per-design results,
steps, methods, errors and combined time. Regenerate the checked-in data
with `--ngspice PATH --step .05 --save-reference FILE`. Each reference
run uses a fresh temporary directory and relative tolerance 10⁻⁷.

## What would make you back-drill a via?

This example reworks the 4 Gb/s usability trial into six comparable
designs. Two 16-section π ladders have 28 nH, 11 pF to ground and 3.2 Ω
each. Every section includes 90 fF of coupling and k = 0.14 between
windings. Each side has a 1.4 nH lead, a 450 fF pad and a 1.1 pF receiver.
The branch after section 12 models an open via with three RLC sections.
The full via totals 1.8 nH, 900 fF and 150 mΩ. Back-drilling leaves 8% of
each. All losses and coupling are constant with frequency.

* Measure reflection looking into the victim link from 50 Ω. The other
  line has a 40 Ω near termination and a 50 Ω far termination. Take the
  worst S11 in 100 MHz to 3 GHz on a 50 MHz grid. ngspice drives the
  input with 1 V and computes the reflection from source current. Compare
  peak magnitudes in dB within 10⁻⁶ dB. The grid cannot exclude a narrow
  resonance between samples.
* Drive each input through 40 Ω with 35 ps 10–90% edges. The victim sends
  `0000101011110010` starting at 500 ps and the other line alternates half
  a bit later. Sample the receiver every 250 ps starting at 1265, 1325
  and 1385 ps. At each phase subtract the highest zero from the lowest
  one. Report the largest of the three signed openings. Check every
  sample, including losing phases, and both peaks over the full 6.2 ns
  to 5 µV against direct ngspice measurements. This is a deterministic
  pattern with three candidate phases. It says nothing about BER.
* The plain receiver keeps a 1 µΩ series connection. The contact is
  physically present even when its instantaneous drop becomes very small.
  The peaking circuit instead taps two 1.1 nH windings with k = 0.25,
  followed by 75 Ω to 0.5 V. The original trial puts 1 kΩ across the
  first peaking inductor. Its follow-up generator omits that damper.
  Compare both on the shortened via. Change `stub`, `jumper` or the excitation
  in `deck()` to challenge the result. Refresh the reference on any edit.

At base revision `e989348` the open receiver failed KCL at 2.305 ns.
After [retaining the contact current](../../docs/history/transient.md#micro-ohm-links-between-capacitive-nodes),
the open receiver has the largest eye here (960 mV) yet reaches 1.173 V
and −176 mV on a 1 V swing. The 75 Ω peaking circuit changes from
−4.98 dB and 507 mV with the full stub to −10.16 dB and 582 mV after
back-drilling. Adding the damper on the shortened via moves the peak
S11 from −10.156 to −10.215 dB and the best sampled eye from 582.491 to
582.647 mV. These are comparisons of these specific models and stimuli.
The six runs do not establish an optimum over all terminations.

## Find the bits that close the eye

The comparison script asks for all the individual readings to keep
the reference check independent. For a design sweep use the Python
helper. The following command starts with a deck containing no
measurement directives.

```sh
PYTHONPATH=python python3 - <<'PY'
from pathlib import Path
from tempfile import TemporaryDirectory
from bench.line.backplane import BITS, deck
from mirch import study
from mirch.eye import Eye

eye = Eye("v(rx)", BITS, ui=250e-12, first=(1265e-12, 1325e-12, 1385e-12))
with TemporaryDirectory() as directory:
    path = Path(directory) / "link.cir"
    path.write_text(deck("vtt75_tc2p2_damped").partition(".measure")[0] + ".end\n")
    with study(path, mirch="out/mirch") as link:
        for phase in eye.read(link.ask(**eye.probes)):
            print(phase.first, phase.height, phase.lowest_one, phase.highest_zero)
PY
```

The first phase wins with 582.647 mV. Bit 9 gives the lowest one and
bit 2 the highest zero, counting from zero. Waiting just 120 ps narrows
the gap to 352.098 mV and changes both limiting bits.

## Time and error

On the six-design fixture, three interleaved runs of the first two commands
above included Python startup, generation, twelve cold CLI requests,
decoding, reference checks and output. The order was automatic then
generic, generic then automatic, automatic then generic. Peak RSS is
the maximum process footprint reported by `/usr/bin/time -f '%e %M'`.
The build included the optional compact models. Every solve completed.

| Transient method | Wall seconds, median (range) | Peak RSS | Largest difference at 0.05 ps | At 0.025 ps |
| --- | ---: | ---: | ---: | ---: |
| [Radau IIA](../../tests/magnetics/README.md#sampling-a-coupled-link-inside-long-steps) | 0.56 (0.55–0.58) | 14.50 MiB | 0.849 µV | 0.213 µV |
| SDIRK2 via `--generic` | 5.12 (4.99–5.16) | 14.25 MiB | 0.426 µV | 0.683 µV |

Each difference is the maximum over 300 receiver readings against
ngspice 47 with the indicated step ceiling. Refining the reference
reverses the apparent accuracy ranking. The two methods can have
similar delay error at one reference setting. The reflection
comparisons differed by less than 3 × 10⁻⁸ dB in all six designs.
These are local timings on a shared host. Adding a waveform trace or a
threshold crossing changes the selected solver and the time to an answer.
