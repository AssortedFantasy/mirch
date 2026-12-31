# Can a quiet line exceed 125 mV?

On OpenSTA's public GCD extraction the first receiver of `_116_` sees
117.24 mV when its 72 direct neighbors rise together. Let each edge
start up to 150 ps later and the same receiver reaches **131.57 mV**.
The total coupling, loads, slew and drive strengths stay fixed.

## Replay a legal schedule

Run from the source root after `make`. Use Python 3.10+ with the standard library.

```sh
mkdir -p out/spef
sta=https://raw.githubusercontent.com/The-OpenROAD-Project/OpenSTA/80ffd6de1bec95ecd3b2db9fecfd841543eb8b07
curl -fL "$sta/examples/gcd_sky130hd.spef.gz" -o out/spef/gcd.spef.gz
curl -fL "$sta/test/ihp-sg13g2/designs/i2c.spef" -o out/spef/i2c.spef
python3 bench/spef/window.py out/spef/gcd.spef.gz _116_ --save out/gcd-window
python3 bench/spef/window.py out/spef/i2c.spef _0317_ --trap
```

The [script](window.py) attaches a 500 Ω driver at every launch pin and
3 fF at **every** receiver. The victim and non-neighbors are held low
through their drivers. Each direct neighbor gets a 1 V, 10 ps ramp
starting at 10 ps plus its delay. The entire extraction stays connected.
Search for the maximum from 0 to 400 ps. Change `--pin`, `--ohms`,
`--load-ff`, `--delay-ps` or `--rise-ps` to change the experiment.

```sh
out/mirch skew out/gcd-window/quiet.cir --limit 125m
out/mirch skew out/gcd-window/quiet.cir --all 0:150p --gap 100n --limit 125m
out/mirch run out/gcd-window/replay.cir
```

The second command exits 1 for a witnessed violation. Inspect
`out/gcd-window/schedule.json` for the source-to-net map and delays in
seconds. The replay shifts the PWL corners and asks for the voltage at
that instant and the maximum over the same window. `--trap` also
integrates the voltage at the witness using the general solver with
`rtol=1e-6`, `atol=1e-9`. This last check can take minutes.

| Extraction | Victim | Moving neighbors | Together | Independent | Trap replay difference |
|---|---|---:|---:|---:|---:|
| GCD | `_116_` | 72 | 117.240 mV | 131.573 mV | 10.5 nV |
| GCD | `req_rdy` | 62 | 121.362 mV | 137.530 mV | 11.7 nV |
| GCD | `req_msg[17]` | 4 | 196.114 mV | 196.181 mV | 187 nV |
| IHP I²C | `_0317_` | 35 | 90.169 mV | 102.808 mV | 30.9 nV |
| IHP I²C | `reset` | 19 | 55.706 mV | 59.423 mV | 10.9 nV |

The table uses the first load on each net. With `--all-pins`, the
[largest signal on `_116_`](snapshot.md) is **174.198 mV** at another
receiver. Use `--jobs` to search different receivers concurrently.

## Inspect the violating pulse

```sh
for run in quiet replay
do
  out/mirch run out/gcd-window/$run.cir --trace out/gcd-window/$run.npy \
    --trace-points 40001 --trace-probe peak
done
out/mirch plot out/gcd-window/quiet.npy out/gcd-window/replay.npy -o out/gcd-window/glitch.html
```

On the GCD example each row covers another 10 fs of simulated time.
The first trace stays below 125 mV. In the second, 1,531 rows exceed
the limit, from 98.44 through 113.74 ps. The continuous maximum is
at 103.229 ps. These are [samples of the projected trajectory](../../docs/trace.md#sample-a-passive-rc-waveform).
The skew search uses its own error analysis.

The requested interval width was 100 nV. The last column compares two
numerical evaluations of the chosen schedule. The separate trapezoidal
integration has its own timestep error and can lie outside the interval.
On Linux x86-64, reading the extraction, checking both timing assumptions,
writing the GCD replay and evaluating that replay with `--extract` took
about 1.8 s for `_116_`. The extra trapezoidal run used 22,478 steps.

The original dense solver stops at 96 free nodes. These circuits have
1,478 and 4,987. Each sparse solve checked 150 modes at one receiver.
The [numerical argument](../../tests/skew/rc.md) bounds the entire
continuous launch family. The independent [three-lane test](../../tests/skew/rc.py)
instead obtains the attainable peak from the two visible transverse
modes and the sine series of each longitudinal ladder.

The 125 mV budget is illustrative. There is no logical reachability
model here. A shared clock or a protocol can exclude the reported launch
pattern. Use `--delay Va,Vb=0:150p` for a pair known to move in lockstep.
A nonlinear driver can change the schedule and amplitude too. Replay
candidate events with the actual devices before making a timing decision.
