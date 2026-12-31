# How much charge is on the far side of the bond?

Try OpenROAD's two die extractions and bond SPEF together. Run from
the source root after `make`. The files are public regression fixtures.
The [connection map](bond.json), 50 Ω driver and 6 fF receiver are local.

```sh
mkdir -p out/spef
road=https://raw.githubusercontent.com/The-OpenROAD-Project/OpenROAD/4460b8d2aecd54f76ddc6b7095c270bd75c1940d
for file in 3dic_spef.a 3dic_spef.b 3dic_spef.bonds; do
    curl -fL "$road/openroad/dbSta/test/$file.spef" -o "out/spef/$file.spef"
done
cp bench/spef/bond.json out/spef/
python3 bench/spef/bond.py out/spef/bond.json
```

A 1 V ramp runs from 100 to 110 ps. The [replay](bond.py) inserts
the [assembly](../../docs/spef-assembly.md) into two hierarchical
instances, edits the bond and checks three measurements against a
hand-built ladder.

| Bond | Receiver 0.5 V rise | At 260 ps | First moment |
|---:|---:|---:|---:|
| 2 kΩ | 258.442 ps | 0.503516 V | 221.17 ps |
| 3 kΩ | 331.910 ps | 0.376926 V | 327.17 ps |

For a path of series resistors with shunts, the integral of input
minus output divided by the step height equals the sum of each
resistance times the capacitance downstream. The ramp itself removes
105 ps of normalized area from the 40 ns window. The remaining
deficit at 2 kΩ should be

```text
(50×108 + 10×108 + 10×107 + 2000×106 + 10×106 + 10×56) Ω fF = 221.17 ps
```

Differentiate the deficit with respect to the bond resistance and only
the downstream capacitance remains. Mirch's transient sensitivity gave
105.999999 fF for 100 fF of wiring and 6 fF of load. The crossing moved
73.469 fs/Ω locally, against 73.465 fs/Ω from ±1 Ω reruns.
This checks the assembly and derivative on a linear ladder with ample
settling time. It makes no prediction about the geometry of a real bond.
