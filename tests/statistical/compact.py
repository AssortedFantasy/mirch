"""Check a synthetic BSIM4 wrapper with mult, finger count and separate devices."""
from pathlib import Path
import sys
import tempfile

from scope import mirch, reference


PAIR = """.param draw=aunif(0,.02)
.model n nmos level=54 version=4.8.3 vth0=.43 u0=.05
.subckt pair p q offset mult=1 fingers=1
.param localoff={draw}
Voff offset 0 {localoff}
Vdd rail 0 1
Ra rail p {1k/mult}
Rb rail q 1k
Ma p rail 0 0 n w={fingers*1u} l=180n nf={fingers} m={mult} delvto={localoff}
Mb q rail 0 0 n w={fingers*1u} l=180n nf={fingers} delvto={localoff}
.ends
Xa a b x pair mult=3 fingers=2
Xb c d y pair
"""


def check(run):
    rows = run(PAIR,"abcdxy",16)
    for a,b,c,d,x,y in rows:
        # At a common drain voltage tripling m triples current and the
        # load conductance. Fingers affect the law but share one offset.
        assert abs(a-b) < 1e-6 and abs(c-d) < 1e-6, (a,b,c,d)
        assert 0 < a < c < 1 and x != y and max(abs(x),abs(y)) < .02
    return rows


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        binary = Path(sys.argv[1]).resolve()
        rows = check(lambda *args: mirch(binary,folder,*args))
        resized = mirch(binary,folder,PAIR.replace("mult=3 fingers=2","mult=1 fingers=1"),"xy",16)
        assert [r[-2:] for r in rows] == resized
        check(lambda *args: reference(Path(sys.argv[2]).resolve(),folder,*args))
