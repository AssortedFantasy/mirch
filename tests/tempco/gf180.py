"""Optional GF180 check. Read local manufacturer wrappers without modifying the cache."""

from pathlib import Path
import json
import math
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.gf180.passives import Passives, wrapper, assignments, CORNERS


def deck(reader, family, prediction, temp):
    header, params, body, terminal, fox, rt1, c1, rb, rt2, c2 = wrapper(reader.sections["res"], family)
    # Statistical terms are multiplied by zero for these deterministic
    # corners. Keep the raw contact and substrate cards and their instances.
    p = assignments(params, ".param")
    assert p["r_vc1"] == p["r_vc2"] == "0"
    assert p["r_temp"] == "'1+r_tc1*(temper+dtemp-r_tnom)+r_tc2*(temper+dtemp-r_tnom)*(temper+dtemp-r_tnom)'"
    # The body is linear for these families. Move its explicit temperature
    # factor into native coefficients, eliminating only the zero voltage terms.
    prefix, expression = rb.split(" r=")
    assert expression == "'r_temp*r_n*(r_rsh0+r_vc1*abs(v(11,21))/r_n+r_vc2*abs(v(11,21))*abs(v(11,21))/r_n/r_n)'"
    rb = prefix+" r='r_n*r_rsh0' tc1=r_tc1 tc2=r_tc2 tnom=r_tnom dtemp=dtemp"
    lines = [f".param l=20u w=1u rsh_{family}={prediction['sheet_ohm']}",
             ".param sw_stat_global=0 res_mc_skew=0",
             f".param mc_rsh_{family}=0 mc_dw_{family}=0 mc_rt_{family}=0",
             header, params.split(" r_temp=")[0], body, terminal, fox, rt1, c1, rb, rt2, c2,
             f".ends {family}", f"X1 pad 0 0 {family}", "I1 0 pad 1u", f".temp {temp}", ".op",
             ".measure total v(pad)", ".measure left v(pad,X1.11)",
             ".measure right v(X1.21)", ".measure body v(X1.11,X1.21)"]
    return "\n".join(lines)+"\n"


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else ROOT/"out/mirch"
    cache = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT/"out/process/cache/gf180"
    reader = Passives(cache)
    # These raw-wrapper controls share the exact .param block below.
    # The full family sweep runs against original cards in the GF180 bench.
    for family in ("ppolyf_u_1k","ppolyf_u_2k"):
        for corner in CORNERS:
            for temp in (-40, 25, 125):
                predicted = reader.device(family, corner, 20e-6, 1e-6, temp_c=temp)
                circuit = deck(reader, family, predicted, temp)

                def run(*flags):
                    out = subprocess.run([binary, *flags, "-"], input=circuit, text=True,
                                         capture_output=True, timeout=10)
                    assert out.returncode == 0, (family, corner, temp, out.stdout, out.stderr)
                    return json.loads(out.stdout)

                devices = {d["name"].lower(): d for d in run("--inspect")["devices"]}
                for name in ["x1.c1", "x1.c2"]:
                    cap = devices[name]["value"]
                    assert math.isclose(cap, predicted["substrate_each_F"], rel_tol=2e-14), cap
                actual = run()["results"]
                for key, name in [("total", "total_ohm"), ("body", "body_ohm"),
                                  ("left", "terminal_each_ohm"), ("right", "terminal_each_ohm")]:
                    got = actual[key]["value"]
                    target = predicted[name]*1e-6
                    assert math.isclose(got, target, rel_tol=3e-12), (family, corner, temp, key, got, target)


if __name__ == "__main__":
    main()
