"""Compare fresh compact-geometry analyses before and after device setup reuse."""

import argparse
import json
import statistics
import subprocess
import time


def trial(binary):
    start = time.perf_counter()
    body = "Vd d 0 .7\nVg g 0 .7\n.model n nmos (level=54 version=4.8.3 vth0=.42)\n"
    body += "".join(f"M{k} d g 0 0 n w=600n l=180n\n" for k in range(512))
    body += ".op\n.measure current i(Vd)\n"
    cmd = ["/usr/bin/time", "-f", "%M", binary, "sensitivity", "--compact-geometry", "--json", "-"]
    p = subprocess.run(cmd, input=body, text=True, capture_output=True, check=True, timeout=30)
    result = json.loads(p.stdout)
    assert len(result["results"]["current"]["derivatives"]) == 1024
    return time.perf_counter()-start, int(p.stderr), result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before")
    parser.add_argument("after")
    args = parser.parse_args()
    data = {args.before: [], args.after: []}
    for i in range(5):
        for exe in (list(data) if i % 2 else reversed(data)):
            data[exe].append(trial(exe))
    baseline = data[args.before][0][2]
    for exe, rows in data.items():
        assert all(row[2] == baseline for row in rows), exe
        print(json.dumps(dict(executable=exe, seconds=statistics.median(x[0] for x in rows),
                              peak_kib=statistics.median(x[1] for x in rows),
                              trials=[x[:2] for x in rows])))


if __name__ == "__main__":
    main()
