"""Keep the first actionable failure visible without replaying whole compiler logs."""

import re
import sys


PRIMARY = re.compile(
    r": (?:fatal )?error:|undefined reference|unresolved external|Assertion .* failed|"
    r"^\w*(?:Error|Exception):|(?:^|\s)(?:Killed|Segmentation fault|Terminated)\b|"
    r"^E_[A-Z_]+\b")
ANSI = re.compile(r"\x1b\[[0-9;]*m")


def brief(log):
    """Read bounded chunks from an existing binary log, leaving its bytes intact."""
    log.seek(0)
    tail = []
    context = ""
    focused = []
    while block := log.readline(8192):
        line = ANSI.sub("", block.decode("utf-8", "replace")).strip()
        if not line:
            continue
        line = line[:240]
        tail = tail[-3:] + [line]
        # Nested make check runs already contain a precise replay and log.
        if re.match(r"^\S+ failed \(exit ", line):
            focused = [line]
        elif focused:
            focused.append(line)
            if line.startswith("Log ") or len(focused) == 6:
                return focused
        elif "required from " in line or line.startswith('File "'):
            context = line
        elif PRIMARY.search(line):
            return [context, line] if context else [line]
    return focused or tail


if __name__ == "__main__":
    with open(sys.argv[1], "rb") as log:
        print(*brief(log), sep="\n", file=sys.stderr)
