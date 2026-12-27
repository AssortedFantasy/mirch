"""Sweep the process of a two-library path, including a deliberate mixed case."""
from pathlib import Path
import sys

from mirch import ProcessCorners, study


def report(label, result):
    low = result.value("recv_low", "V") * 1e3
    if result.status("dip") == result.status("recovery") == "no_crossing_in_window":
        event = "no crossing"
    else:
        width = result.value("recovery", "s") - result.value("dip", "s")
        event = f"{width * 1e12:.3f} ps below threshold"
    print(f"{label:12}  {low:7.3f} mV   {event}")


def main(mirch, project):
    with study(project / "stages.mi", mirch=mirch, osdi=project / "process.osdi",
               record=True) as board:
        group = ProcessCorners.bind(project, board.ask())
        mixed = board.edit("receiver.process.section", "ss").ask()
        report("receiver SS", mixed)
        try:
            group.check(mixed, "ss")
        except ValueError as error:
            print(f"Rejected as a whole-board SS result: {error}")
        else:
            raise RuntimeError("Expected a mixed-corner result")
        for section in group.sections:
            report("both " + section, group.ask(board, section))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Usage: python3 stages.py MIRCH PROJECT")
    main(sys.argv[1], Path(sys.argv[2]))
