import argparse

from .oracles import regressions
from .runner import check


def main():
    parser = argparse.ArgumentParser(description="Replay the public analog circuit checks")
    parser.add_argument("--mirch", default="out/mirch")
    args = parser.parse_args()
    failed = False
    for case in regressions():
        issue = check(args.mirch, case)
        if issue:
            print(case.name, *issue)
            failed = True
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
