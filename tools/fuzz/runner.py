"""Run the simulator and fail closed on missing results."""

import json
import math
import subprocess

from .oracles import Case


def compare(case: Case, result: dict, rc: int) -> tuple[str, str] | None:
    if result["solve"] != "ok":
        error = result.get("error", {})
        return error.get("code", "failed"), error.get("message", result["solve"])
    for name, target in case.targets.items():
        item = result["results"].get(name)
        if item is None or item.get("status") != "ok":
            return "missing." + name, str(item)
        value = item["value"]
        if item["unit"] != target.unit or type(value) not in (int, float) or not math.isfinite(value):
            return "invalid." + name, str(item)
        if abs(value - target.value) > target.atol:
            return "value." + name, (
                f"got {value!r}, expected {target.value!r} ± {target.atol} {target.unit}"
            )
    if rc or result["status"] != "ok":
        return "status", f"exit {rc}, {result['status']}"
    return None


def check(binary: str, case: Case) -> tuple[str, str] | None:
    try:
        p = subprocess.run([binary, "-"], input=case.deck, capture_output=True,
                           text=True, timeout=10)
    except OSError as exc:
        raise SystemExit(f"Cannot launch Mirch, {exc}") from exc
    except subprocess.TimeoutExpired:
        return "timeout", "exceeded 10 seconds"
    try:
        return compare(case, json.loads(p.stdout), p.returncode)
    except (ValueError, KeyError, TypeError, AttributeError, OverflowError) as exc:
        return "protocol", f"exit {p.returncode}, {exc}, {(p.stderr or p.stdout)[:300]}"
