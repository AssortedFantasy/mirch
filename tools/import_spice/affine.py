"""SPICE's constant plus one linear term per POLY control."""
import re

from .values import NODE


V_SOURCE = r"[vV][a-zA-Z0-9_+-]*"
_PAIR = re.compile(rf"({NODE})(?:\s*,\s*|\s+)({NODE})")
_SENSOR = re.compile(rf"({V_SOURCE})")
_OPEN = re.compile(r"\(\s*")
_CLOSE = re.compile(r"\s*\)")
_SPACE = re.compile(r"\s*")


def polynomial(text, kind, read):
    """Parse the control list, never discard higher order coefficients."""
    head = re.match(r"poly\s*\(\s*([0-9]{1,4})\s*\)\s*", text, re.I)
    if not head or not 1 <= int(head[1]) <= 1024:
        raise ValueError("POLY needs 1 to 1024 controls")
    count = int(head[1])
    voltage = kind in "EG"
    pins, sensors = [], []
    terms = [f"POLY({count})"]
    position = head.end()
    for _ in range(count):
        grouped = _OPEN.match(text, position)
        if grouped:
            position = grouped.end()
        control = (_PAIR if voltage else _SENSOR).match(text, position)
        if not control:
            raise ValueError("expected a POLY voltage pair" if voltage else "expected a POLY voltage source name")
        position = control.end()
        if grouped:
            close = _CLOSE.match(text, position)
            if not close:
                raise ValueError("missing closing parenthesis in POLY control")
            position = close.end()
        if position < len(text) and not text[position].isspace():
            raise ValueError("separate POLY controls and coefficients with spaces")
        position = _SPACE.match(text, position).end()
        if voltage:
            pins.extend(control.groups())
            terms.append(f"({control[1]},{control[2]})")
        else:
            sensors.append(control[1])
            terms.append(control[1])
    coefficients = text[position:].split()
    if len(coefficients) != count + 1:
        raise ValueError(f"affine POLY({count}) requires one constant and exactly {count} gains")
    terms.append(str(read(coefficients[0], "V" if kind in "EH" else "A")))
    unit = {"G": "S", "H": "Ohm", "E": "", "F": ""}[kind]
    terms.extend(str(read(token, unit)) for token in coefficients[1:])
    return " ".join(terms), pins, sensors
