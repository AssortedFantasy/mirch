"""Validate SPICE model cards before emitting the native subset."""
import math
import re

from .values import IDENTIFIER, literal


# Units on literals follow ngspice scales. Never send unreviewed fields to
# another simulator. In particular, an unmodeled noise term cannot disappear.
_DIODE = {"is": "A", "n": "", "tnom": "", "eg": "", "xti": ""}
_JFET = {**_DIODE, "level": "", "vto": "V", "beta": "", "lambda": "",
         "cgs": "F", "cgd": "F", "pb": "V", "fc": "", "tcv": "", "bex": ""}
_MODELS = {"d": _DIODE, "pjf": _JFET, "njf": _JFET}


def declare(scope, row, code):
    head = re.fullmatch(r"\.model\s+(" + IDENTIFIER + r")\s+([a-zA-Z0-9_]+)(.*)", code, re.I)
    if not head:
        raise ValueError("expected .model name type [(key=value ...)]")
    name, model, args = head.groups()
    family = model.lower()
    if family not in _MODELS:
        raise ValueError(f"unsupported model type {model}. Verify the equations and fields before translating")
    if name.lower() in scope.models:
        raise ValueError(f"duplicate model {name} in this scope")
    args = args.strip()
    if args.startswith("("):
        if not args.endswith(")"):
            raise ValueError(f"unterminated .model {name}")
        args = args[1:-1].strip()
    args = re.sub(r"\s*=\s*", "=", args)
    fields, limits = {}, {}
    for arg in args.split():
        key, sep, value = arg.partition("=")
        key = key.lower()
        if key in fields or not sep or key not in _MODELS[family]:
            raise ValueError(f"unexpected or repeated {model} field {arg!r}. Review the physical model")
        unit = _MODELS[family][key]
        if key == "level" and literal(value, "") != 1:
            raise ValueError("only level 1 JFET models translate")
        fields[key] = scope.read(row, value, unit, key in ("is", "n", "beta", "pb"))
        if family == "d" or key in ("lambda", "eg", "cgs", "cgd", "fc", "tnom"):
            limits[key] = value
    scope.model_limits.append((row, family, limits))
    scope.models[name.lower()] = family
    params = " ".join(f"{k}={v}" for k, v in fields.items())
    return f".model {name} {model}" + (f" ({params})" if params else "")


def _check_diode(fields):
    # Mirror src/diode.hpp at the only ambient the importer emits. A valid
    # TNOM alone cannot bound IS(T), and even exp(shift) can overflow while
    # IS(T) is representable. Use the native log-domain fallback.
    ambient = 300.15
    nominal = fields.get("tnom", 27) + 273.15
    n = fields.get("n", 1)
    saturation = fields.get("is", 1e-14)
    scale = n * ((1.380649e-23 / 1.602176634e-19) * ambient)
    if not scale or not math.isfinite(1 / scale):
        raise ValueError("diode N*kT/q is out of range at 27 °C")
    delta = (ambient - nominal) / nominal
    if not delta:
        return
    try:
        shift = fields.get("eg", 1.11) * delta / scale + fields.get("xti", 3) * math.log1p(delta) / n
        adjusted = (saturation * math.exp(shift) if abs(shift) < 700
                    else math.exp(math.log(saturation) + shift))
    except (OverflowError, ValueError):
        adjusted = math.nan
    if not (adjusted > 0 and math.isfinite(adjusted)):
        raise ValueError("temperature-adjusted diode IS is out of range at 27 °C. Check TNOM, IS, N, EG and XTI")


def validate(scope, root):
    for row, family, limits in scope.model_limits:
        try:
            fields = {}
            for key, token in limits.items():
                value = scope.number(token, _MODELS[family][key], key in ("is", "n"), root, ())
                fields[key] = float(value)
                if key == "tnom":
                    if fields[key] <= -273.15:
                        raise ValueError("tnom must exceed absolute zero")
                elif (key != "xti" and value < 0) or (key == "fc" and fields[key] > .95):
                    raise ValueError(f"out-of-range model field {key}={token}")
            if family == "d":
                _check_diode(fields)
        except ValueError as exc:
            row.status, row.detail = "blocked", str(exc)
    for row, model, expected in scope.circuit.model_refs:
        key = model.lower()
        # ngspice follows lexical definitions, Mirch looks through the
        # active instances. Remember precisely where lookup must terminate.
        owner = scope
        while owner and key not in owner.models:
            owner = owner.parent
        if owner is None or owner.models[key] not in expected:
            row.status = "blocked"
            row.detail = f"expected {' or '.join(expected)} model {model} in this or an enclosing scope"
        elif owner is not scope:
            scope.free_models.add((key, owner))
