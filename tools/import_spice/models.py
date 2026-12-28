"""Validate SPICE model cards before emitting the native subset."""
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
    fields = {}
    for arg in args.split():
        key, sep, value = arg.partition("=")
        key = key.lower()
        if key in fields or not sep or key not in _MODELS[family]:
            raise ValueError(f"unexpected or repeated {model} field {arg!r}. Review the physical model")
        unit = _MODELS[family][key]
        if key == "level" and literal(value, "") != 1:
            raise ValueError("only level 1 JFET models translate")
        fields[key] = scope.read(row, value, unit, key in ("is", "n", "beta", "pb"))
        if key in ("lambda", "eg", "cgs", "cgd", "fc", "tnom"):
            scope.model_limits.append((row, key, value, unit))
    scope.models[name.lower()] = family
    params = " ".join(f"{k}={v}" for k, v in fields.items())
    return f".model {name} {model}" + (f" ({params})" if params else "")


def validate(scope, root):
    for row, key, token, unit in scope.model_limits:
        try:
            value = scope.number(token, unit, False, root, ())
            if key == "tnom":
                if float(value) <= -273.15:
                    raise ValueError("tnom must exceed absolute zero")
            elif value < 0 or (key == "fc" and float(value) > .95):
                raise ValueError(f"out-of-range model field {key}={token}")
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
