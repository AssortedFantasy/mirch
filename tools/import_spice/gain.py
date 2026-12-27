"""Static equivalent for the standard XSPICE voltage gain model."""
from dataclasses import dataclass
from decimal import Decimal
import re

from .values import NAME, NODE


@dataclass(frozen=True)
class Gain:
    gain: Decimal | str = Decimal(1)
    in_offset: Decimal | str = Decimal(0)
    out_offset: Decimal | str = Decimal(0)

    @classmethod
    def parse(cls, line, row, scope):
        match = re.fullmatch(r"\.model\s+(" + NAME + r")\s+gain\s*\((.*)\)", line, re.I)
        if not match:
            raise ValueError("only standard static .model NAME gain(...) can be reduced to linear sources")
        fields = {}
        args = re.sub(r"\s*=\s*", "=", match[2])
        for item in args.split():
            key, sep, value = item.partition("=")
            key = key.lower()
            if not sep or key in fields or key not in ("gain", "in_offset", "out_offset"):
                raise ValueError("expected distinct gain, in_offset or out_offset literals")
            fields[key] = scope.read(row, value, "" if key == "gain" else "V")
        return match[1].lower(), cls(**fields)

    def describe(self):
        return f"Static voltage gain. Vout = {self.out_offset} + {self.gain} * (Vin + {self.in_offset})"


# XSPICE gain's default ports are single-ended voltages. Restrict explicit
# types to voltages too. Current ports have different constitutive equations.
_PORT = r"(?:(?:%v\s+)?(" + NODE + r")|%vd\(\s*(" + NODE + r")\s*,\s*(" + NODE + r")\s*\))"
_INSTANCE = re.compile(r"(" + NAME + r")\s+" + _PORT + r"\s+" + _PORT + r"\s+(" + NAME + ")", re.I)


def expand(circuit, line, models, private):
    match = _INSTANCE.fullmatch(line)
    if not match:
        raise ValueError("only two voltage ports and a standard gain model translate on an A instance")
    name, vi, ip, im, vo, op, om, model = match.groups()
    key = name.lower()
    if key in circuit.devices:
        raise ValueError(f"duplicate device {name}")
    if model.lower() not in models:
        raise ValueError(f"expected a standard gain model for {model}")
    m = models[model.lower()]
    if vi:
        ip, im = vi, "0"
    if vo:
        op, om = vo, "0"
    pins = (ip, im, op, om)
    for pin in pins:
        if pin.lower() in ("null", "gnd"):
            raise ValueError(f"unsupported gain port {pin!r}")
        if pin.lower() in private:
            raise ValueError(f"gain equivalent needs a private node named {pin}")
        circuit.nodes.setdefault(pin.lower(), pin)

    # Negative terminals retain their original references. Keep offset
    # sources separate to avoid folding an ill-conditioned decimal sum.
    cards = []
    for side, offset in (("in", m.in_offset), ("out", m.out_offset)):
        if not offset:
            continue
        ref = f"ref_{side}_{name}"
        source = "V_" + ref
        if ref.lower() in circuit.nodes or source.lower() in circuit.devices:
            raise ValueError(f"rename {ref} or {source} to avoid a gain equivalent name collision")
        private.add(ref.lower())
        cards.append(f"{source} {ref} {ip if side == 'in' else om} {offset}")
        if side == "in":
            ip = ref
        else:
            om = ref
    if "e_gain_" + key in circuit.devices:
        raise ValueError(f"rename E_gain_{name} to avoid a gain equivalent name collision")
    cards.append(f"E_gain_{name} {op} {om} {ip} {im} {m.gain}")
    circuit.devices[key] = "\n".join(cards)
    return circuit.devices[key]
