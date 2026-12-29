"""Numeric fields in reviewed ngspice input. No interpreter or dynamic calls."""
from decimal import Decimal, InvalidOperation, localcontext
import math
import re

NAME = r"[a-zA-Z][a-zA-Z0-9_]*"
# Op amps and package pins often contain + and -. Keep parameter names
# narrower so a subtraction can never be confused with a reference.
IDENTIFIER = r"[a-zA-Z][a-zA-Z0-9_+-]*"
NODE = r"[a-zA-Z0-9_][a-zA-Z0-9_+-]*!?"
PATH = rf"(?:[xX][a-zA-Z0-9_+-]*\.)*{NODE}"
NUMBER = re.compile(r"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)([a-zA-Z]*)")
SCALES = {"": 0, "t": 12, "g": 9, "meg": 6, "k": 3, "m": -3, "u": -6,
          "n": -9, "p": -12, "f": -15, "a": -18}


def literal(token: str, unit: str | None) -> Decimal:
    """In ngspice a leading scale wins over a unit, even in 1F."""
    match = NUMBER.fullmatch(token)
    if not match or len(token) > 128:
        raise ValueError(f"expected a decimal {unit or 'parameter'} literal, got {token!r}")
    base, tail = match.groups()
    tail = tail.lower()
    scale = "meg" if tail.startswith("meg") else tail[:1] if tail[:1] in SCALES else ""
    suffixes = ("", "v", "a", "s", "hz", "ohm", "f", "h") if unit is None else ("", unit.lower())
    if tail[len(scale):] not in suffixes:
        raise ValueError(f"unrecognized or ambiguous suffix in {token!r} for {unit or 'a parameter'}")
    try:
        with localcontext() as ctx:
            ctx.prec = 160
            value = Decimal(base)
            if not -308 <= value.adjusted() <= 308:
                raise ValueError(f"out-of-range literal {token!r}")
            value = value.scaleb(SCALES[scale]).normalize()
    except InvalidOperation as exc:
        raise ValueError(f"invalid literal {token!r}") from exc
    if value and not 2.2250738585072014e-308 <= abs(float(value)) <= 1.7976931348623157e308:
        raise ValueError(f"out-of-range literal {token!r}")
    return value


def positive(token, unit):
    x = literal(token, unit)
    if x <= 0:
        raise ValueError(f"expected positive {unit}, got {token!r}")
    return x


REFERENCE = re.compile(r"\{(" + NAME + r")\}")
_ATOM = re.compile(NAME + r"|(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?[a-zA-Z]*|[-+*/()]")


class Formula:
    """Check the scalar grammar and retain a post-order evaluation plan."""
    def __init__(self, token):
        if not token.startswith("{") or not token.endswith("}") or len(token) > 4096:
            raise ValueError("expected a braced arithmetic expression of at most 4096 characters")
        self.code, self.names, self.tokens = [], set(), []
        rest = token[1:-1].strip()
        while rest:
            match = _ATOM.match(rest)
            if not match:
                raise ValueError(f"unsupported arithmetic near {rest[:32]!r}. Use names, numbers, + - * / and parentheses")
            atom = match[0]
            self.tokens.append(atom)
            rest = rest[len(atom):].lstrip()
        self.position = 0
        self.parse(0, 0)
        if self.position != len(self.tokens):
            raise ValueError(f"unexpected {self.tokens[self.position]!r} in parameter arithmetic. Functions are unsupported")

    def take(self, choices):
        if self.position < len(self.tokens) and self.tokens[self.position] in choices:
            self.position += 1
            return self.tokens[self.position - 1]
        return None

    def parse(self, rank, depth):
        if depth > 32:
            raise ValueError("arithmetic nesting exceeds 32")
        if rank < 2:
            self.parse(rank + 1, depth)
            while op := self.take(("+", "-") if rank == 0 else ("*", "/")):
                self.parse(rank + 1, depth)
                self.code.append(op)
        elif sign := self.take(("+", "-")):
            self.parse(2, depth + 1)
            if sign == "-":
                self.code.append("negate")
        elif self.take(("(",)):
            self.parse(0, depth + 1)
            if not self.take((")",)):
                raise ValueError("missing ')' in parameter arithmetic")
        elif self.position < len(self.tokens):
            token = self.tokens[self.position]
            if re.fullmatch(NAME, token):
                self.names.add(token.lower())
                self.code.append(("name", token.lower()))
            else:
                value = literal(token, None)
                self.tokens[self.position] = str(value)
                self.code.append(float(value))
            self.position += 1
        else:
            raise ValueError("expected an operand in parameter arithmetic")

    def value(self, lookup):
        stack = []
        for op in self.code:
            if isinstance(op, float):
                stack.append(op)
            elif isinstance(op, tuple):
                stack.append(float(lookup(op[1])))
            elif op == "negate":
                stack[-1] = -stack[-1]
            else:
                b = stack.pop()
                if op == "+":
                    stack[-1] += b
                elif op == "-":
                    stack[-1] -= b
                elif op == "*":
                    stack[-1] *= b
                elif not b:
                    raise ValueError("division by zero in parameter arithmetic")
                else:
                    stack[-1] /= b
                if not math.isfinite(stack[-1]):
                    raise ValueError("non-finite parameter arithmetic")
        return Decimal(str(stack[0]))


def compact(code):
    """Lex before removing spaces so malformed 'a b' cannot become 'ab'."""
    def clean(match):
        token = match[0]
        if REFERENCE.fullmatch(token):
            return token
        return "{" + "".join(Formula(token).tokens) + "}"
    return re.sub(r"\{[^{}]*\}", clean, code)


def native_value(token):
    if not token.startswith("{"):
        return str(literal(token, None))
    if REFERENCE.fullmatch(token):
        return token
    return "{(" + "".join(Formula(token).tokens) + ")}"
