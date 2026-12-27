"""AC response of a compact chain of series-R, shunt-C sections."""

import cmath
from dataclasses import dataclass
import math


def _log1p(z):
    # Re(z) >= 0 for these passive RC products. Preserve tiny loading
    # terms which round away if we form 1 + z before taking the log.
    if abs(z) < 0.5:
        return complex(0.5 * math.log1p(2*z.real + abs(z)**2), cmath.phase(1+z))
    return cmath.log(1+z)


@dataclass(frozen=True)
class _Port:
    # Open-circuit input admittance, shorted-input output impedance,
    # and log of the open-circuit voltage transfer.
    y: complex = 0j
    z: complex = 0j
    log_t: complex = 0j

    def loaded(self, load):
        den = 1 + self.z * load
        return (self.y + cmath.exp(2*self.log_t) * load / den,
                self.log_t - _log1p(self.z * load))

    def then(self, other):
        y, forward = self.loaded(other.y)
        z = other.z + cmath.exp(2*other.log_t) * self.z / (1 + self.z * other.y)
        return _Port(y, z, forward + other.log_t)


def _positive_or_zero(x):
    # Bound intermediate products over at most 2**63 sections.
    if not (x == 0 or 1e-60 <= x <= 1e60):
        raise ValueError("expected zero or a value between 1e-60 and 1e60")


def _section(r, c, omega):
    _positive_or_zero(r)
    _positive_or_zero(c)
    _positive_or_zero(omega * c)
    y = 1j * omega * c
    den = 1 + r*y
    return _Port(y / den, r / den, -_log1p(r*y))


@dataclass(frozen=True)
class Probe:
    log_gain: complex
    downstream_admittance: complex

    @property
    def voltage(self):
        value = cmath.exp(self.log_gain)
        if value == 0:
            raise ArithmeticError("voltage underflow, use log_gain")
        return value

    @property
    def current(self):
        return self.voltage * self.downstream_admittance


def response(n, r, c, omega, probes, edits=None, load=0j):
    """Unit voltage at node 0. Section i spans i-1 to i, ending with C.

    edits maps 1-based section indices to (ohms, farads). load is the
    terminal admittance in siemens. At each requested node current flows
    into the next section, or the load at n, excluding the local shunt.
    """
    if type(n) is not int or not 1 <= n < 2**63:
        raise ValueError("expected 1 to 2**63-1 sections")
    _positive_or_zero(omega)
    _positive_or_zero(load.real)
    _positive_or_zero(load.imag)
    edits = {} if edits is None else edits
    probes = set(probes)
    if any(type(i) is not int or not 0 <= i <= n for i in probes):
        raise ValueError("probe index outside [0,n]")
    if any(type(i) is not int or not 1 <= i <= n for i in edits):
        raise ValueError("edit index outside [1,n]")

    powers = [_section(r, c, omega)]
    for _ in range(n.bit_length() - 1):
        powers.append(powers[-1].then(powers[-1]))

    def run(length):
        block = _Port()
        while length:
            bit = length & -length
            block = block.then(powers[bit.bit_length() - 1])
            length -= bit
        return block

    cuts = sorted({0, n, *probes, *edits, *(i-1 for i in edits)})
    admittance = {n: load}
    gain = {0: 0j}
    for k in range(len(cuts)-1, 0, -1):
        a, b = cuts[k-1], cuts[k]
        block = _section(*edits[b], omega) if b in edits else run(b-a)
        admittance[a], gain[b] = block.loaded(admittance[b])

    result = {}
    total = 0j
    for i in cuts:
        total += gain[i]
        if i in probes:
            result[i] = Probe(total, admittance[i])
    return result
