"""Synthesize a passive, symmetric pair of uniform coupled transmission lines."""

from dataclasses import dataclass
import math
from typing import Iterable

from .channel import Ladder, _name, _poles, _quantity, rlgc


@dataclass(frozen=True)
class CoupledLine:
    """Even/odd modal checks and physical parameters for the whole pair."""

    even: Ladder
    odd: Ladder
    l: float
    k: float
    mutual_c: float
    mutual_g: float

    @property
    def sections(self) -> int:
        """Largest section count of the two modes."""
        return max(self.even.sections, self.odd.sections)

    @property
    def max_error(self) -> float:
        """Larger sampled S error of the two modes."""
        return max(self.even.max_error, self.odd.max_error)

    def subckt(self, name: str) -> str:
        """Emit native cards in near A, near B, far A, far B, return order."""
        _name(name)
        lines = [f"* Coupled {self.even.method} pair to {self.even.max_hz} Hz at {self.even.ohms} ohms",
                 f"* Sampled maximum S error even {self.even.max_error}, odd {self.odd.max_error}"]
        split = self.even.method == "split"
        if split:
            lines.extend([self.even.subckt(f"{name}_even"), self.odd.subckt(f"{name}_odd")])
        lines.append(f".subckt {name} txa txb rxa rxb ref")
        if split:
            lines.extend([f"Xe txe rxe ref {name}_even", f"Xo txo rxo ref {name}_odd"])
            self._transform(lines)
        else:
            self._pi(lines)
        return "\n".join([*lines, ".ends", ""])

    @staticmethod
    def _transform(lines):
        # KCL at u sets the modal voltage (Va ± Vb)/2. Its own voltage
        # represents modal current into the delay network, which returns
        # to the pins as Ia = Ie + Io and Ib = Ie - Io. At each end
        # Va Ia + Vb Ib = 2(Ve Ie + Vo Io), so the transform adds no gain.
        for end in ("tx", "rx"):
            for mode, sign in (("e", 1), ("o", -1)):
                p = end + mode
                u = "u" + p
                lines.extend([f"Ga{p} ref {u} {end}a ref 1",
                              f"Gb{p} ref {u} {end}b ref {sign}",
                              f"Gv{p} {u} ref {p} ref 2",
                              f"Gi{p} ref {p} {u} ref 1",
                              f"Gp{p} {end}a ref {u} ref 1",
                              f"Gq{p} {end}b ref {u} ref {sign}"])

    def _pi(self, lines):
        # Both conductors share a spatial mesh. Positive k means both
        # dots face the transmitters. Place half a shunt at each end.
        n = self.sections
        for i in range(n + 1):
            x = "tx" if i == 0 else "rx" if i == n else f"p{i}"
            y = "rx" if i + 1 == n else f"p{i+1}"
            weight = 2*n if i in (0, n) else n
            for pin in ("a", "b"):
                v = x + pin
                self.even._shunt(lines, v, v, weight)
                if i < n:
                    self.even._series(lines, v, v, y+pin, self.l)
            if self.mutual_c:
                lines.append(f"Cm{x} {x}a {x}b {self.mutual_c/weight}")
            if self.mutual_g:
                lines.append(f"Rm{x} {x}a {x}b {weight/self.mutual_g}")
            if i < n and self.k:
                lines.append(f"K{x} L{x}a L{x}b {self.k}")


def coupled_rlgc(*, length_m: float, r_per_m: float, l_per_m: float, g_per_m: float,
                 c_per_m: float, ohms: float, max_hz: float, max_error: float,
                 mutual_l_per_m: float = 0., mutual_c_per_m: float = 0.,
                 mutual_g_per_m: float = 0., method: str = "pi",
                 min_sections: int = 1, max_sections: int = 1024,
                 conductor_poles: Iterable[tuple[float, float]] = (),
                 dielectric_poles: Iterable[tuple[float, float]] = ()) -> CoupledLine:
    """Choose two passive modal ladders against the distributed line.

    Equal conductors share an ideal return. L is self inductance, M is
    signed mutual inductance (both dots face TX). C and G run to return.
    Mutual C and G are additional branches between conductors. Use SI
    quantities per metre, with ohms defining the single-ended S reference.
    The error applies at sampled frequencies, separately for each mode.
    Optional conductor and dielectric poles as in rlgc() apply equally
    to both wires. The mutual terms are independent of frequency.
    """
    length = _quantity(length_m, "length in metres")
    l = _quantity(l_per_m, "self henries per metre")
    c = _quantity(c_per_m, "farads per metre")
    g = _quantity(g_per_m, "siemens per metre", zero=True)
    m = mutual_l_per_m
    if (isinstance(m, bool) or not isinstance(m, (int, float)) or not abs(m) < l):
        raise ValueError("Expected absolute mutual inductance below self inductance")
    cm = _quantity(mutual_c_per_m, "mutual farads per metre", zero=True)
    gm = _quantity(mutual_g_per_m, "mutual siemens per metre", zero=True)
    if ((m and (l+m == l or l-m == l or abs(m/l) >= 1)) or
            (cm and c+2*cm == c) or (gm and g+2*gm == g)):
        raise ValueError("Modal parameters cannot resolve the requested coupling")
    shared = dict(length_m=length, r_per_m=r_per_m, ohms=ohms, max_hz=max_hz,
                  max_error=max_error, method=method, max_sections=max_sections,
                  conductor_poles=_poles(conductor_poles, "ohms", 1.),
                  dielectric_poles=_poles(dielectric_poles, "farads", 1.))
    while True:
        even = rlgc(l_per_m=l+m, c_per_m=c, g_per_m=g, min_sections=min_sections, **shared)
        odd = rlgc(l_per_m=l-m, c_per_m=c+2*cm, g_per_m=g+2*gm, min_sections=min_sections, **shared)
        if method == "split" or even.sections == odd.sections:
            break
        # Recheck on the common mesh instead of assuming that refinement
        # improves the sampled reflection at every frequency.
        min_sections = max(even.sections, odd.sections)
    endpoints = 2 * even.sections
    if method == "pi" and ((cm and not cm*length/endpoints) or
                           (gm and (not gm*length or not math.isfinite(endpoints/(gm*length))))):
        raise ValueError("Unrepresentable mutual section values")
    return CoupledLine(even, odd, l*length, m/l, cm*length, gm*length)
