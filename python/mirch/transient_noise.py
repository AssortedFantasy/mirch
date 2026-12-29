"""Seeded finite-band excitations for transient runs. See bench/noise/transient.md."""
from dataclasses import dataclass, field
from math import exp, hypot, isfinite, log, log1p, sqrt
from numbers import Integral, Real
from random import Random
import re
from typing import Literal, NamedTuple


class Tone(NamedTuple):
    """A sine with peak amplitude in V or A, and phase at t=0."""

    frequency_hz: float
    amplitude: float
    phase_deg: float


def _quantity(value, name):
    if (isinstance(value, bool) or not isinstance(value, Real)
            or not isfinite(value) or value < 0):
        raise ValueError(f"Expected finite nonnegative {name}")
    return float(value)


def _strata(random, tones, bins, lo, hi, psd, *, pink):
    # Each line has the expected covariance of its entire frequency
    # interval, at every time lag. Stratify uniformly in log(f) for 1/f.
    width = hi - lo
    if pink:
        width = log1p(width / lo)
        if not isfinite(width):
            width = log(hi) - log(lo)
    rms = sqrt(psd) * sqrt(width)
    sigma = rms / sqrt(bins)
    previous = lo
    for i in range(bins):
        u = (i + 1 - random()) / bins
        hz = exp(log(lo) + u * width) if pink else lo + u * width
        if not previous < hz <= hi:
            raise ValueError("Insufficient frequency precision for the requested band and bins")
        previous = hz
        # Polar form of independent Gaussian sine and cosine coefficients.
        # Renormalizing this draw would bias tails.
        peak = sigma * sqrt(-2 * log(1 - random()))
        if not isfinite(peak) or not peak:
            raise ValueError("Tone amplitude outside floating-point range")
        tones.append(Tone(hz, peak, 360 * random()))
    return rms


@dataclass(frozen=True, kw_only=True)
class BandNoise:
    """Draw one path with one-sided PSD white_psd + flicker_psd_1hz / f_Hz.

    PSD is in V²/Hz for series voltage or A²/Hz for parallel current.
    Insert breaks_hz inside the band to concentrate lines around poles.
    Each nonzero component gets 'bins' independent lines per sub-band.
    Ensemble RMS applies at any instant. A single path has a line spectrum.
    Use distinct nonnegative seeds for independent sources. Save the
    generated subcircuit to reproduce the identical input across hosts.
    """

    high_hz: float
    seed: int
    low_hz: float = 0.
    white_psd: float = 0.
    flicker_psd_1hz: float = 0.
    bins: int = 32
    breaks_hz: tuple[float, ...] = ()
    tones: tuple[Tone, ...] = field(init=False, repr=False)
    rms: float = field(init=False)

    def __post_init__(self):
        for name in ("seed", "bins"):
            value = getattr(self, name)
            if (isinstance(value, bool) or not isinstance(value, Integral)
                    or value < (1 if name == "bins" else 0)):
                raise ValueError("Expected positive integer bins and nonnegative integer seed")
            object.__setattr__(self, name, int(value))
        for name in ("low_hz", "high_hz", "white_psd", "flicker_psd_1hz"):
            object.__setattr__(self, name, _quantity(getattr(self, name), name))
        breaks = tuple(_quantity(f, "break frequency") for f in self.breaks_hz)
        object.__setattr__(self, "breaks_hz", breaks)
        edges = (self.low_hz, *breaks, self.high_hz)
        if any(b <= a for a, b in zip(edges, edges[1:])):
            raise ValueError("Expected increasing frequencies from low_hz through breaks_hz to high_hz")
        if self.flicker_psd_1hz and not self.low_hz:
            raise ValueError("Flicker noise needs a positive low_hz")
        if not (self.white_psd or self.flicker_psd_1hz):
            raise ValueError("Supply a positive white or flicker PSD")

        random = Random(self.seed).random
        tones = []
        rms = 0.
        for lo, hi in zip(edges, edges[1:]):
            for pink, psd in ((False, self.white_psd), (True, self.flicker_psd_1hz)):
                if psd:
                    rms = hypot(rms, _strata(random, tones, self.bins, lo, hi, psd, pink=pink))
        if not isfinite(rms):
            raise ValueError("Noise scale outside floating-point range")
        object.__setattr__(self, "tones", tuple(tones))
        object.__setattr__(self, "rms", rms)

    def subckt(self, name: str, *, source: Literal["current", "voltage"]) -> str:
        """Return native SIN cards. Positive current flows p to n, voltage is V(p,n)."""
        if not isinstance(name, str) or not re.fullmatch("[A-Za-z][A-Za-z0-9_]*", name):
            raise ValueError("Expected a subcircuit identifier")
        if source not in ("current", "voltage"):
            raise ValueError("Select current or voltage")
        lines = [f".subckt {name} p n",
                 f"* {source} noise, seed {self.seed}, {self.bins} bins per component per band",
                 f"* {self.low_hz} to {self.high_hz} Hz, one-sided PSD {self.white_psd}"
                 f" + {self.flicker_psd_1hz}/f_Hz"]
        if self.breaks_hz:
            lines.append("* Band breaks in Hz " + " ".join(map(str, self.breaks_hz)))
        previous = "p"
        for i, (hz, peak, phase) in enumerate(self.tones, 1):
            if source == "current":
                card = f"I{i} p n"
            else:
                node = "n" if i == len(self.tones) else f"{name}_tap{i}"
                card = f"V{i} {previous} {node}"
                previous = node
            lines.append(f"{card} SIN(0 {peak} {hz} 0 0 {phase})")
        return "\n".join([*lines, f".ends {name}", ""])
