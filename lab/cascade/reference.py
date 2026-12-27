"""Independent closed-form finite sections for CLI and compact-port checks."""

import cmath


def analytic(n, r, c, omega, probes, edits):
    # Independent closed form for a uniform run. M is the section's
    # voltage/current transfer matrix and cosh(h) = trace(M)/2.
    # M^k = cosh(kh)I + sinh(kh)/sinh(h) [M - cosh(h)I].
    y = 1j * omega * c
    h = 2 * cmath.asinh(cmath.sqrt(r*y) / 2)
    def uniform(k, v, i):
        a, b = cmath.cosh(k*h), cmath.sinh(k*h)/cmath.sinh(h)
        d = 0.5*r*y*b
        return (a+d)*v + r*b*i, y*b*v + (a-d)*i

    def at(k):
        v, i, right = 1, 0, n
        for edit in sorted(edits, reverse=True):
            if edit <= k:
                break
            v, i = uniform(right - edit, v, i)
            rk, ck = edits[edit]
            i += 1j * omega * ck * v
            v += rk * i
            right = edit - 1
        return uniform(right-k, v, i)
    source, _ = at(0)
    return {k: (v/source, i/source) for k in probes for v, i in [at(k)]}
