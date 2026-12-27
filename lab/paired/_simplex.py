"""Small exact LP for the population experiment. No numerical tolerances.

Maximize c.x for nonnegative x with rows[0].x = 1 and all other
rows[i].x <= 0. Return x and matching dual prices, or None if infeasible.
"""


from fractions import Fraction
from math import gcd, lcm


def _cancel(row, pivot, column):
    """Subtract a multiple of pivot. Keep each equation integral."""
    q = row.get(column)
    if not q:
        return
    p = pivot[column]  # strictly positive
    if p != 1:
        for j in row:
            row[j] *= p
    for j, a in pivot.items():
        v = row.get(j, 0) - q * a
        if v:
            row[j] = v
        else:
            row.pop(j, None)
    scale = gcd(*row.values())
    if scale > 1:
        for j in row:
            row[j] //= scale


def maximize(rows, c):
    n = len(c)
    # Columns n+i are the slacks. The first, t, must end up zero.
    rhs, score = -1, -2
    table = []
    basis = []
    for i, row in enumerate(rows):
        scale = lcm(*(a.denominator for a in row))
        eq = {j: int(a * scale) for j, a in enumerate(row) if a}
        eq[n + i] = scale
        table.append(eq)
        basis.append(n + i)
    table[0][rhs] = 1  # the normalization row has only 0/1 coefficients

    def optimize(goal):
        for j, eq in zip(basis, table):
            _cancel(goal, eq, j)
        # Bland's rule matters when a chain of pivots stays at zero.
        while True:
            j = min((k for k, a in goal.items() if k >= 0 and k != n and a < 0),
                    default=None)
            if j is None:
                return goal
            eligible = ((Fraction(eq.get(rhs, 0), eq[j]), basis[i], i)
                        for i, eq in enumerate(table) if eq.get(j, 0) > 0)
            leaving = min(eligible, default=None)
            if leaving is None:
                raise ArithmeticError("unbounded population objective")
            i = leaving[2]
            pivot = table[i]
            for eq in table:
                if eq is not pivot:
                    _cancel(eq, pivot, j)
            _cancel(goal, pivot, j)
            basis[i] = j

    # First maximize -t from the all-slack basis. Only t has a positive
    # initial RHS, so feasibility requires pivoting it out of the basis.
    if optimize({score: 1, n: 1}).get(rhs, 0) != 0:
        return None
    goal = optimize({score: 1, **{j: -a for j, a in enumerate(c) if a}})
    x = [Fraction(0)] * n
    for j, eq in zip(basis, table):
        if j < n:
            x[j] = Fraction(eq.get(rhs, 0), eq[j])
    return x, [Fraction(goal.get(n + i, 0), goal[score]) for i in range(len(rows))]
