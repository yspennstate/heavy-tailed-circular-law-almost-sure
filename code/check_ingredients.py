"""Finite checks for the Fourier comparison, row distances and truncation scales."""
from cmath import exp
from fractions import Fraction
from math import isclose
from random import Random


def characteristic(law, t):
    return sum(p * exp(1j * (t.conjugate() * x).real) for x, p in law)


def determinant(a):
    if not a:
        return 1
    return sum((-1)**i * v * determinant([r[:i] + r[i + 1:] for r in a[1:]])
               for i, v in enumerate(a[0]))


def remove_row_col(a, i):
    return [r[:i] + r[i + 1:] for j, r in enumerate(a) if j != i]


def row_check(rows):
    gram = [[sum(x*y for x, y in zip(a, b)) for a in rows] for b in rows]
    det = determinant(gram)
    cofactors = [determinant(remove_row_col(gram, i)) for i in range(len(rows))]
    if det == 0:
        return False
    # Independent computation of the residual by exact Gram-Schmidt projection.
    inverse_distances = []
    for i, row in enumerate(rows):
        basis = []
        for v in [r for j, r in enumerate(rows) if j != i] + [row]:
            v = list(map(Fraction, v))
            for w in basis:
                scale = sum(x*y for x, y in zip(v, w)) / sum(x*x for x in w)
                v = [x - scale*y for x, y in zip(v, w)]
            basis.append(v)
        inverse_distances.append(1 / sum(x*x for x in basis[-1]))
    assert inverse_distances == [Fraction(c, det) for c in cofactors]
    return True


def main():
    rng = Random(24)
    # A complex lattice law with a large atom and a rare, very distant atom.
    law = [(0, .81), (1+2j, .09), (-2+1j, .08), (10000-3j, .02)]
    q = sum(p for x, p in law if abs(x) < 4)
    small = [(x, p / q) for x, p in law if abs(x) < 4]
    for _ in range(20000):
        t = rng.uniform(-30, 30) + 1j * rng.uniform(-30, 30)
        z = 1 - q*q/2 * (1 - abs(characteristic(small, t))**2)
        assert abs(characteristic(law, t)) <= z + 1e-13
    checked = sum(row_check([[rng.randrange(-5, 6) for _ in range(6)]
                             for _ in range(4)]) for _ in range(50))
    assert checked == 50
    for alpha in (.01, .1, .5, 1, 1.9, 1.999):
        k, gamma, eta = 4 / alpha, 1/64, 1/(8*alpha)
        assert k*gamma < eta < 1/alpha
        assert isclose(1 - k*alpha/2, -1)
        assert 2*alpha*eta < 1-gamma
    print("20000 complex Fourier comparisons passed.")
    print("50 rectangular integer matrices passed the exact row-distance check.")
    print("Truncation exponents checked at six alpha values.")


if __name__ == "__main__":
    main()
