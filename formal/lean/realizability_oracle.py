"""Exact rational oracle for the principal-frame stress contract."""

from fractions import Fraction as F
from itertools import product


def run() -> None:
    # Rational orthogonal rotation, no spectral or floating-point library.
    q = (
        (F(3, 5), F(-4, 5), F(0)),
        (F(4, 5), F(3, 5), F(0)),
        (F(0), F(0), F(1)),
    )
    n = 0
    for a, b, k, nu in product(
        range(-4, 5), range(-4, 5), range(5), (F(0), F(1, 10), F(1, 2), F(1))
    ):
        c = -a - b
        strain = (a, b, c)
        energy = sum(s * s for s in strain)
        assert all(3 * s * s <= 2 * energy for s in strain)
        if 6 * nu * nu * energy > k * k:
            continue
        stress = [F(2 * k, 3) - 2 * nu * s for s in strain]
        assert min(stress) >= 0 and sum(stress) == 2 * k
        rotated = [
            [sum(q[i][l] * stress[l] * q[j][l] for l in range(3)) for j in range(3)]
            for i in range(3)
        ]
        assert sum(rotated[i][i] for i in range(3)) == 2 * k
        for x in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -2, 3)):
            assert (
                sum(x[i] * rotated[i][j] * x[j] for i in range(3) for j in range(3))
                >= 0
            )
        n += 1
    assert n > 0
    # SST denominator with F2=0: nu=k/omega=1, admissible scalar inputs.
    assert F(2, 3) - 2 * 1 * 2 == F(-10, 3)
    print(
        f"PASS: {n} admissible exact rational states; trace and rotated "
        "quadratic forms; SST counterexample"
    )


if __name__ == "__main__":
    run()
