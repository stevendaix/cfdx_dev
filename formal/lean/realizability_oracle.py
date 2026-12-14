"""Exact rational oracle for the principal-frame stress contract."""

from fractions import Fraction as F
from itertools import combinations, product
from random import Random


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


def check_deviatoric() -> None:
    """Check nonzero trace, full-energy cap, and exact rotated stresses."""
    q = (
        (F(3, 5), F(-4, 5), F(0)),
        (F(4, 5), F(3, 5), F(0)),
        (F(0), F(0), F(1)),
    )
    count = 0
    for a, b, c in product(range(-3, 4), repeat=3):
        strain = (a, b, c)
        trace = sum(strain)
        dev = tuple(s - F(trace, 3) for s in strain)
        energy = sum(s * s for s in strain)
        dev_energy = sum(s * s for s in dev)
        assert sum(dev) == 0
        assert dev_energy == energy - F(trace * trace, 3)
        assert 0 <= dev_energy <= energy
        for k, nu in product(range(4), (F(0), F(1, 10), F(1, 2))):
            if 6 * nu * nu * energy > k * k:
                continue
            stress = tuple(F(2 * k, 3) - 2 * nu * s for s in dev)
            assert min(stress) >= 0
            assert sum(stress) == 2 * k
            for x in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -2, 3)):
                y = tuple(sum(q[i][j] * x[i] for i in range(3)) for j in range(3))
                assert sum(s * t * t for s, t in zip(stress, y, strict=True)) >= 0
            count += 1
    assert count > 0
    print(f"PASS: {count} full-energy capped deviatoric states")


def check_cap_edges() -> None:
    """Exact squared cap boundary, inactive identity, and isotropic shift."""
    count = 0
    for scale, shift, k in product(range(5), range(-4, 5), range(5)):
        # Principal values (2s,-s,-s) attain the trace-free bound.
        dev = (2 * scale, -scale, -scale)
        strain = tuple(s + shift for s in dev)
        energy = sum(s * s for s in dev)
        full_energy = sum(s * s for s in strain)
        assert full_energy == energy + 3 * shift * shift
        for nu in (F(0), F(1, 12), F(1), F(3)):
            # On this family sqrt(6 E) = 6s exactly.
            limited = min(nu, F(k, 6 * scale)) if scale else nu
            assert 0 <= limited <= nu
            assert 6 * limited * limited * energy <= k * k
            assert (limited == nu) == (6 * nu * nu * energy <= k * k)
            assert min(F(2 * k, 3) - 2 * limited * s for s in dev) >= 0
            if scale and k and nu > F(k, 6 * scale):
                assert F(2 * k, 3) - 4 * limited * scale == 0
            count += 1
    print(f"PASS: {count} exact limiter edge states")


def check_nondiagonal_projection() -> None:
    """Independent Cartesian contraction, including off-diagonal shear."""
    count = 0
    for a, b, c, d, e, f in product(range(-1, 2), repeat=6):
        strain = ((a, d, e), (d, b, f), (e, f, c))
        trace = a + b + c
        dev = tuple(
            tuple(F(strain[i][j]) - (F(trace, 3) if i == j else 0) for j in range(3))
            for i in range(3)
        )
        energy = sum(s * s for row in strain for s in row)
        dev_energy = sum(s * s for row in dev for s in row)
        assert dev_energy == energy - F(trace * trace, 3)
        assert sum(dev[i][i] for i in range(3)) == 0
        for x in product(range(-1, 2), repeat=3):
            norm2 = sum(t * t for t in x)
            contraction = sum(
                x[i] * dev[i][j] * x[j] for i in range(3) for j in range(3)
            )
            assert 3 * contraction**2 <= 2 * dev_energy * norm2**2
            count += 1
    print(f"PASS: {count} Cartesian deviatoric contractions")


def check_cartesian_psd() -> None:
    """Check all principal minors, not just sampled quadratic forms."""
    count = 0
    for a, b, c, d, e, f in product(range(-1, 2), repeat=6):
        mean = F(a + b + c, 3)
        dev = (a - mean, b - mean, c - mean)
        energy = sum(s * s for s in dev) + 2 * (d * d + e * e + f * f)
        for k, nu in product(range(4), (F(0), F(1, 6), F(1, 2))):
            if 6 * nu * nu * energy > k * k:
                continue
            r, s, t = (F(2 * k, 3) - 2 * nu * v for v in dev)
            u, v, w = (-2 * nu * j for j in (d, e, f))
            assert min(r, s, t) >= 0
            assert min(r * s - u * u, r * t - v * v, s * t - w * w) >= 0
            assert r * s * t + 2 * u * v * w - r * w * w - s * v * v - t * u * u >= 0
            assert r + s + t == 2 * k
            count += 1
    assert count > 0
    print(f"PASS: {count} Cartesian PSD principal-minor checks")


def check_gradient_objectivity() -> None:
    """Exact velocity-gradient rotation and rigid-spin invariance."""
    q = ((F(3, 5), F(-4, 5), F(0)), (F(4, 5), F(3, 5), F(0)), (F(0), F(0), F(1)))

    def rotate(a):
        return tuple(
            tuple(
                sum(q[i][l] * a[l][m] * q[j][m] for l in range(3) for m in range(3))
                for j in range(3)
            )
            for i in range(3)
        )

    def strain(g):
        return tuple(tuple(F(g[i][j] + g[j][i], 2) for j in range(3)) for i in range(3))

    def energy(a):
        return sum(v * v for row in a for v in row)

    count = 0
    for values in product(range(-1, 2), repeat=9):
        g = tuple(values[3 * i : 3 * i + 3] for i in range(3))
        s = strain(g)
        rotated = strain(rotate(g))
        assert rotated == rotate(s)
        assert energy(rotated) == energy(s)
        assert sum(rotated[i][i] for i in range(3)) == sum(s[i][i] for i in range(3))
        spin = ((0, -2, 3), (2, 0, -1), (-3, 1, 0))
        shifted = tuple(tuple(g[i][j] + spin[i][j] for j in range(3)) for i in range(3))
        assert strain(shifted) == s
        count += 1
    assert count == 3**9
    print(f"PASS: {count} exact velocity-gradient objectivity checks")


def check_divergence_counterexample() -> None:
    """Full strain without deviatoric projection violates the trace contract."""
    count = 0
    for shift, scale, k in product(range(-3, 4), range(4), range(1, 5)):
        dev = (2 * scale, -scale, -scale)
        strain = tuple(s + shift for s in dev)
        energy = sum(s * s for s in strain)
        nu = F(k, 30)
        assert 6 * nu * nu * energy <= k * k
        raw = tuple(F(2 * k, 3) - 2 * nu * s for s in strain)
        projected = tuple(F(2 * k, 3) - 2 * nu * s for s in dev)
        assert sum(raw) == 2 * k - 6 * nu * shift
        assert (sum(raw) == 2 * k) == (shift == 0)
        assert sum(projected) == 2 * k
        assert min(projected) >= 0
        # The isotropic contribution to production is not dissipation.
        production = sum(-r * s for r, s in zip(projected, strain, strict=True))
        assert production == 2 * nu * sum(s * s for s in dev) - 2 * k * shift
        count += 1
    assert count == 112
    print(f"PASS: {count} discrete-divergence trace and production checks")



def check_cartesian_sharpness() -> None:
    """Independent rational Lagrange certificate and sharp rank-one limit."""
    rng = Random(1248)
    weights = (3, 1, 12, 12, 12)
    count = 0
    for case in range(2501):
        values = tuple(F(rng.randint(-31, 31), rng.randint(1, 17)) for _ in range(8))
        if case == 0:
            values = (F(0),) * 8
        a, b, d, e, f, x, y, z = values
        c = -a - b
        u = (a - b, a + b - 2 * c, d, e, f)
        v = (x * x - y * y, x * x + y * y - 2 * z * z, x * y, x * z, y * z)
        energy = a * a + b * b + c * c + 2 * (d * d + e * e + f * f)
        norm2 = x * x + y * y + z * z
        q = a * x * x + b * y * y + c * z * z + 2 * (d * x * y + e * x * z + f * y * z)
        gap = sum(
            weights[i] * weights[j] * (u[i] * v[j] - u[j] * v[i]) ** 2
            for i, j in combinations(range(5), 2)
        )
        assert gap == 12 * (2 * energy * norm2**2 - 3 * q**2) >= 0
        # Deviatoric part of xx^T: equality for arbitrary orientation.
        a, b, c = (t * t - norm2 / 3 for t in (x, y, z))
        d, e, f = x * y, x * z, y * z
        q = a * x * x + b * y * y + c * z * z + 2 * (d * x * y + e * x * z + f * y * z)
        energy = a * a + b * b + c * c + 2 * (d * d + e * e + f * f)
        assert 3 * q**2 == 2 * energy * norm2**2
        if norm2:
            nu = 1 / (2 * norm2)
            assert 6 * nu**2 * energy == 1
            assert F(2, 3) * norm2 - 2 * nu * q == 0
            # A larger viscosity breaks realizability in this direction.
            assert F(2, 3) * norm2 - 4 * nu * q < 0
        count += 1
    assert count == 2501
    print(f"PASS: {count} rational Cartesian gap and sharpness checks")


if __name__ == "__main__":
    run()
    check_deviatoric()
    check_cap_edges()
    check_nondiagonal_projection()
    check_cartesian_psd()
    check_gradient_objectivity()
    check_divergence_counterexample()
    check_cartesian_sharpness()
