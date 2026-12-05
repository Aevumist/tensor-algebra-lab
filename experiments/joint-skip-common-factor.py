"""Exact finite certificate for a restricted one-product ExtAlu contraction.

Independent of proof systems and witness data. No third-party dependencies.
"""
import json
import math
import random

P = 2130706433
D = 5
ZERO = (0,) * D
ONE = (1, 0, 0, 0, 0)
Y = (0, 1, 0, 0, 0)


def add(a, b):
    return tuple((u + v) % P for u, v in zip(a, b))


def sub(a, b):
    return tuple((u - v) % P for u, v in zip(a, b))


def mul(a, b):
    t = [0] * 9
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            t[i+j] = (t[i+j] + u*v) % P
    for i in range(8, 4, -1):
        t[i-5] = (t[i-5] + t[i]) % P
        t[i-3] = (t[i-3] - t[i]) % P
    return tuple(t[:5])


def power(a, n):
    r = ONE
    while n:
        if n & 1:
            r = mul(r, a)
        a = mul(a, a)
        n >>= 1
    return r


def cols(xs):
    return [list(row) for row in zip(*xs)]


def mm(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(D)) % P
             for j in range(D)] for i in range(D)]


def inv(a):
    t = [row[:] + [int(i == j) for j in range(D)]
         for i, row in enumerate(a)]
    for j in range(D):
        k = next(i for i in range(j, D) if t[i][j])
        t[j], t[k] = t[k], t[j]
        v = pow(t[j][j], -1, P)
        t[j] = [x*v % P for x in t[j]]
        for i in range(D):
            if i != j:
                v = t[i][j]
                t[i] = [(x-v*y) % P for x, y in zip(t[i], t[j])]
    return [row[D:] for row in t]


BASIS = [tuple(int(i == j) for i in range(D)) for j in range(D)]


def multiplication_matrix(a):
    return cols([mul(a, b) for b in BASIS])


def pol(a):
    return sub(add(power(a, 5), power(a, 2)), ONE)


def check(alpha):
    assert any(alpha[1:])
    l = cols([power(alpha, 4-j) for j in range(D)])
    k = mm(mm(inv(l), multiplication_matrix(power(alpha, 5))), l)
    m = multiplication_matrix(Y)
    commutes = mm(k, m) == mm(m, k)
    beta = power(alpha, P**D-2)
    assert mul(alpha, beta) == ONE
    is_root = pol(beta) == ZERO
    assert commutes == is_root
    return commutes


def main():
    assert math.gcd(5, P**D-1) == 1
    # Frobenius orbit checks irreducibility here: degree 5 is prime,
    # Y has period exactly 5 under p-power Frobenius.
    roots = [power(Y, P**i) for i in range(D)]
    assert len(set(roots)) == D and power(Y, P**D) == Y
    assert all(pol(r) == ZERO for r in roots)
    assert all(check(power(r, P**D-2)) for r in roots)
    rng = random.Random(20261205)
    generic = []
    for _ in range(128):
        a = tuple(rng.randrange(P) for _ in range(D))
        assert any(a[1:]) and a not in [power(r, P**D-2) for r in roots]
        generic.append(check(a))
    assert not any(generic)
    # Base scalar alpha (rank-one L) has a different, mergeable case.
    for a in [0, 1, P-1, 19]:
        for _ in range(16):
            x, y, b = [tuple(rng.randrange(P) for _ in range(D)) for _ in range(3)]
            c = pow(a, 5, P)
            lhs = sub(mul((c, 0, 0, 0, 0), mul(x, b)), mul(y, b))
            rhs = mul(sub(mul((c, 0, 0, 0, 0), x), y), b)
            assert lhs == rhs
    # Direct high-coefficient schedule: factor g*a, then multiply by b.
    high_quad = sum(i+j >= 16 for i in range(16) for j in range(16))
    high_cubic = sum(i+j+k >= 16 for i in range(16) for j in range(16) for k in range(16))
    high_second = sum(i+j >= 16 for i in range(31) for j in range(16))
    assert (high_quad, high_cubic, high_second) == (120, 3280, 360)
    direct_factored_products = 5*16*16 + 25*high_second
    # One gated inner-ring product: 11 input columns, one inverse and
    # two forward length-16 FFTs per column (17 nonunit twiddles each),
    # two diagonal scales. 32 point products, each 25+5 multiplications.
    coset_products = 11*(3*17+2*16) + 32*(25+5)
    print(json.dumps({"schema": "joint-skip-common-factor-v1", "p": P,
        "frobenius_roots": len(roots), "exceptional_inverse_root_commuting": 5,
        "generic_noncommuting": len(generic), "base_scalar_identity_checks": 64,
        "high_quad_index_pairs": high_quad, "high_cubic_index_triples": high_cubic,
        "high_cubic_factored_second_pairs": high_second,
        "factored_schoolbook_raw_products_one_gated_ring_term": direct_factored_products,
        "shared_fft_raw_products_one_gated_ring_term": coset_products,
        "scope": "Restricted one-inner-ring-product model with fixed F-linear pre/post maps; raw-product screen excludes other residual terms and all other costs. Not a general tensor-rank lower bound."}, indent=2))


if __name__ == "__main__":
    main()
