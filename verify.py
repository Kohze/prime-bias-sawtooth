"""Exact finite checks for the sawtooth model. Run with Python 3.9 or later."""

import unittest
from fractions import Fraction as R
from itertools import product
from math import comb, gcd, lcm, prod


def factors(n):
    p = 2
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if e:
            yield p, e
        p += 1
    if n > 1:
        yield n, 1


def mu(n):
    return prod(-1 if e == 1 else 0 for p, e in factors(n))


def b(n):
    if n % 2 == 0 or mu(n) == 0:
        return R(0)
    return R(1, prod(p - 2 for p, e in factors(n)))


def weights(n):
    return b(n // 2) if n % 2 == 0 else R(0), R(1, n), R(mu(n), n)


def F(h, d):
    return R(d - 1 - 2 * (h % d), d)


def Y(h, d, u):
    return (h % d + u) / d - R(1, 2)


def psi_mod(k, d, q):
    residue = (k * pow(d, -1, q)) % q
    return R(residue, q) - R(1, 2) if residue else R(0)


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * x * determinant([r[:j] + r[j+1:] for r in rows[1:]])
               for j, x in enumerate(rows[0]))


class Sawtooth(unittest.TestCase):
    def test_crt(self):
        for q in (3, 5, 7, 11, 17, 31, 43):
            for d in range(1, 2 * q):
                if d == q:
                    continue
                for k in range(1, q):
                    h = -k * pow(q, -1, d)
                    u = R(k, q)
                    self.assertEqual(psi_mod(k, d, q), Y(h, d, u))
                    self.assertEqual(Y(h, d, u), -F(h, d)/2 + (u - R(1, 2))/d)

    def test_covariances(self):
        for d, e in product(range(1, 17), repeat=2):
            g, period = gcd(d, e), lcm(d, e)
            total = sum(F(h, d) * F(h, e) for h in range(period))
            self.assertEqual(total / period, R(g*g - 1, 3*d*e))
            # Simpson integration on each open unit cell, using its one-sided limits.
            area = sum(w * Y(h, d, u) * Y(h, e, u)
                       for h in range(period)
                       for u, w in ((R(0), 1), (R(1, 2), 4), (R(1), 1)))
            self.assertEqual(area / (6*period), R(g*g, 12*d*e))

    def test_dilation(self):
        for p in (5, 7, 13):
            for d in range(1, 100):
                if d % p:
                    for power in (p, p*p):
                        local = b(power), R(1, power), R(mu(power), power)
                        self.assertEqual(weights(power*d),
                                         tuple(a*w for a, w in zip(local, weights(d))))
        # Sum over all odd squarefree products of a finite prime set.
        primes = (3, 5, 7, 11, 13)
        A = 2 * prod(1 - R(1, (p-1)**2) for p in primes)
        ds = [prod(p**e for p, e in zip(primes, exponents))
              for exponents in product((0, 1), repeat=len(primes))]
        self.assertEqual(A * sum(weights(2*d)[0]/(2*d) for d in ds), 1)
        self.assertEqual(A * sum(b(d)/d for d in ds), 2)
        # Sum the 2-adic geometric tail of the mixed moment for each odd pair.
        for d, m in product(ds, range(1, 18, 2)):
            def mixed(n, e):
                return R(gcd(n, e)**2, 12*n*e*e)
            old = mixed(d, m) + R(4, 3)*mixed(d, 2*m)
            new = mixed(2*d, m) + R(4, 3)*mixed(2*d, 2*m)
            self.assertEqual(new, R(7, 8)*old)

    def test_frequency_matrix(self):
        # Sum w_i(n)/n over 2,3-smooth n in four divisibility classes.
        # For w_2 the cell with exponent 2 includes all higher powers.
        rows = []
        for j in (1, 2, 3, 4):
            row = [R(0)] * 4
            for a, c in product(range(3), repeat=2):
                n = 2**a * 3**c
                if n % j:
                    continue
                vals = list(weights(n)) + [b(n)]
                if a == 2:
                    vals[1] *= R(4, 3)
                if c == 2:
                    vals[1] *= R(9, 8)
                row = [s + v/n for s, v in zip(row, vals)]
            rows.append(row)
        normalized = [[x/y for x, y in zip(row, rows[0])] for row in rows]
        self.assertEqual(normalized, [
            [1, 1, 1, 1], [1, R(1, 4), R(-1, 3), 0],
            [R(1, 4), R(1, 9), R(-1, 8), R(1, 4)], [0, R(1, 16), 0, 0]])
        self.assertNotEqual(determinant(normalized), 0)
        self.assertEqual(determinant([normalized[j-1][:3] for j in (1, 2, 4)]), R(1, 12))

    def test_conditional_fourier(self):
        for p in (3, 5, 7, 11):
            for Q in (p, p*p):
                for d in range(1, 14):
                    if d % p == 0:
                        continue
                    for a in range(d):
                        # Directly group Q lifts by h mod p. Store Q*d times F.
                        sums = [0] * p
                        for h in range(a, Q*d, d):
                            sums[h % p] += Q*d - 1 - 2*h
                        self.assertEqual(R(sum(sums), Q*Q*d), F(a, d)/Q)
                        for z in range(1, p):
                            # X = exp(-2 pi i/p). Clear the denominator and
                            # reduce modulo X^p-1. Multiples of Phi_p are constant vectors.
                            coeff = [0] * p
                            for r, value in enumerate(sums):
                                coeff[z*r % p] += value
                                coeff[z*(r+d) % p] -= value
                            coeff[z*a % p] -= 2*Q*d
                            self.assertEqual(coeff, [coeff[0]]*p, (p, Q, d, a, z))

    def test_private_primes(self):
        # Fix every residue outside the private primes. Column j loses
        # exactly the full private part of its denominator on averaging.
        for base, private in (
            ((6, 12, 6, 12), (25, 7, 1, 1)),
            ((6, 6, 6, 6), (5*7, 1, 11, 1)),
            ((30, 30, 6, 6), (7, 1, 11, 1)),
        ):
            ds = [n*t for n, t in zip(base, private)]
            step, period = lcm(*base), lcm(*ds)
            self.assertEqual(period, step * prod(private))
            for ramp in (F, lambda h, d: Y(h, d, R(2, 5))):
                for a in range(step):
                    total = sum(prod(ramp(h, d) for d in ds)
                                for h in range(a, period, step))
                    expected = prod(ramp(a, n) for n in base) / prod(private)
                    self.assertEqual(total / (period // step), expected)

    def test_marked_local_factor(self):
        # A mark counts occupied indices, regardless of the exponent at each.
        # A prime shared by two indices earns no private-prime saving.
        v = R(3, 2)
        for p, slots in product((7, 11), (2, 4, 6)):
            for mass in (b, lambda n: R(1, n), lambda n: R(abs(mu(n)), n)):
                a = [mass(p**e) for e in range(3)]
                direct = R(0)
                for exps in product(range(3), repeat=slots):
                    count = sum(e > 0 for e in exps)
                    term = v**count * prod(a[e] for e in exps)
                    direct += term / p**sum(exps) if count == 1 else term
                singleton = v * sum(a[e]/p**e for e in (1, 2))
                shared = v * sum(a[1:])
                grouped = 1 + slots*singleton + sum(
                    comb(slots, k)*shared**k for k in range(2, slots+1))
                self.assertEqual(direct, grouped)

    def test_aligned_drift(self):
        for q, r, B in ((13, 73, 5), (61, 181, 6), (29, 449, 7)):
            self.assertEqual((r-q) % lcm(*range(1, B+1)), 0)
            for k in range(1, q):
                delta = R(k, q) - R(k, r)
                diffs = [psi_mod(k, d, q) - psi_mod(k, d, r) for d in range(1, B+1)]
                self.assertEqual(diffs, [delta/d for d in range(1, B+1)])
                for i, sign in ((0, -1), (1, 1)):
                    w = [sign*weights(d)[i] for d in range(1, B+1)]
                    self.assertEqual(sum(a*b for a, b in zip(w, diffs)),
                                     delta*sum(a/d for d, a in enumerate(w, 1)))

    def test_progression_average(self):
        for q, L in product((101, 257, 1009), (2, 6, 12, 60)):
            N = (q-1)//L
            for d in range(1, 40):
                g = gcd(d, L)
                m = d//g
                main = R(g-1, 2*d)
                self.assertEqual(-sum(Y(j*L, d, R(1, 2)) for j in range(m))/m, main)
                actual = -sum(psi_mod(j*L, d, q) for j in range(1, N+1))/N
                s = N % m
                t = -(L//g)*pow(q, -1, m)
                rest = sum((t*j) % m for j in range(1, s+1))
                error = R(s*(m-1)-2*rest, 2*m*N) + R(q-L*(N+1), 2*d*q)
                self.assertEqual(actual, main + error)
                self.assertLessEqual(abs(error), R(d*L, q))

    def test_totient_identity(self):
        # Cancel 3x/pi^2 against x/2 times the full Moebius series.
        for j in range(1, 130):
            if j % 3 == 0:
                continue
            x = R(j, 3)
            ns = range(1, int(x)+1)
            count = sum(gcd(a, n) == 1 for n in ns for a in range(1, n+1))
            rhs = R(0)
            for d in ns:
                u = (x/d) % 1
                rhs += mu(d) * (-(u - R(1, 2))/d + (u*u-u)/(2*x) + x/(2*d*d))
            self.assertEqual(count/x, rhs)


if __name__ == "__main__":
    unittest.main(verbosity=2)
