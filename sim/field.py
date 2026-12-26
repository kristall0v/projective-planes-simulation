"""Arithmetic in the finite field GF(2**k).

Elements are represented as integers: bit i holds the coefficient of x**i.
Addition is XOR; multiplication is polynomial multiplication reduced modulo
an irreducible polynomial of degree k.

Irreducible polynomials used (over GF(2)):
    k = 1 : x + 1                       (q = 2)
    k = 2 : x^2 + x + 1                 (q = 4)
    k = 3 : x^3 + x + 1                 (q = 8)
    k = 4 : x^4 + x + 1                 (q = 16)
    k = 5 : x^5 + x^2 + 1               (q = 32)
"""

MODULI = {
    1: 0b011,
    2: 0b111,
    3: 0b1011,
    4: 0b10011,
    5: 0b100101,
}


def gf_modulus(k: int) -> int:
    """Return the modulus polynomial (with the x^k bit set) for GF(2**k)."""
    if k not in MODULI:
        raise ValueError("supported orders: q = 2, 4, 8, 16, 32")
    return MODULI[k]


def gf_add(a: int, b: int) -> int:
    """Addition in GF(2**k): elementwise XOR."""
    return a ^ b


def gf_mul(a: int, b: int, modulus: int, k: int) -> int:
    """Multiplication in GF(2**k) modulo the given irreducible polynomial."""
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        if a & (1 << k):
            a ^= modulus
        b >>= 1
    return result


def gf_pow(a: int, e: int, modulus: int, k: int) -> int:
    """Exponentiation in GF(2**k)."""
    result = 1
    base = a
    while e:
        if e & 1:
            result = gf_mul(result, base, modulus, k)
        base = gf_mul(base, base, modulus, k)
        e >>= 1
    return result


def gf_inv(a: int, modulus: int, k: int) -> int:
    """Multiplicative inverse in GF(2**k) (a != 0)."""
    if a == 0:
        raise ZeroDivisionError("zero has no inverse in a field")
    return gf_pow(a, (1 << k) - 2, modulus, k)


class GF:
    """Lightweight field GF(2**k) with element arithmetic helpers."""

    def __init__(self, k: int):
        self.k = k
        self.q = 1 << k
        self.modulus = gf_modulus(k)

    def mul(self, a: int, b: int) -> int:
        return gf_mul(a & (self.q - 1), b & (self.q - 1), self.modulus, self.k)

    def inv(self, a: int) -> int:
        return gf_inv(a, self.modulus, self.k)

    def neg(self, a: int) -> int:
        return a