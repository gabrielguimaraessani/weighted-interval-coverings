"""Exact numbers (a + b sqrt(D)) / c in one real quadratic field per process.

Set Quad.corpo(D) before constructing field elements. Keep D fixed while
comparing them. Serialize the coefficients before changing the field.
"""
from math import gcd, isqrt


def sinal(a, b, D):
    if a == 0 or b == 0 or (a > 0) == (b > 0):
        return (a + b > 0) - (a + b < 0)
    t = a * a - b * b * D
    return ((t > 0) - (t < 0)) * (1 if a > 0 else -1)


class Quad:
    __slots__ = ("a", "b", "c")
    D = None

    @classmethod
    def corpo(cls, D):
        assert D > 0 and isqrt(D)**2 != D
        cls.D = D

    def __init__(self, a=0, b=0, c=1):
        if c == 0:
            raise ZeroDivisionError
        d = gcd(a, b, c)
        if c < 0:
            d = -d
        self.a, self.b, self.c = a // d, b // d, c // d

    def __repr__(self):
        return f"({self.a}+{self.b}√{self.D})/{self.c}"

    def __add__(self, y):
        a, b, c = self.a, self.b, self.c
        if isinstance(y, int):
            return Quad(a + c*y, b, c)
        return Quad(a*y.c + c*y.a, b*y.c + c*y.b, c*y.c)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b, self.c)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        a, b, c = self.a, self.b, self.c
        if isinstance(y, int):
            return Quad(a*y, b*y, c)
        return Quad(a*y.a + b*y.b*self.D, a*y.b + b*y.a, c*y.c)

    __rmul__ = __mul__

    def inverso(self):
        a, b, c = self.a, self.b, self.c
        return Quad(a*c, -b*c, a*a - b*b*self.D)

    def __truediv__(self, y):
        if isinstance(y, int):
            return Quad(self.a, self.b, self.c*y)
        return self * y.inverso()

    def __rtruediv__(self, y):
        return y * self.inverso()

    def __pow__(self, n):
        if n == 2:
            return self * self
        if n == 3:
            return self * self * self
        raise ValueError("Only squares and cubes are needed")

    def comparar(self, y):
        if isinstance(y, int):
            return sinal(self.a - y*self.c, self.b, self.D)
        return sinal(self.a*y.c - self.c*y.a, self.b*y.c - self.c*y.b, self.D)

    def __lt__(self, y):
        return self.comparar(y) < 0

    def __le__(self, y):
        return self.comparar(y) <= 0

    def __gt__(self, y):
        return self.comparar(y) > 0

    def __ge__(self, y):
        return self.comparar(y) >= 0

    def __eq__(self, y):
        if isinstance(y, int):
            return not self.b and self.a == y*self.c
        return isinstance(y, Quad) and (self.a, self.b, self.c) == (y.a, y.b, y.c)

    def __floor__(self):
        parte = isqrt(self.b * self.b * self.D)
        if self.b < 0:  # b sqrt(D) is not an integer here
            parte = -parte - 1
        return (self.a + parte) // self.c

    def __ceil__(self):
        return -(-self).__floor__()


def unir(intervalos):
    """Merge closed intervals that touch. Inputs must have positive length."""
    resultado = []
    for a, b in sorted(intervalos):
        assert a < b
        if not resultado or resultado[-1][1] < a:
            resultado.append((a, b))
        elif b > resultado[-1][1]:
            resultado[-1] = resultado[-1][0], b
    return resultado
