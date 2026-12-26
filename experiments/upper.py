"""Exact upper-band computation in Appendix "Counting the upper bands".

Run from the repository root with
    python3 experiments/upper.py > results/upper.json

Requires only the Python standard library. No stage enumeration or floating
point arithmetic is used. Each residue case is checked on the whole ray
x = m + sqrt(m(m+2)) - 168 > 0, a superset of its admissible parameters.
"""

import json


class Polynomial(tuple):
    """Integer polynomial, coefficients in increasing order of degree."""

    def __new__(cls, coefficients):
        values = [coefficients] if isinstance(coefficients, int) else list(coefficients)
        while values and values[-1] == 0:
            values.pop()
        return super().__new__(cls, values)

    def __add__(self, other):
        other = Polynomial(other)
        result = [0] * max(len(self), len(other))
        for term in (self, other):
            for i, coefficient in enumerate(term):
                result[i] += coefficient
        return Polynomial(result)

    __radd__ = __add__

    def __neg__(self):
        return Polynomial(-value for value in self)

    def __sub__(self, other):
        return self + (-Polynomial(other))

    def __mul__(self, other):
        other = Polynomial(other)
        if not self or not other:
            return Polynomial(0)
        result = [0] * (len(self) + len(other) - 1)
        for i, a in enumerate(self):
            for j, b in enumerate(other):
                result[i + j] += a * b
        return Polynomial(result)

    __rmul__ = __mul__

    def __pow__(self, power):
        if not isinstance(power, int) or power < 0:
            raise ValueError("Expected a nonnegative integer power")
        result = Polynomial(1)
        for _ in range(power):
            result *= self
        return result


# z = m + 1 + sqrt(m(m+2)) = 169 + x, so M/R = m and S/R = sqrt(m(m+2)).
z = Polynomial([169, 1])
R = 2 * z
M = (z - 1) ** 2
S = z ** 2 - 1


def endpoints(rho, v, delta):
    """Return (numerator, denominator) for each endpoint times (64 R^2)^3.

    The parameters are v=m-2i, delta=P-j and rho=(m^2+8m+18) mod 64.
    The returned right endpoint also gives the cutoff at delta=1 or 2.
    """
    J = M ** 2 + 8 * M * R + (18 - rho - 64 * delta) * R ** 2
    U = S - v * R
    left = (J ** 3 * U ** 3, (U + 2 * R) ** 3)
    right = (J ** 2 * (S ** 2 - v ** 2 * R ** 2) ** 2, S ** 2)
    return left, right


def compare(first, second):
    """Compare rational functions whose denominators are positive for x>0."""
    a, b = first
    c, d = second
    difference = a * d - c * b
    if not difference:
        return 0
    if min(difference) >= 0:
        return 1
    if max(difference) <= 0:
        return -1
    raise ArithmeticError(f"Undecided polynomial sign: {difference}")


def sweep(rho):
    """Start at T_0 and merge by increasing left endpoint, retaining all gaps.

    A word has one character for each v, in descending order with the parity
    of rho. 0 = inactive, C = contained, E = extends, G = starts a new band.
    """
    parity = rho % 2
    order = list(range(8 + parity, -1, -2))
    _, end = endpoints(rho, parity, 2)
    cutoff = end
    previous_left = None
    upper_count = 0
    words = []
    for delta in (1, 0):
        word = ""
        for v in order:
            left, right = endpoints(rho, v, delta)
            if compare(left, right) >= 0:
                word += "0"
                continue
            if previous_left is not None and compare(left, previous_left) < 0:
                raise ArithmeticError(f"Invalid sweep order at {(rho, v, delta)}")
            previous_left = left
            if compare(right, end) <= 0:
                word += "C"
                continue
            if compare(left, end) > 0:
                word += "G"
                upper_count += 1
            else:
                word += "E"
            end = right
            if upper_count == 0:
                cutoff = end
        words.append(word)

    # Determine the cutoff index from the computed marker component.
    offsets = [d for d in (2, 1) if compare(cutoff, endpoints(rho, parity, d)[1]) == 0]
    if len(offsets) != 1:
        raise ArithmeticError(f"Unexpected cutoff for rho={rho}")
    return {
        "rho": rho,
        "v_order": order,
        "P_minus_1": words[0],
        "P": words[1],
        "P_minus_j_c": offsets[0],
        "upper_bands": upper_count,
    }


def run():
    """Compute the decomposition first, then check the values in the paper."""
    residues = [(r ** 2 + 8 * r + 18) % 64 for r in range(32)]
    rows = [sweep(rho) for rho in sorted(set(residues))]
    for row in rows:
        rho = row["rho"]
        row["m_mod_32"] = [r for r in range(32) if residues[r] == rho]
        if row["P_minus_j_c"] != (2 if rho <= 19 else 1):
            raise ArithmeticError(f"Cutoff mismatch for rho={rho}")
    expected = {2: 3, 3: 4, 6: 3, 11: 3, 18: 3, 19: 2,
                27: 2, 35: 1, 38: 2, 43: 1, 51: 1, 59: 2}
    if {row["rho"]: row["upper_bands"] for row in rows} != expected:
        raise ArithmeticError("Computed upper-band counts differ from the table")
    return rows


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
