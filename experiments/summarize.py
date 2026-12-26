"""Validate an exact enumeration JSON file and compare counts to the conjecture."""
import argparse
import csv
import json
from pathlib import Path
import sys

if __package__:
    from .counts import RULES, cases
    from .quadratico import Quad
else:
    from counts import RULES, cases
    from quadratico import Quad

# These 12 entries are only used after enumeration, never in counts.py.
TOP = {2: 3, 3: 4, 6: 3, 11: 3, 18: 3, 19: 2, 27: 2,
       35: 1, 38: 2, 43: 1, 51: 1, 59: 2}


def predict(m, rule):
    """Return rho, the number of upper bands, correction and total."""
    rho = (m*m + 8*m + 18) % 64
    upper = TOP[rho]
    extra = int(84 <= m <= 337 and (m % 2 == 0 or rule == "244"))
    return rho, upper, extra, 4 + upper + extra


def decode(triple):
    """Reject ill-formed or non-reduced exact endpoint triples."""
    if len(triple) != 3 or not all(type(z) is int for z in triple) or triple[2] <= 0:
        raise ValueError(f"Invalid coefficients: {triple}")
    value = Quad(*triple)
    if [value.a, value.b, value.c] != triple:
        raise ValueError(f"Non-reduced coefficients: {triple}")
    return value


def summarize(data, mode=None):
    """Validate each recorded interval and optionally require a complete preset."""
    if data["n"] != 2 or not data["cases"]:
        raise ValueError("Expected nonempty counts for n=2")
    rows = []
    seen = set()
    for record in data["cases"]:
        m, rule = case = record["m"], record["rule"]
        if type(m) is not int or m < 84 or rule not in RULES or case in seen:
            raise ValueError(f"Invalid or duplicate case: {case}")
        seen.add(case)
        if record["D"] != 4*m*(m + 2):
            raise ValueError(f"Incorrect D for {case}")
        Quad.corpo(record["D"])
        bands = record["bands"]
        if not bands or record["count"] != len(bands):
            raise ValueError(f"Invalid component count for {case}")
        previous = None
        for a, b in bands:
            left, right = decode(a), decode(b)
            if left < Quad(1, 0, 64) or left >= right:
                raise ValueError(f"Invalid interval for {case}")
            if previous is not None and previous >= left:
                raise ValueError(f"Unmerged or unsorted components for {case}")
            previous = right
        rho, upper, extra, predicted = predict(m, rule)
        observed = len(bands)
        rows.append((m, rule, m % 32, rho, upper, extra,
                     observed, predicted, int(observed == predicted)))
    if mode is not None and seen != set(cases(mode)):
        raise ValueError(f"Unexpected case list for {mode}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, help="JSON from counts.py")
    parser.add_argument("--expect", choices=["demo", "sample", "window"],
                        help="require exactly the indicated preset")
    args = parser.parse_args()
    rows = summarize(json.loads(args.path.read_text(encoding="utf-8")), args.expect)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["m", "rule", "m_mod_32", "rho", "upper_predicted", "epsilon",
                     "observed", "predicted", "match"])
    writer.writerows(rows)
    failures = sum(1 for row in rows if not row[-1])
    if failures:
        raise SystemExit(f"{failures} observed counts differ from the conjecture.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O.")
    main()
