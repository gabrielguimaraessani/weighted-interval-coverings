"""Compute the band count directly, without reading the conjecture table."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json

if __package__:
    from .celulas import bandas
else:
    from celulas import bandas

RULES = ("214", "224", "241", "242", "244")


def cases(mode):
    """Return a fixed sequence of (m, rule) pairs."""
    if mode == "demo":
        return [(85, r) for r in RULES]
    if mode == "sample":
        return ([(m, r) for m in (85, 336, 337, 338) for r in RULES]
                + [(347, "244"), (363, "244")])
    if mode == "window":
        return [(m, r) for m in range(84, 338) for r in RULES]
    raise ValueError(mode)


def encode(x):
    """Triple for (a + b sqrt(D)) / c."""
    return [x.a, x.b, x.c]


def count_one(case):
    """Return plain integers so worker processes never exchange field objects."""
    m, rule = case
    intervals = bandas(m, 2, rule)
    return {
        "m": m,
        "rule": rule,
        "D": 4*m*(m+2),
        "count": len(intervals),
        "bands": [[encode(left), encode(right)] for left, right in intervals],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    for mode, help_text in [
        ("demo", "five rules at m=85"),
        ("sample", "22 pairs selected for the paper"),
        ("window", "all 1270 pairs with 84 <= m <= 337 (slow)"),
    ]:
        group.add_argument("--" + mode, action="store_const", const=mode,
                           dest="mode", help=help_text)
    group.add_argument("--m", type=int, help="one m >= 84, optionally with --rule")
    parser.add_argument("--rule", choices=RULES, help="one rule for --m")
    parser.add_argument("--workers", type=int, default=1,
                        help="independent worker processes, default 1")
    args = parser.parse_args()
    if args.workers <= 0:
        parser.error("--workers must be positive")
    if args.m is not None:
        if args.m < 84:
            parser.error("this study uses m >= 84")
        work = [(args.m, r) for r in ([args.rule] if args.rule else RULES)]
    else:
        if args.rule:
            parser.error("--rule requires --m")
        work = cases(args.mode)

    if args.workers == 1:
        rows = list(map(count_one, work))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(count_one, work))
    print(json.dumps({"n": 2, "cases": rows}, separators=(",", ":")))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O to keep all invariant checks.")
    main()
