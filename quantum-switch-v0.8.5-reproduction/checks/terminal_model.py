"""Exact Born and reporting laws for the Alice-loss protocols."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product

B = Q(19, 20)
BITS = (0, 1)
MISS = 2
SETTINGS = tuple(product(BITS, BITS, BITS, (0,)))
BINARY = tuple(product(BITS, repeat=4))
OUTCOMES = tuple(product((0, 1, MISS), repeat=4))
ORDERS = ("A1-first", "A2-first")
TILTS = {"v2-5": Q(2, 5), "v1-19": Q(1, 19)}
RATES = {
    "a100": Q(1), "a99": Q(99, 100), "a95": Q(19, 20),
    "a90": Q(9, 10), "a80": Q(4, 5), "common": None,
}
# Pair (retained output slots, inputs which the marginal cannot depend on).
RC = (((0, 1, 3), (2,)), ((2,), (0, 1, 3)), ((0, 1, 2), (3,)))


def require(value, description):
    if not value:
        raise ValueError(description)


def laws(branch):
    return (*RC, ((branch, 2), (1 - branch,)))


def born(tilt):
    x_part = 2 * tilt / (1 + tilt**2)
    z_part = (1 - tilt**2) / (1 + tilt**2)
    ideal = {}
    for x in SETTINGS:
        x1, x2, y, _ = x
        for o in BINARY:
            a1, a2, b, c = o
            if x1 == x2 == 0:
                value = (1 + (-1)**(b+c+y) * x_part) / 4 if a1 == a2 == 0 else Q(0)
            else:
                value = sum(
                    (1 + (-1)**(b+j) * z_part) / 8
                    for j, record in enumerate(((0, x1), (x2, 0))) if record == (a1, a2)
                )
            ideal[x, o] = value
        require(all(ideal[x, o] >= 0 for o in BINARY), f"Invalid Born row {x}")
        require(sum(ideal[x, o] for o in BINARY) == 1, f"Born row normalization {x}")
    return ideal


def masks(alice, charlie):
    if alice is None:
        for s, b in product(BITS, repeat=2):
            yield (s, s, b, s), (charlie if s else 1-charlie) * (B if b else 1-B)
    else:
        rates = (alice, alice, B, charlie)
        for flags in product(BITS, repeat=4):
            weight = Q(1)
            for click, rate in zip(flags, rates, strict=True):
                weight *= rate if click else 1-rate
            yield flags, weight


def report(ideal, law):
    result = {(x, o): Q(0) for x in SETTINGS for o in OUTCOMES}
    for flags, w in law:
        for (x, o), v in ideal.items():
            if w and v:
                observed = tuple(b if click else MISS for b, click in zip(o, flags, strict=True))
                result[x, observed] += w * v
    return result


def physical(ideal, alice, charlie):
    return report(ideal, masks(alice, charlie))


def profile(table, alice, charlie):
    expected = {flags: Q(0) for flags in product(BITS, repeat=4)}
    expected.update(dict(masks(alice, charlie)))
    for x in SETTINGS:
        actual = {flags: Q(0) for flags in expected}
        for o in OUTCOMES:
            p = table[x, o]
            require(p >= 0, f"Negative physical cell {x}/{o}")
            actual[tuple(int(v != MISS) for v in o)] += p
        require(actual == expected and sum(actual.values()) == 1, f"Click mass mismatch {x}")
    return {"".join(map(str, k)): str(v) for k, v in expected.items()}


def thin(branches, keep, slots):
    """Use one fresh flag to retain or erase all designated records jointly."""
    require(0 <= keep <= 1, "Invalid thinning probability")
    thinned = defaultdict(Q)
    for (order, x, o), p in branches.items():
        dropped = tuple(MISS if j in slots else b for j, b in enumerate(o))
        thinned[order, x, o] += keep * p
        thinned[order, x, dropped] += (1-keep) * p
    return dict(thinned)


def zero_charlie(tilt, alice):
    """An exact mixture of incoherent orders when the Charlie bit is erased."""
    z_part = (1 - tilt**2) / (1 + tilt**2)
    result = {}
    for x in SETTINGS:
        x1, x2, _, _ = x
        for j, order in enumerate(ORDERS):
            if alice is None:
                r = (MISS, MISS)
            else:
                r = (0, x1) if j == 0 else (x2, 0)
            for b in (0, 1):
                result[order, x, (*r, b, MISS)] = B * (1 + (-1)**(b+j)*z_part) / 4
            result[order, x, (*r, MISS, MISS)] = (1-B) / 2
    if alice is not None:
        result = thin(thin(result, alice, (0,)), alice, (1,))
    return result


def check_null(branches, target):
    require(all(k in ORDERS and x in SETTINGS and o in OUTCOMES and p >= 0
                for (k, x, o), p in branches.items()), "Invalid branch cells")
    mass = []
    for j, order in enumerate(ORDERS):
        rows = [[(o, branches.get((order, x, o), Q(0))) for o in OUTCOMES]
                for x in SETTINGS]
        totals = [sum(p for _, p in row) for row in rows]
        require(all(v == totals[0] for v in totals), f"Setting-dependent order mass {order}")
        mass.append(totals[0])
        for kept, independent in laws(j):
            observed = {}
            for x, row in zip(SETTINGS, rows, strict=True):
                key = tuple(v for i, v in enumerate(x) if i not in independent)
                marginal = defaultdict(Q)
                for o, p in row:
                    marginal[tuple(o[i] for i in kept)] += p
                require(key not in observed or marginal == observed[key],
                        f"Ordered marginal differs {order}/{kept}/{x}")
                observed[key] = marginal
    require(sum(mass) == 1, "Full table does not normalize")
    for (x, o), p in target.items():
        require(sum(branches.get((k, x, o), Q(0)) for k in ORDERS) == p,
                f"Full observed-cell mismatch {x}/{o}")
    return tuple(mass)
