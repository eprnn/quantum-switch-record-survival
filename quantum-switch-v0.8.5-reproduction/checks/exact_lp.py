"""Verify archived LP witnesses with exact rational arithmetic."""

import hashlib
import json
from fractions import Fraction as Q
from typing import NamedTuple


class Row(NamedTuple):
    coeff: dict
    rhs: Q


class Matrix(NamedTuple):
    n: int
    objective: dict
    equalities: list
    inequalities: list


def need(ok, message):
    if not ok:
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def rational(raw):
    need(type(raw) in (str, int), f"Rational scalar must be a literal integer or fraction: {raw!r}")
    return Q(raw)


def vector(entries, length):
    values = {}
    for j, raw in entries:
        need(type(j) is int and 0 <= j < length and j not in values, f"Invalid sparse index {j}")
        values[j] = rational(raw)
    return {j: value for j, value in values.items() if value}


def matrix(raw):
    src = json.loads(raw)
    n = src["n"]
    need(type(n) is int and n > 0 and len(src["variables"]) == n, "Invalid variable dimension")
    return Matrix(n, vector(src["objective"], n), *(
        [Row(vector(row["coeff"], n), rational(row["rhs"])) for row in src[key]]
        for key in ("equalities", "inequalities")
    ))


def dot(a, b):
    return sum((value * b[j] for j, value in a.items() if j in b), Q(0))


def verify_primal(lp, x):
    for j, val in x.items():
        need(val >= 0, f"Negative primal variable {j}: {val}")
    for i, row in enumerate(lp.equalities):
        need(dot(row.coeff, x) == row.rhs, f"Unmet primal equality {i}")
    for i, row in enumerate(lp.inequalities):
        need(dot(row.coeff, x) <= row.rhs, f"Unmet primal inequality {i}")
    return dot(lp.objective, x)


def verify_dual(lp, y, z):
    for i, val in z.items():
        need(val >= 0, f"Negative inequality multiplier {i}: {val}")
    reduced = [-lp.objective.get(j, Q(0)) for j in range(lp.n)]
    upper = Q(0)
    for block, multipliers in ((lp.equalities, y), (lp.inequalities, z)):
        for i, value in multipliers.items():
            row = block[i]
            upper += row.rhs * value
            for j, coeff in row.coeff.items():
                reduced[j] += coeff * value
    for j, val in enumerate(reduced):
        need(val >= 0, f"Negative exact dual slack {j}: {val}")
    return upper


def verify(lp, cert):
    bounds = {}
    if "primal" in cert:
        bounds["lower"] = verify_primal(lp, vector(cert["primal"], lp.n))
    if "dual_eq" in cert or "dual_ub" in cert:
        y = vector(cert["dual_eq"], len(lp.equalities))
        z = vector(cert["dual_ub"], len(lp.inequalities))
        bounds["upper"] = verify_dual(lp, y, z)
    need(bool(bounds), "No certified bound")
    lo, hi = bounds.get("lower"), bounds.get("upper")
    need(lo is None or hi is None or lo <= hi, "Primal objective exceeds dual")
    return {key: str(val) for key, val in bounds.items()}


def sparse(values):
    return [[j, str(value)] for j, value in sorted(values.items()) if value]
