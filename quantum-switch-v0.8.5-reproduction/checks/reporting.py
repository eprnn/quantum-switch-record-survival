"""Build the two-order model and exact observed reporting law."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
import json
from math import prod

import exact_lp as R
import terminal_model as M

A = B = F(19, 20)


def read_json(path):
    return json.loads(path.read_bytes())


def bits(seq):
    return "".join(map(str, seq))


def phase_born(v, vis):
    ideal = M.born(v)
    sx = 2*v/(1+v*v)
    mixed = {}
    for (x, o), original in ideal.items():
        a1, a2, b, c = o
        # Z on the control exchanges Charlie's X outcomes. At non-00
        # Alice inputs the order records already removed the coherence.
        flipped = ideal[x, (a1, a2, b, 1-c)]
        actual = ((1+vis)*original+(1-vis)*flipped)/2
        check = ((1+(-1)**(b+c+x[2])*vis*sx)/4 if (a1, a2) == (0, 0) else F(0)) \
            if x[:2] == (0, 0) else original
        assert actual == check
        mixed[x, o] = actual
    return mixed


def alice_channel(observed, ideal, e):
    if observed == M.MISS:
        return 1-A
    return A*e if observed != ideal else A*(1-e)


def endpoint_channel(observed, ideal, retention, dark):
    if observed == M.MISS:
        return (1-retention)*(1-dark)
    return retention*(observed == ideal)+(1-retention)*dark/2


def channels(c, dark, e):
    return [
        [[alice_channel(r, b, e) for r in range(3)] for b in (0, 1)],
        [[alice_channel(r, b, e) for r in range(3)] for b in (0, 1)],
        [[endpoint_channel(r, b, B, dark) for r in range(3)] for b in (0, 1)],
        [[endpoint_channel(r, b, c, dark) for r in range(3)] for b in (0, 1)],
    ]


def physical(born, c, dark, e):
    kernel = channels(c, dark, e)
    assert all(sum(row) == 1 and min(row) >= 0 for k in kernel for row in k)
    raw = {(x, o): F(0) for x, o in product(M.SETTINGS, M.OUTCOMES)}
    for (x, ideal), p in born.items():
        if p:
            for o in M.OUTCOMES:
                raw[x, o] += p*prod(k[b][r] for k, b, r in zip(kernel, ideal, o, strict=True))
    # Independently split true retention and fabrication for the measured
    # click pattern. Alice flips must never change its detection probabilities.
    rates = (A, A, B+(1-B)*dark, c+(1-c)*dark)
    for x in M.SETTINGS:
        masks = defaultdict(F)
        for o in M.OUTCOMES:
            assert raw[x, o] >= 0
            masks[tuple(b != M.MISS for b in o)] += raw[x, o]
        assert sum(masks.values()) == 1
        for mask, weight in masks.items():
            assert weight == prod(r if seen else 1-r for r, seen in zip(rates, mask, strict=True))
    return raw


def physical_by_events(born, c, dark, e):
    """Push independent Bernoulli erasures, then flips and accidental reports."""
    rows = dict(born)

    def stage(slot, transitions):
        nonlocal rows
        after = defaultdict(F)
        for (x, o), probability in rows.items():
            if probability:
                for outcome, weight in transitions(o[slot]):
                    observed = o[:slot] + (outcome,) + o[slot+1:]
                    after[x, observed] += probability*weight
        rows = after

    for slot, rate in enumerate((A, A, B, c)):
        stage(slot, lambda bit: ((bit, rate), (M.MISS, 1-rate)))
    for slot in (0, 1):
        stage(slot, lambda bit: ((bit, 1-e), (1-bit, e)) if bit in (0, 1) else ((bit, F(1)),))
    for slot in (2, 3):
        stage(slot, lambda bit: ((0, dark/2), (1, dark/2), (M.MISS, 1-dark))
              if bit == M.MISS else ((bit, F(1)),))
    return {(x, o): rows.get((x, o), F(0)) for x, o in product(M.SETTINGS, M.OUTCOMES)}


def zero_witness(v, dark, e):
    kernel = channels(F(0), dark, e)
    c = (1-v*v)/(1+v*v)
    branches = {}
    for x in M.SETTINGS:
        x1, x2, _, _ = x
        for j, label in enumerate(M.ORDERS):
            a1, a2 = (0, x1) if j == 0 else (x2, 0)
            for o in M.OUTCOMES:
                r1, r2, rb, rc = o
                pb = sum((1+(-1)**(b+j)*c)*kernel[2][b][rb]/2 for b in (0, 1))
                branches[label, x, o] = kernel[0][a1][r1]*kernel[1][a2][r2]*pb*kernel[3][0][rc]/2
    return branches


@dataclass
class Row:
    name: str
    terms: dict
    rhs: F


class Model:
    def __init__(self, zero, one):
        self.eta = 0
        self.variables = ["true-charlie-retention"]
        self.variables.extend(f"mass:{label}" for label in M.ORDERS)
        self.mass = {j: j+1 for j in (0, 1)}
        self.full = {}
        for j, x, o in product((0, 1), M.SETTINGS, M.OUTCOMES):
            self.full[j, x, o] = len(self.variables)
            self.variables.append(f"full:{M.ORDERS[j]}:{bits(x)}:{bits(o)}")
        self.equalities = [Row("total-mass", {1:F(1),2:F(1)}, F(1))]
        self.inequalities = [Row("C-bound", {self.eta:F(1)}, F(1))]
        for j, label in enumerate(M.ORDERS):
            for x in M.SETTINGS:
                coeff = {self.full[j,x,o]: F(1) for o in M.OUTCOMES}
                coeff[self.mass[j]] = F(-1)
                self.equalities.append(Row(f"branch-mass:{label}:{bits(x)}", coeff, F(0)))
            for keep, varying in M.laws(j):
                fiber = defaultdict(list)
                for o in M.OUTCOMES:
                    fiber[tuple(o[k] for k in keep)].append(o)
                for x in M.SETTINGS:
                    ref = tuple(0 if k in varying else s for k, s in enumerate(x))
                    if ref != x:
                        for held, outcomes in fiber.items():
                            coeff = {self.full[j,t,o]: F(sign)
                                     for o in outcomes for t, sign in ((x,1),(ref,-1))}
                            name = f"marg:{label}:{bits(keep)}:{bits(varying)}:{bits(x)}:{bits(held)}"
                            self.equalities.append(Row(name, coeff, F(0)))
        for (x, o), constant in zero.items():
            coeff = {self.full[j,x,o]: F(1) for j in (0, 1)}
            difference = one[x, o]-constant
            if difference:
                coeff[self.eta] = -difference
            self.equalities.append(Row(f"raw:{bits(x)}:{bits(o)}", coeff, constant))
        assert len(self.variables) == 1299 and len(self.equalities) == 989

    def export(self):
        def pack(rows):
            return [{"name": row.name, "rhs": str(row.rhs), "coeff": R.sparse(row.terms)} for row in rows]
        return {"n": len(self.variables), "variables": self.variables, "objective": [[self.eta, "1"]],
                "equalities": pack(self.equalities), "inequalities": pack(self.inequalities)}

    def branches(self, vector):
        return {(M.ORDERS[j], x, o): vector.get(index, F(0)) for (j,x,o),index in self.full.items()}
