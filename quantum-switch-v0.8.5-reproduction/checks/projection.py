"""Project raw observations and check exact witnesses."""

from fractions import Fraction as F
from itertools import product

V, VIS, DARK, FLIP = F(1, 5), F(49, 50), F(1, 1000), F(1, 100)
TEST = F(3, 5)
EXPECTED_FULL = F(428819856923, 1356452833923)
UNAVAILABLE = 3
RULES = {
    "full": ((), False, 648),
    "drop-a1-miss": ((0,), False, 504),
    "drop-a2-miss": ((1,), False, 504),
    "drop-both-miss": ((0, 1), False, 456),
    "drop-both-all": ((0, 1), True, 72),
}
TRANSFERS = (
    ("full", "drop-a1-miss"),
    ("full", "drop-a2-miss"),
    ("drop-a1-miss", "drop-both-miss"),
    ("drop-a2-miss", "drop-both-miss"),
    ("drop-both-miss", "drop-both-all"),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)

def key(x, o):
    return "".join(map(str, x)), "".join(map(str, o))


def observation(o, rule, miss):
    drop, every_start, _ = RULES[rule]
    if every_start or o[3] == miss:
        return tuple(UNAVAILABLE if i in drop else b for i, b in enumerate(o))
    return o


def build_model(stress, rule, zero, one):
    """Keep original non-fit rows and all two-branch latent columns."""
    model = stress.Model(zero, one)
    model.equalities = [r for r in model.equalities if not r.name.startswith("raw:")]
    require(len(model.equalities) == 341, "Original full latent row count changed")
    outcomes = stress.M.OUTCOMES
    fibers = {}
    for x, o in product(stress.M.SETTINGS, outcomes):
        obs = observation(o, rule, stress.M.MISS)
        fibers.setdefault((x, obs), []).append(o)
    require(len(fibers) == RULES[rule][2], f"Wrong number of observed cells for {rule}")
    affine = {}
    for (x, obs), raw in fibers.items():
        constant = sum(zero[x, o] for o in raw)
        slope = sum(one[x, o] - zero[x, o] for o in raw)
        affine[x, obs] = constant, slope
        terms = {model.full[j, x, o]: F(1) for j, o in product((0, 1), raw)}
        if slope:
            terms[model.eta] = -slope
        setting, row = key(x, obs)
        model.equalities.append(stress.Row(f"raw:{setting}:{row}", terms, constant))
    return model, fibers, affine


def push_target(stress, table, rule):
    """Independently sum raw probabilities into the selected observed record."""
    seen = {}
    for (x, o), p in table.items():
        obs = observation(o, rule, stress.M.MISS)
        seen[x, obs] = seen.get((x, obs), F(0)) + p
    for x in stress.M.SETTINGS:
        row = [p for (setting, _), p in seen.items() if setting == x]
        require(sum(row) == 1 and min(row) >= 0, "Observed row is not a distribution")
    return seen


def pack_target(stress, rule, affine):
    return {
        "tilt": str(V), "V": str(VIS), "d": str(DARK), "e": str(FLIP),
        "A": str(stress.A), "B": str(stress.B), "observation": rule,
        "abort_code": stress.M.MISS, "unavailable_code": UNAVAILABLE,
        "rows": [[*key(x, o), str(u), str(v)] for (x, o), (u, v) in affine.items()],
    }


def verify_witness(stress, model, lp, rule, values, raw, claimed_c):
    exact_c = stress.R.verify_primal(lp, values)
    require(exact_c == claimed_c, f"Primal retention differs for {rule}")
    branches = model.branches(values)
    masses = stress.M.check_null(branches, {})
    require(tuple(values.get(model.mass[j], F(0)) for j in (0, 1)) == masses,
            "Mass columns differ from normalized full branch masses")
    completion = {(x, o): sum(branches[k, x, o] for k in stress.M.ORDERS) for x, o in raw}
    require(push_target(stress, completion, rule) == push_target(stress, raw, rule),
            f"Direct observation check failed in {rule}")
    return masses


def source_targets(stress, born, c):
    target = stress.physical(born, c, DARK, FLIP)
    require(target == stress.physical_by_events(born, c, DARK, FLIP),
            f"Independent erasure and reporting check failed at C={c}")
    return target


def check_affine(stress, raw, affine, rule, c):
    got = {(x, obs): u + c*v for (x, obs), (u, v) in affine.items()}
    require(got == push_target(stress, raw, rule), f"Projection affine fit failed at C={c}")
