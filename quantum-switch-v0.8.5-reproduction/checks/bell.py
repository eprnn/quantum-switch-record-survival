"""Validate clean and noisy Bell caps and a projected counterexample exactly."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
import sys


SIGNS = (1, -1, 0)  # A zero sign labels a miss in the clean certificates.
TRITS = (0, 1, 2)  # In the noisy certificate 0 and 1 are bits, 2 is a miss.
Z, X = Q(21, 29), Q(20, 29)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def cells(outcomes):
    return product(range(2), range(2), outcomes, outcomes)


def check_local(table, entries, outcomes):
    weights = {}
    for strategy, weight in entries:
        strategy = tuple(strategy)
        weight = Q(weight)
        require(len(strategy) == 4 and all(value in outcomes for value in strategy),
                "invalid deterministic Bell response")
        require(weight > 0 and strategy not in weights, "invalid local weight")
        weights[strategy] = weight
    require(sum(weights.values()) == 1, "local weights must sum to one")
    require(len(table) == 36, "expected all 36 trinary cells")
    for (y, setting, bob, other), probability in table.items():
        predicted = sum(weight for strategy, weight in weights.items()
                        if strategy[y] == bob and strategy[2 + setting] == other)
        require(probability >= 0 and probability == predicted,
                f"incorrect Bell witness at {(y, setting, bob, other)}")


def clean_table(B, q, C):
    table = {}
    for y, setting, bob, other in cells(SIGNS):
        retention = C if setting else q
        correlation = (-1) ** y * X if setting else Z
        if bob and other:
            value = B * retention * (1 + bob * other * correlation) / 4
        elif bob:
            value = B * (1 - retention) / 2
        elif other:
            value = (1 - B) * retention / 2
        else:
            value = (1 - B) * (1 - retention)
        table[y, setting, bob, other] = value
    return table


def chsh_coefficient(y, setting, bob, other):
    # Bob's misses map to +1 at y=0 and -1 at y=1. Both other misses map to +1.
    return (-1) ** (y * setting) * (bob or (-1) ** y) * (other or 1)


def chsh(table):
    return sum(chsh_coefficient(*cell) * value for cell, value in table.items())


def marginal(law, context, y, predicate):
    return sum(probability for (settings, reports), probability in law.items()
               if settings[:3] == (*context, y) and predicate(reports))


def clean_record_projection(matched_model, C, q):
    """Use the clean order tags and central Charlie trit, then thin Z by q."""
    law = matched_model["physical"]((0, 1), False, C)
    result = {}
    for y, bob in product(range(2), TRITS):
        report = SIGNS[bob]
        plus = marginal(law, (1, 0), y, lambda o: o[1] == 1 and o[2] == bob)
        minus = marginal(law, (0, 1), y, lambda o: o[0] == 1 and o[2] == bob)
        all_bob = marginal(law, (0, 0), y, lambda o: o[2] == bob)
        require(plus + minus == all_bob, "clean order-tag saturation")
        result[y, 0, report, 1] = q * plus
        result[y, 0, report, -1] = q * minus
        result[y, 0, report, 0] = (1 - q) * all_bob
        for charlie in TRITS:
            result[y, 1, report, SIGNS[charlie]] = marginal(
                law, (0, 0), y, lambda o: o == (0, 0, bob, charlie))
    return result


def check_clean(certificate, replay):
    for strategy in product(SIGNS, repeat=4):
        score = sum(chsh_coefficient(y, setting, strategy[y], strategy[2 + setting])
                    for y, setting in product(range(2), repeat=2))
        require(abs(score) <= 2, "CHSH bound at a local trinary vertex")

    matched = replay / "matched"
    matched_model = runpy.run_path(str(matched / "verify.py"))
    expected_caps = {
        Q(1): (Q(29, 41), Q(2, 5), Q(29, 35)),
        Q(19, 20): (Q(551, 750), Q(152, 351), Q(1102, 1301)),
    }
    for B, (lossy, perfect_z, terminal) in expected_caps.items():
        records = certificate[str(B)]
        # Both sides are biaffine in (q, C), so their four corner values fix
        # the CHSH polynomial throughout the square.
        for q, C in product((Q(0), Q(1)), repeat=2):
            require(chsh(clean_table(B, q, C)) ==
                    2 * B * (q * Z + C * X) + 2 * (1 - B) * (1 - C),
                    "clean CHSH polynomial differs")
        for policy, cap in (("all_lossy", lossy), ("persistent", perfect_z)):
            record = records[policy]
            q = cap if policy == "all_lossy" else Q(1)
            table = clean_table(B, q, cap)
            require(Q(record["critical"]) == cap and record["cells"] == len(table),
                    "clean certificate cap or dimension differs")
            check_local(table, ((entry["responses"], entry["weight"])
                                for entry in record["exact_local_weights"]), SIGNS)
            endpoints = tuple(
                chsh(clean_table(B, C if policy == "all_lossy" else Q(1), C))
                for C in (Q(0), Q(1))
            )
            require(endpoints == (Q(record["CHSH_C0"]), Q(record["CHSH_C1"])),
                    "clean certificate CHSH endpoints differ")
            start, end = endpoints
            require(start <= 2 < end and cap == (2 - start) / (end - start)
                    and chsh(table) == 2, "clean CHSH cap is not sharp")
            if B == matched_model["B"]:
                require(table == clean_record_projection(matched_model, cap, q),
                        "clean Bell table differs from archived matched target")
        require(Q(records["switch_terminal"]) == terminal == 2 * lossy / (1 + lossy),
                "terminal switch cap relation differs")
        if B == matched_model["B"]:
            require(perfect_z == matched_model["CAP_FULL"]
                    and terminal == matched_model["CAP_TERMINAL"],
                    "clean caps differ from the archived matched switch caps")
        print(f"PASS clean Bell B={B}: lossy Z/X {lossy}, perfect Z {perfect_z}; "
              f"terminal switch {terminal}; 36 cells per witness and CHSH sharpness at 81 vertices")

    lossy, perfect_z, terminal = expected_caps[Q(19, 20)]
    differences = {
        "switch_terminal_minus_full": 100 * (terminal - perfect_z),
        "switch_terminal_minus_Bell_terminal": 100 * (terminal - lossy),
        "Bell_terminal_minus_full": 100 * (lossy - perfect_z),
    }
    require(differences == {name: Q(value) for name, value in
                           certificate["percentage_point_differences"].items()},
            "matched threshold differences differ")


def noisy_projection(law):
    result = {}
    for y, bob in product(range(2), TRITS):
        bob_mass = marginal(law, (0, 0), y, lambda o: o[2] == bob)
        z_plus = marginal(law, (0, 1), y, lambda o: o[0] == 0 and o[2] == bob)
        z_minus = marginal(law, (1, 0), y, lambda o: o[1] == 0 and o[2] == bob)
        x_plus = marginal(law, (0, 0), y, lambda o: o == (0, 0, bob, 0))
        x_minus = marginal(law, (0, 0), y, lambda o: o == (0, 0, bob, 1))
        for setting, (plus, minus) in enumerate(((z_plus, z_minus), (x_plus, x_minus))):
            for other, probability in enumerate((plus, minus, bob_mass - plus - minus)):
                result[y, setting, bob, other] = probability
    return result


def noisy_switch_slack(law):
    left = marginal(law, (0, 0), 0, lambda o: o == (0, 0, 0, 0))
    central = marginal(law, (0, 0), 1,
                       lambda o: o[:2] == (0, 0) and o[2] in (0, 2) and o[3] == 0)
    first = marginal(law, (0, 1), 1, lambda o: o[0] == 0 and o[2] == 1)
    second = marginal(law, (1, 0), 0, lambda o: o[1] == 0 and o[2] == 0)
    return central + first + second - left


def ordinary_noisy_table(law):
    """Use one noisy Alice report for Z and the full Charlie trit for X."""
    result = {}
    for y, setting, bob, other in cells(TRITS):
        if setting == 0:
            probability = marginal(law, (0, 1), y, lambda o: o[0] == other and o[2] == bob)
        else:
            probability = marginal(law, (0, 0), y, lambda o: o[2:] == (bob, other))
        result[y, setting, bob, other] = probability
    return result


def check_noisy_ordinary(certificate, physical):
    cap = Q(324841, 748841)
    require(Q(certificate["critical"]) == cap
            and certificate["response_order"] == ["B0", "B1", "Z", "X"],
            "ordinary noisy certificate cap or response order differs")
    # Clauser–Horne slack. In this equivalent orientation the third Z outcome
    # contributes to the y=0 term alongside the Z=1 outcome.
    chain = {
        (0, 1, 0, 0): -1,
        (1, 1, 0, 0): 1,
        (1, 1, 2, 0): 1,
        (1, 0, 1, 0): 1,
        (0, 0, 0, 1): 1,
        (0, 0, 0, 2): 1,
    }
    for strategy in product(TRITS, repeat=4):
        slack = sum(weight for (y, setting, bob, other), weight in chain.items()
                    if strategy[y] == bob and strategy[2 + setting] == other)
        require(slack >= 0, "noisy ordinary CH bound at a local trinary vertex")
    for C in (Q(0), cap):
        table = ordinary_noisy_table(physical(C))
        check_local(table, certificate["local_witnesses"][str(C)], TRITS)
    # The archived reporting law is affine in C, so the two endpoint witnesses
    # give feasibility below the cap and the affine CH slack separates above it.
    zero, at_cap, one = (
        sum(weight * table[cell] for cell, weight in chain.items())
        for table in (ordinary_noisy_table(physical(C)) for C in (Q(0), cap, Q(1)))
    )
    require(at_cap == 0 and zero > 0 > one and cap == zero / (zero - one),
            "ordinary noisy CH cap is not sharp")
    print(f"PASS noisy ordinary Bell cap {cap}: 36 cells per witness and CH sharpness at 81 vertices")


def check_noisy(certificate, ordinary_certificate, replay):
    source = replay / "deletion" / "replay.py"
    require(sha256(source.read_bytes()).hexdigest() == certificate["source_script_sha256"],
            "noisy witness has a different source model")
    model = runpy.run_path(str(source))
    C = Q(2, 5)
    cap = Q(428819856923, 1356452833923)
    require(Q(certificate["C"]) == C and C > cap == model["CASES"]["full"][2],
            "noisy retention or archived switch cap differs")
    physical = model["physical"]
    check_noisy_ordinary(ordinary_certificate, physical)
    law = physical(C)
    slack = noisy_switch_slack(law)
    require(slack == Q(certificate["switch_slack"]) < 0
            and noisy_switch_slack(physical(cap)) == 0, "noisy four-event switch slack differs")
    table = noisy_projection(law)
    require(certificate["three_outcome_Bell_projection_local"] is True
            and certificate["cells_verified"] == len(table), "noisy certificate metadata differs")
    check_local(table, certificate["assignments_B0_B1_Z_X_and_weights"], TRITS)
    print(f"PASS noisy C={C}: 36 Bell-local projected cells; four-event switch slack {slack}")


if __name__ == "__main__":
    evidence, replay = map(Path, sys.argv[1:])
    check_clean(read_json(evidence / "ASTRA-BELL.json"), replay)
    check_noisy(read_json(evidence / "ASTRA-NOISY.json"),
                read_json(evidence / "NOISY-ORDINARY.json"), replay)
