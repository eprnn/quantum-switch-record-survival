"""Check exact score saturation across the two additional panels."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys

import exact_lp as R

RULES = ("full","drop-a1-miss","drop-a2-miss","drop-both-miss")
def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def weight(setting, observed):
    """An integer score on any of the four observation fibers."""
    if setting=="0000" and observed=="0000":
        return 1
    if setting=="0010" and observed[:2]=="00" and observed[2] in "02" and observed[3]=="0":
        return -1
    if setting=="0110" and observed[0] in "03" and observed[2]=="1":
        return -1
    if setting=="1000" and observed[1] in "03" and observed[2]=="0":
        return -1
    return 0


def score(rows):
    f0 = sum(weight(x,o)*F(p) for x,o,p,s in rows)
    f1 = sum(weight(x,o)*(F(p)+F(s)) for x,o,p,s in rows)
    require(f0<0<f1, "Canonical score is not an interior-bound witness")
    return f0,f1,-f0/(f1-f0)


def summarize(cap, scores):
    v = {rule: cap[rule]/(1-cap[rule]) for rule in RULES}
    increments = [v[k]-v["full"] for k in RULES[1:3]]
    remainder = v["full"]+v["drop-both-miss"]-v["drop-a1-miss"]-v["drop-a2-miss"]
    return {"caps": {rule:str(cap[rule]) for rule in RULES},
            "increment_A1":str(increments[0]),"increment_A2":str(increments[1]),
            "e_full_plus_e_both_minus_two_singles":str(remainder),
            "common_score_at_C1":str(scores["full"][1]),
            "score_at_C0":{rule:str(scores[rule][0]) for rule in RULES}}


def read_artifact(path):
    return json.loads(path.read_bytes())


def verified_archive(R, folder):
    caps,scores={},{}
    for rule in RULES:
        path=folder/rule
        matrix=(path/"matrix.json").read_bytes()
        receipt=read_artifact(path/"exact.json")
        require(sha256(matrix).hexdigest()==receipt["matrix_sha256"], "Archive matrix digest mismatch")
        bounds=R.verify(R.matrix(matrix),receipt)
        require(bounds["lower"]==bounds["upper"], "Archive primal-dual gap")
        cap=F(bounds["upper"])
        rows=read_artifact(path/"target-affine.json")["rows"]
        raw={r["name"]:r for r in json.loads(matrix)["equalities"] if r["name"].startswith("raw:")}
        require(len(rows)==len(raw), "Target/matrix observed row count differs")
        for x,o,p,s in rows:
            r=raw[f"raw:{x}:{o}"]
            require(F(r["rhs"])==F(p) and -dict(R.vector(r["coeff"],1299)).get(0,F(0))==F(s),
                    "Exact target affine does not equal matrix")
        scores[rule]=score(rows)
        require(scores[rule][2]==cap,f"Canonical score does not attain {rule}")
        caps[rule]=cap
    require(len({s[1] for s in scores.values()})==1, "Score at C=1 differs over the maps")
    out=summarize(caps,scores)
    require(F(out["e_full_plus_e_both_minus_two_singles"])==0,"Archive additivity did not close")
    return out



def main():
    panels = Path(sys.argv[1])
    symmetric = verified_archive(R, panels / "symmetric" / "artifacts")
    expected = json.loads((panels / "symmetric/SHARED-SCORE.json").read_bytes())
    require(symmetric == expected, "Symmetric held-out score receipt differs")

    asymmetric_root = panels / "asymmetric"
    asymmetric = verified_archive(R, asymmetric_root / "artifacts")
    receipt = json.loads((asymmetric_root / "RESULT.json").read_bytes())
    require(asymmetric["caps"] == {name: row["exact_cap"] for name, row in receipt["cases"].items()},
            "Asymmetric held-out caps differ")
    require([asymmetric["increment_A1"], asymmetric["increment_A2"]] == receipt["grade"]["steps"],
            "Asymmetric held-out steps differ")
    require(asymmetric["common_score_at_C1"] == receipt["canonical_lambda"],
            "Asymmetric held-out shared score differs")
    print("PASS shared score saturates all four maps in both held-out panels")


if __name__ == "__main__":
    main()
