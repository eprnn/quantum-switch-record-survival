"""Replay the fixed symmetric reporting design."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys

import projection as MISSING
import reference_model as REVIEW
import reporting as STRESS

R = STRESS.R
RULES = ("full","drop-a1-miss","drop-a2-miss","drop-both-miss")
REVIEW_RULES = ("full","drop-a1","drop-a2","drop-both")
TILT = F(3,11)
TEST = F(3,5)
TOLERANCE = F(1,200)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()

REVIEW.TILT = TILT


def target(born,C):
    raw=MISSING.source_targets(STRESS,born,C)
    assert raw==REVIEW.raw(C)
    return raw


def check_price(caps):
    if any(p==1 for p in caps.values()):
        return {"status":"unscorable","reason":"A cap equals one and has infinite reciprocal loss odds."}
    e={k:p/(1-p) for k,p in caps.items()}
    m=(e["full"]+e["drop-both-miss"])/2
    span=e["drop-both-miss"]-e["full"]
    if not m or not span:
        return {"status":"unscorable","reason":"The midpoint or span scale is zero."}
    differences={}
    for label in ("drop-a1-miss","drop-a2-miss"):
        delta=e[label]-m
        differences[label]={"signed_midpoint_error":str(delta),
                            "span_fraction":str(abs(delta)/span),
                            "midpoint_fraction":str(abs(delta)/m),
                            "loses_span":abs(delta)/span>TOLERANCE,
                            "loses_midpoint":abs(delta)/m>TOLERANCE,
                            "increments":[str(e[label]-e["full"]),str(e["drop-both-miss"]-e[label])]}
    pass_span=not any(r["loses_span"] for r in differences.values())
    pass_mid=not any(r["loses_midpoint"] for r in differences.values())
    return {"status":"pass" if pass_span and pass_mid else "fail" if not pass_span and not pass_mid else "scale-disagreement",
            "e":{label:str(v) for label,v in e.items()},"midpoint":str(m),"span":str(span),
            "pass_span":pass_span,"pass_midpoint":pass_mid,"threshold":"1/200","single_drops":differences}


def check_matrix(folder,rule,review_rule,born,zero,one):
    model,fibers,affine=MISSING.build_model(STRESS,rule,zero,one)
    seen=REVIEW.fiber_map(review_rule)
    assert fibers=={(x,obs):cells for x in REVIEW.STARTS for obs,cells in seen.items()}
    observed_zero,observed_one=(REVIEW.project(p,seen) for p in (zero,one))
    matrix=model.export()
    spec=REVIEW.matrix_semantics(matrix,seen,observed_zero,observed_one)
    mp,ep=tuple(folder/n for n in ("matrix.json","exact.json"))
    ap=folder/"target-affine.json"
    packed=MISSING.pack_target(STRESS,rule,affine)
    packed["tilt"]=str(TILT)
    assert packed["V"]=="49/50" and packed["A"]==packed["B"]=="19/20"
    assert packed["d"]=="1/1000" and packed["e"]=="1/100"
    assert STRESS.read_json(mp)==matrix and STRESS.read_json(ap)==packed
    lp=R.matrix(mp.read_bytes())
    cert=STRESS.read_json(ep)
    assert cert["matrix_sha256"]==digest(mp)
    bounds=R.verify(lp,cert)
    assert bounds==cert["exact_objectives"] and bounds["lower"]==bounds["upper"]
    c=F(bounds["upper"])
    assert c==REVIEW.dual_bound(cert,spec)
    x=R.vector(cert["primal"],lp.n)
    REVIEW.replay_primal(x,spec)

    at_optimum=target(born,c)
    for rate,raw in ((F(0),zero),(F(1),one),(c,at_optimum),(TEST,target(born,TEST))):
        MISSING.check_affine(STRESS,raw,affine,rule,rate)
    masses=MISSING.verify_witness(STRESS,model,lp,rule,x,at_optimum,c)
    branch_zero=STRESS.zero_witness(TILT,MISSING.DARK,MISSING.FLIP)
    control={model.mass[j]:F(1,2) for j in (0,1)}
    control.update({i:branch_zero[STRESS.M.ORDERS[j],s,o] for (j,s,o),i in model.full.items()})
    MISSING.verify_witness(STRESS,model,lp,rule,control,zero,F(0))
    if TEST<=c:
        q=TEST/c
        test={i:x.get(i,0)*q+control.get(i,0)*(1-q) for i in range(lp.n)}
        MISSING.verify_witness(STRESS,model,lp,rule,test,target(born,TEST),TEST)

    result={"rule":rule,"cap":str(c),"cap_float":float(c),"cells":len(fibers),"latent_columns":lp.n,
            "physical_c0_compatible":True,"physical_c3_5":"compatible" if TEST<=c else "excluded",
            "branch_masses":list(map(str,masses)),"exact_certificate_sha256":digest(ep)}
    print(json.dumps(result),file=sys.stderr,flush=True)
    return result,(model,lp,x,at_optimum)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("artifacts", type=Path)
    args = parser.parse_args()
    x,z=2*TILT/(1+TILT*TILT),(1-TILT*TILT)/(1+TILT*TILT)
    assert (x,z)==(F(33,65),F(56,65)) and x*x+z*z==1
    born=STRESS.phase_born(TILT,MISSING.VIS)
    zero,one=(target(born,F(c)) for c in (0,1))
    records={}
    cases={}
    for rule,review_rule in zip(RULES,REVIEW_RULES,strict=True):
        records[rule],cases[rule]=check_matrix(args.artifacts/rule,rule,review_rule,born,zero,one)
    caps={key:F(row["cap"]) for key,row in records.items()}
    for first,second in MISSING.TRANSFERS:
        if first not in records or second not in records:
            continue
        assert caps[first]<=caps[second]
        src_model,_,src,raw=cases[first]
        dst_model,dst_lp,_,_=cases[second]
        assert src_model.full==dst_model.full
        MISSING.verify_witness(STRESS,dst_model,dst_lp,second,src,raw,caps[first])
    for base in (zero,one):
        assert all(p==base[REVIEW.swap_x(s),REVIEW.swap_o(o)] for (s,o),p in base.items())
    a,b="drop-a1-miss","drop-a2-miss"
    assert caps[a]==caps[b]
    src_model,_,src,raw=cases[a]
    dst_model,dst_lp,_,_=cases[b]
    swapped={dst_model.eta:caps[a]}
    for j in (0,1):
        swapped[dst_model.mass[1-j]]=src.get(src_model.mass[j],F(0))
    for (j,st,o),i in src_model.full.items():
        swapped[dst_model.full[1-j,REVIEW.swap_x(st),REVIEW.swap_o(o)]]=src.get(i,F(0))
    MISSING.verify_witness(STRESS,dst_model,dst_lp,b,swapped,raw,caps[a])
    output={"tilt":str(TILT),"axes":[str(x),str(z)],"cases":records,
            "single_drop_symmetry_exact":True,"refinement_endpoint_witness_replay":True,
            "forecast":check_price(caps)}
    print(json.dumps(output,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
