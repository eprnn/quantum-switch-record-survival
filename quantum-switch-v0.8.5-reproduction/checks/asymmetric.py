"""Replay the fixed asymmetric reporting design."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sys

from asymmetric_tables import BITS, SETTINGS, OUTPUTS, RULES, B, DARK, V, VIS, born, raw, project, digest
import projection as M
import reference_model as REVIEW
import reporting as STRESS

R = STRESS.R
A=(F(1),F(99,100))
FLIPS=(F(0),F(11,50))
TEST=F(99,100)
PREDICTED_C=tuple(map(F,(
    "401999017807/424393347807", "1550381985307/1572776315307",
    "659864497091/671061662091", "1234055980841/1245253145841",
)))

def probability(out,ideal,slot,C):
    if slot in BITS:
        a,f=A[slot],FLIPS[slot]
        return 1-a if out==2 else a*(1-f if out==ideal else f)
    k=(B,C)[slot-2]
    return (1-k)*(1-DARK) if out==2 else k*(out==ideal)+(1-k)*DARK/2


def physical(C):
    target=raw(A,C,FLIPS)
    # Validate the latent law using the frozen switch source and reconstruct
    # each observed cell by a conditional-product contraction.
    latent=STRESS.phase_born(V,VIS)
    p=born()
    assert all(w==p.get(cell,0) for cell,w in latent.items())
    for x in SETTINGS:
        for o in OUTPUTS:
            q=F(0)
            for latent_o in product(BITS,repeat=4):
                mass=latent[x,latent_o]
                for k in range(4):
                    mass*=probability(o[k],latent_o[k],k,C)
                q+=mass
            assert q==target[x,o]>=0
        assert sum(target[x,o] for o in OUTPUTS if o[3]!=2)==DARK+(1-DARK)*C
    return target


def zero_witness(model):
    a={}
    for x in SETTINGS:
        x1,x2,_,_=x
        for j in BITS:
            rec=(0,x1) if j==0 else (x2,0)
            a[model.mass[j]]=F(1,2)
            for o in OUTPUTS:
                u,v,b,c=o
                pb=sum((1+(-1)**(k+j)*F(56,65))/2*probability(b,k,2,F(0)) for k in BITS)
                p=probability(u,rec[0],0,F(0))*probability(v,rec[1],1,F(0))*pb*probability(c,0,3,F(0))/2
                if p:
                    a[model.full[j,x,o]]=p
    return a


def canonical_score(p,rule):
    shown=project(p,rule)
    u=sum(w for (x,o),w in shown.items() if x=="0110" and o[2]=="1" and o[0] in "03")
    v=sum(w for (x,o),w in shown.items() if x=="1000" and o[2]=="0" and o[1] in "03")
    return shown["0000","0000"]-shown["0010","0000"]-shown["0010","0020"]-u-v


def coefficients():
    x,z=F(33,65),F(56,65)
    pm=B*(1-z)/2+(1-B)*DARK/2
    pp=B*(1+z)/2+(1-B)*DARK/2
    u=tuple(a*(1-f) for a,f in zip(A,FLIPS,strict=True))
    q=tuple(a*(pm*(1-f)+pp*f) for a,f in zip(A,FLIPS,strict=True))
    bob_abort=(1-B)*(1-DARK)
    alpha=(sum(q)+u[0]*u[1]*bob_abort*DARK)/2
    lam=(u[0]*u[1]*(B*VIS*x-bob_abort)-sum(q))/2
    penalties=tuple((1-DARK)*(pm+pp-p)/2 for p in q)
    assert lam==F(2239433,260000000)>0 and alpha>0
    qold=pm*F(99,100)+pp*F(1,100)
    retention_limit=qold/(pm+pp-qold)
    assert retention_limit==F(38469,455557)<F(1,5)
    return alpha,lam,penalties,retention_limit


def check_rule(path,rule,checkrule,zero,one,ptest,lambda_C,intercept,forecast):
    model,fibers,aff=M.build_model(STRESS,rule,zero,one)
    ref=REVIEW.fiber_map(checkrule)
    assert fibers=={(x,y):cells for x in SETTINGS for y,cells in ref.items()}
    spec=REVIEW.matrix_semantics(model.export(),ref,REVIEW.project(zero,ref),REVIEW.project(one,ref))
    source=path/"matrix.json"
    exact_path=path/"exact.json"
    target_path=path/"target-affine.json"
    rows={"tilt":str(V),"A1":str(A[0]),"A2":str(A[1]),"f1":str(FLIPS[0]),"f2":str(FLIPS[1]),
          "B":str(B),"dB":str(DARK),"dC":str(DARK),"visibility":str(VIS),"rule":rule,
          "rows":[[*M.key(x,o),str(z),str(s)] for (x,o),(z,s) in aff.items()]}
    assert STRESS.read_json(source)==model.export() and STRESS.read_json(target_path)==rows
    lp=R.matrix(source.read_bytes())
    cert=STRESS.read_json(exact_path)
    assert cert["matrix_sha256"]==digest(source)
    bounds=R.verify(lp,cert)
    assert bounds==cert["bounds"] and bounds["lower"]==bounds["upper"]
    optimum=F(bounds["upper"])
    x=R.vector(cert["primal"],lp.n)
    assert REVIEW.dual_bound(cert,spec)==optimum
    REVIEW.replay_primal(x,spec)
    endpoint=physical(optimum)
    checkpts=((F(0),zero),(F(1),one),(TEST,ptest),(optimum,endpoint))
    for q,p in checkpts:
        M.check_affine(STRESS,p,aff,rule,q)
        assert canonical_score(p,rule)==lambda_C*q-(1-q)*intercept
    assert canonical_score(endpoint,rule)<=0
    M.verify_witness(STRESS,model,lp,rule,x,endpoint,optimum)
    z=zero_witness(model)
    M.verify_witness(STRESS,model,lp,rule,z,zero,F(0))
    if TEST<=optimum:
        t=TEST/optimum
        p={i:(1-t)*z.get(i,F(0))+t*x.get(i,F(0)) for i in z.keys()|x.keys()}
        M.verify_witness(STRESS,model,lp,rule,p,ptest,TEST)
    r={"exact_cap":str(optimum),"named_observed_cells":len(fibers),
        "strictly_below_one":optimum<1,
        "C0_compatible":True,"C99_100":"compatible" if TEST<=optimum else "excluded",
        "common_score_cap":str(forecast),"score_gap_cap_minus_optimum":str(forecast-optimum),
        "common_score_actually_sharp":optimum==forecast,
        "score_at_optimum":str(canonical_score(endpoint,rule)),
        "exact_certificate_sha256":digest(exact_path)}
    print(json.dumps(r,sort_keys=True),file=sys.stderr,flush=True)
    return r,(model,lp,x,endpoint)


def grade(cap):
    if any(v==1 for v in cap.values()):
        return {"status":"unscorable","reason":"infinite odds"}
    odds={k:c/(1-c) for k,c in cap.items()}
    base=odds["full"]
    left=odds["drop-a1-miss"]-base
    right=odds["drop-a2-miss"]-base
    span=odds["drop-both-miss"]-base
    if not span or not left or not right:
        return {"status":"unscorable","reason":"zero denominator"}
    assert left>=0 and right>=0 and span>=0
    big,small=max(left,right),min(left,right)
    gap=abs(left-right)
    gate=gap/big>=F(1,5)
    residual={}
    for label,value in (("additive",left+right),("double-larger",2*big),("double-smaller",2*small)):
        ratio=(span-value)/span
        residual[label]={"signed_relative_residual":str(ratio),"absolute_relative_residual":str(abs(ratio)),
                         "loses":abs(ratio)>F(1,200)}
    win=not residual["additive"]["loses"] and all(residual[x]["loses"] for x in ("double-larger","double-smaller"))
    return {"status":("supports-additive-over-both-rivals" if win else "does-not-support-additive-over-both")
            if gate else "below-strong-discrimination-gate",
            "qualifies_strong_gate":gate, "drop_A1_increment_larger":left>right,
            "odds":{k:str(v) for k,v in odds.items()},"steps":[str(left),str(right)],"span":str(span),
            "relative_gap_larger":str(gap/big),"relative_gap_mean":str(2*gap/(left+right)),
            "relative_gap_smaller":str(gap/small),"residuals":residual}


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("artifacts", type=Path)
    args = p.parse_args()
    zero,one,ptest=(physical(c) for c in (F(0),F(1),TEST))
    alpha,lam,penalty,limit=coefficients()
    records={}
    data={}
    for rule,checkrule,forecast in zip(RULES,("full","drop-a1","drop-a2","drop-both"),PREDICTED_C,strict=True):
        offset=alpha+sum(penalty[i] for i in RULES[rule])
        assert offset/(offset+lam)==forecast
        records[rule],data[rule]=check_rule(args.artifacts/rule,rule,checkrule,zero,one,ptest,lam,offset,forecast)
    cap={rule:F(r["exact_cap"]) for rule,r in records.items()}
    for r1,r2 in M.TRANSFERS:
        if r2 in records:
            assert cap[r1]<=cap[r2]
            model,lp,_,_=data[r2]
            _,_,opt,target=data[r1]
            M.verify_witness(STRESS,model,lp,r2,opt,target,cap[r1])
    print(json.dumps({"tilt":str(V),"A":list(map(str,A)),"flips":list(map(str,FLIPS)),
                      "reported_C_test":str(TEST+(1-TEST)*DARK),
                      "cases":records,"grade":grade(cap),
                      "canonical_alpha":str(alpha),"canonical_lambda":str(lam),
                      "canonical_miss_penalties":list(map(str,penalty)),
                      "retention_only_smaller_gap_limit":str(limit)},
                     indent=2,sort_keys=True))


if __name__=="__main__":
    main()
