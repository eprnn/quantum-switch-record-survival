"""Independent exact two-order model and observation checks."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product

BITS = (0,1)
ABORT, UNAVAILABLE = 2,3
STATES = (*BITS,ABORT)
STARTS = tuple(product(BITS,BITS,BITS,(0,)))
OUTPUTS = tuple(product(STATES,repeat=4))
ORDERS = ("A1-first","A2-first")
CASES = ("full","drop-a1","drop-a2","drop-both","drop-all")
FOLDERS = {"full":"full","drop-a1":"drop-a1-miss","drop-a2":"drop-a2-miss",
           "drop-both":"drop-both-miss","drop-all":"drop-both-all"}
DROP = {
    "full": (),
    "drop-a1": (0,),
    "drop-a2": (1,),
    "drop-both": (0,1),
    "drop-all": (0,1),
}
THRESHOLD = Q(3,5)
ANCHOR = Q(428819856923,1356452833923)
A = B = Q(19,20)
FLIP = Q(1,100)
DARK = Q(1,1000)
V = Q(49,50)
TILT = Q(1,5)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def parse(v):
    require(type(v) in (int,str),f"Nonrational encoding {v!r}")
    return Q(v)


def sign(bit):
    return (-1)**bit


def alice_records(order,x):
    return (0,x[0]) if order==0 else (x[1],0)


def alice_channel(ideal):
    return (A*(1-FLIP) if ideal==0 else A*FLIP,
            A*(1-FLIP) if ideal==1 else A*FLIP, 1-A)


def endpoint_channel(ideal, retention):
    acc = (1-retention)*DARK/2
    return (acc+retention*(ideal==0),acc+retention*(ideal==1),(1-retention)*(1-DARK))


def born_row(x):
    """Predict noiseless binary outcomes from the two ordered trajectories."""
    result = defaultdict(Q)
    if x[:2]==(0,0):
        contrast = sign(x[2])*V*2*TILT/(1+TILT*TILT)
        for b,d in product(BITS,repeat=2):
            result[0,0,b,d] = (1+sign(b ^ d)*contrast)/4
    else:
        z = (1-TILT*TILT)/(1+TILT*TILT)
        for j,b,d in product(BITS,repeat=3):
            result[(*alice_records(j,x),b,d)] += (1+sign(b ^ j)*z)/8
    return result


def report_row(p, retention):
    out = dict.fromkeys(OUTPUTS,Q(0))
    for (g1,g2,g3,g4),w in p.items():
        channels = (alice_channel(g1),alice_channel(g2),endpoint_channel(g3,B),
                    endpoint_channel(g4,retention))
        for o in OUTPUTS:
            a,b,c,d = o
            out[o] += w*channels[0][a]*channels[1][b]*channels[2][c]*channels[3][d]
    return out


def raw(retention):
    p = {(x,o):v for x in STARTS for o,v in report_row(born_row(x),retention).items()}
    for x in STARTS:
        row = [p[x,o] for o in OUTPUTS]
        require(min(row)>=0 and sum(row)==1,f"Normalize raw target {x}")
        reported_charlie = sum(p[x,o] for o in OUTPUTS if o[3] in BITS)
        require(reported_charlie==retention+(1-retention)*DARK,"Observed Charlie flag")
    return p


def observations(o,case):
    selected = DROP[case] if case=="drop-all" or o[3]==ABORT else ()
    return tuple(UNAVAILABLE if i in selected else r for i,r in enumerate(o))


def fiber_map(case):
    by_observed = defaultdict(list)
    for o in OUTPUTS:
        by_observed[observations(o,case)].append(o)
    return dict(by_observed)


def project(p,groups):
    return {(x,v):sum(p[x,o] for o in cell) for x in STARTS for v,cell in groups.items()}


def complement(v):
    return 1-v if v in BITS else v


def swap_x(x):
    return (x[1],x[0],x[2],x[3])


def swap_o(o):
    return (o[1],o[0],complement(o[2]),complement(o[3]))


def reference_cuts(x,j):
    x1,x2,y,z = x
    cuts = [((x1,x2,0,z),(0,1,3)),((0,0,y,0),(2,)),((x1,x2,y,0),(0,1,2))]
    if j==0:
        cuts.append(((x1,0,y,z),(0,2)))
    else:
        cuts.append(((0,x2,y,z),(1,2)))
    return cuts


def dense_marginal(p,x,axes):
    q = defaultdict(Q)
    for o in OUTPUTS:
        q[tuple(o[i] for i in axes)] += p[x,o]
    return dict(q)


def check_branches(branches,masses):
    require(sum(masses)==1,"Full branch weights")
    for j,(p,weight) in enumerate(zip(branches,masses,strict=True)):
        require(set(p)==set(product(STARTS,OUTPUTS)) and min(p.values())>=0,"Full ternary branch cells")
        for x in STARTS:
            require(sum(p[x,o] for o in OUTPUTS)==weight,("Branch normalization",j,x))
            for ref,axes in reference_cuts(x,j):
                require(dense_marginal(p,x,axes)==dense_marginal(p,ref,axes),("Full causal cut",j,x,ref,axes))


def sum_branches(branches):
    return {(x,o):sum(p[x,o] for p in branches) for x,o in product(STARTS,OUTPUTS)}


def c_zero():
    z = (1-TILT*TILT)/(1+TILT*TILT)
    boards = []
    for j in BITS:
        p = {}
        for x in STARTS:
            before = {(*alice_records(j,x),b,d):(1+sign(b ^ j)*z)/8 for b,d in product(BITS,repeat=2)}
            p.update({(x,o):v for o,v in report_row(before,Q(0)).items()})
        boards.append(p)
    check_branches(boards,[Q(1,2),Q(1,2)])
    require(sum_branches(boards)==raw(Q(0)),"Exact zero-rate full target")
    return boards


def missing_all_witness(retention):
    full = raw(retention)
    p = dict.fromkeys(product(STARTS,OUTPUTS),Q(0))
    for (x,o),v in full.items():
        p[x,(ABORT,ABORT,o[2],o[3])] += v
    branches = [p,dict.fromkeys(p,Q(0))]
    check_branches(branches,[Q(1),Q(0)])
    require(project(sum_branches(branches),fiber_map("drop-all"))==project(full,fiber_map("drop-all")),
            "Drop all direct control")
    return branches


def word(v):
    return "".join(map(str,v))


def row(terms,rhs=0,eq=True):
    coefficients = defaultdict(Q)
    for j,value in terms:
        coefficients[j] += value
    k = tuple(sorted((j,v) for j,v in coefficients.items() if v))
    if eq and k and k[0][1]<0:
        return tuple((j,-v) for j,v in k),-rhs
    return k,rhs


def sparse(entries,n):
    vals = {}
    for j,v in entries:
        require(type(j) is int and 0<=j<n and j not in vals,("Sparse index",j,n))
        vals[j] = parse(v)
    return vals


def parse_rows(values,n):
    return [(sparse(r["coeff"],n),parse(r["rhs"])) for r in values]


def matrix_semantics(matrix,groups,c0,c1):
    names = matrix["variables"]
    n = matrix["n"]
    index = {nm:i for i,nm in enumerate(names)}
    objective = index["true-charlie-retention"]
    masses = [index[f"mass:{j}"] for j in ORDERS]
    canon_names = {"true-charlie-retention",*(f"mass:{j}" for j in ORDERS)}
    canon_names.update(f"full:{j}:{word(x)}:{word(o)}" for j,x,o in product(ORDERS,STARTS,OUTPUTS))
    require(n==1299==len(names)==len(index) and set(names)==canon_names,"Full model vocabulary")
    require(sparse(matrix["objective"],n)=={objective:Q(1)},"True C objective")

    def label(j,x,o):
        return index[f"full:{ORDERS[j]}:{word(x)}:{word(o)}"]

    expected = [row(((i,1) for i in masses),1)]
    for j,x in product(BITS,STARTS):
        expected.append(row([(label(j,x,o),1) for o in OUTPUTS]+[(masses[j],-1)]))
        for ref,axes in reference_cuts(x,j):
            if x==ref:
                continue
            partition = defaultdict(list)
            for o in OUTPUTS:
                partition[tuple(o[axis] for axis in axes)].append(o)
            for piece in partition.values():
                expected.append(row([(label(j,x,o),1) for o in piece]+[(label(j,ref,o),-1) for o in piece]))
    for x,v in product(STARTS,groups):
        at0,at1 = c0[x,v],c1[x,v]
        terms = [(label(j,x,o),1) for j,o in product(BITS,groups[v])]
        expected.append(row([*terms,(objective,at0-at1)],at0))
    equalities = parse_rows(matrix["equalities"],n)
    inequalities = parse_rows(matrix["inequalities"],n)
    require(len(equalities)==341+len(STARTS)*len(groups),"Equality count")
    require(Counter(row(a.items(),rhs) for a,rhs in equalities)==Counter(expected),"Full matrix semantic rows")
    require(inequalities==[({objective:Q(1)},Q(1))],"Only Charlie cap")
    return n,objective,masses,label,equalities,inequalities


def replay_primal(values,spec):
    n,obj,masses,label,eq,ub = spec
    require(all(v>=0 for v in values.values()),"Primal nonnegativity")
    for equations,rows in ((True,eq),(False,ub)):
        for i,(coeff,d) in enumerate(rows):
            lhs = sum(a*values.get(k,0) for k,a in coeff.items())
            require(lhs==d if equations else lhs<=d,("Primal row",equations,i))
    branch = [{(x,o):values.get(label(j,x,o),0) for x,o in product(STARTS,OUTPUTS)} for j in BITS]
    branch_masses = [values.get(i,0) for i in masses]
    check_branches(branch,branch_masses)
    return branch


def dual_bound(cert,spec):
    n,obj,_,_,eq,ub = spec
    reduced = [Q(0)]*n
    reduced[obj] = -1
    value = Q(0)
    for kind,rows in (("eq",eq),("ub",ub)):
        y = sparse(cert["dual_"+kind],len(rows))
        require(kind=="eq" or all(v>=0 for v in y.values()),"Dual cap orientation")
        for j,w in y.items():
            coeff,rhs = rows[j]
            value += w*rhs
            for k,v in coeff.items():
                reduced[k] += w*v
    require(min(reduced)>=0,"Exact dual column signs")
    return value


def own_vector(branches,mass,spec,retention):
    n,obj,masses,label,*_ = spec
    result = {obj:retention,**{i:v for i,v in zip(masses,mass,strict=True)}}
    for j in BITS:
        result.update({label(j,x,o):v for (x,o),v in branches[j].items() if v})
    return result
