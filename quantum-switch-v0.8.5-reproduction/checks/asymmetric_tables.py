"""The rational raw table and projection for the asymmetric design."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product

RULES={"full":(), "drop-a1-miss":(0,), "drop-a2-miss":(1,), "drop-both-miss":(0,1)}
BITS=(0,1)
TRITS=(0,1,2)
SETTINGS=tuple(product(BITS,BITS,BITS,(0,)))
OUTPUTS=tuple(product(TRITS,repeat=4))
B=F(19,20)
FLIP=F(1,100)
DARK=F(1,1000)
VIS=F(49,50)
V=F(3,11)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def born():
    p=defaultdict(F)
    X,Z=F(33,65),F(56,65)
    for s in SETTINGS:
        x1,x2,y,_=s
        if x1==x2==0:
            for b,c in product(BITS,repeat=2):
                p[s,(0,0,b,c)]=(1+(-1)**(b+c+y)*X*VIS)/4
        else:
            for j,b,c in product(BITS,repeat=3):
                a=(0,x1) if j==0 else (x2,0)
                p[s,(*a,b,c)] += (1+(-1)**(b+j)*Z)/8
    assert all(sum(value for (s,_),value in p.items() if s==x)==1 for x in SETTINGS)
    return p


def channels(o,retentions,C,flips=(FLIP,FLIP)):
    a1,a2,b,c=o
    a,bias=retentions
    f1,f2=flips
    return (((2,1-a),(a1,a*(1-f1)),(1-a1,a*f1)),
            ((2,1-bias),(a2,bias*(1-f2)),(1-a2,bias*f2)),
            ((2,(1-B)*(1-DARK)),(b,B+(1-B)*DARK/2),(1-b,(1-B)*DARK/2)),
            ((2,(1-C)*(1-DARK)),(c,C+(1-C)*DARK/2),(1-c,(1-C)*DARK/2)))


def raw(retentions,C,flips=(FLIP,FLIP)):
    r=defaultdict(F)
    for (s,o),value in born().items():
        for (a,p),(b,q),(c,w),(d,t) in product(*channels(o,retentions,C,flips)):
            r[s,(a,b,c,d)] += value*p*q*w*t
    tab={(s,o):r[s,o] for s,o in product(SETTINGS,OUTPUTS)}
    assert all(sum(tab[s,o] for o in OUTPUTS)==1 for s in SETTINGS)
    return tab


def key(x):
    return "".join(map(str,x))


def project(p,rule):
    out=defaultdict(F)
    for (s,o),mass in p.items():
        selected=RULES[rule] if o[3]==2 else ()
        shown=tuple(3 if i in selected else value for i,value in enumerate(o))
        out[key(s),key(shown)]+=mass
    return out
