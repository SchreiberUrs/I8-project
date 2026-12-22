"""Direct local heat-polynomial recursion for mixed CJS sources and repeated free poles."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
INPUTS={"loop/two-loop-B/work/B14-susy-source.json":"f608a0d0588ddb53cf6ab58c4e4f553c395fe27e51a20b8ce108c4a8aead5318"}


def gaussian(n):
    return Q(factorial(n),4**(n//2)*factorial(n//2)) if n%2==0 else Q(0)


def reduce_monomial(x,y,z):
    # x is parallel tangent, y is one perpendicular tangent, z^2 is squared
    # radius in the auxiliary 2-plane. The tested lower-left odd block was divided.
    assert z%2==0
    return gaussian(x)*gaussian(y)*factorial(z//2)


def trace_gram():
    # Rebuild the h/C mixed derivative vertices at two real CJS source marks.
    axes=range(11)
    triple=(0,1,2)
    maps=[defaultdict(lambda: defaultdict(int)) for _ in axes]
    for slot,index in enumerate(triple):
        for other in axes:
            four=[10,*triple]
            four[slot+1]=other
            if len(set(four))<4:
                continue
            metric=tuple(sorted((index,other)))
            for pos,d in enumerate(four):
                form=four[:pos]+four[pos+1:]
                sign=(-1)**(pos+sum(a>b for i,a in enumerate(form) for b in form[i+1:]))
                maps[d][tuple(sorted(form))][metric]+=sign
    gram=[]
    for block in maps:
        val=0
        for row in block.values():
            diagonal=[a for (i,j),a in row.items() if i==j]
            off=[a for (i,j),a in row.items() if i!=j]
            val+=sum(a*a for a in diagonal)+Q(sum(a*a for a in off),2)-Q(sum(diagonal)**2,9)
        gram.append(val/144)
    return gram


def closed(mode,start_c):
    # Exact [t^12] of exp(-t^2 P(D+ell/t)) after removing the free Gaussian.
    # Label bits have wave momenta +1 and -1 along x. The state alternates h,C.
    cur={(0,0,0,0,0):1}
    value=Q(0)
    for n in range(13):
        nxt=defaultdict(int)
        for (mask,power,x,y,z),v in cur.items():
            if power==12 and mask==3:
                value+=Q(v,factorial(n))*reduce_monomial(x,y,z)
            if power>=12:
                continue
            L=bool(mask&1)-bool(mask&2)
            if L:
                nxt[mask,power+1,x+1,y,z]-=2*L*v
                if power+2<=12:
                    nxt[mask,power+2,x,y,z]-=L*L*v
            for bit,dp in ((1,1),(2,-1)):
                if mask&bit:
                    continue
                # f D acts on C, D f creates C. Derivative stays on the form momentum.
                old_c=start_c^(mask.bit_count()%2)
                component=L if old_c else L+dp
                nxt[mask|bit,power+1,x+(mode=="parallel"),y+(mode=="perp"),z+(mode=="normal")]-=v
                if mode=="parallel" and component and power+2<=12:
                    nxt[mask|bit,power+2,x,y,z]-=component*v
        cur={k:v for k,v in nxt.items() if v}
    return value


def repeated(j):
    # Realize 1/(D_R D_L^(j+1)) by j+2 Laplacian copies. One insertion transfers
    # momentum +1. j off-diagonal nilpotent units remain in the left-pole block.
    # q^(2j+1) becomes u^j after taking the open matrix entry.
    target=10+2*j
    cur={(0,0,0):1}
    value=Q(0)
    for n in range(target+1):
        nxt=defaultdict(int)
        for (stage,degree,lp),v in cur.items():
            if stage==j+1 and degree==target:
                value+=Q(v,factorial(n))*reduce_monomial(lp,0,2*j)
            if stage and degree<target:
                nxt[stage,degree+1,lp+1]-=2*v
                if degree+2<=target:
                    nxt[stage,degree+2,lp]-=v
            if stage<j+1 and degree+2<=target:
                nxt[stage+1,degree+2,lp]+=v
        cur={k:v for k,v in nxt.items() if v}
    return value


def main():
    for path,h in INPUTS.items():
        assert sha256((ROOT/path).read_bytes()).hexdigest()==h
    gram=trace_gram()
    assert gram==[Q(1,16)]*3+[Q(1,96)]*7+[Q(25,288)]
    # Half the doubled trace cancels the auxiliary doubling. The one-loop log
    # still contributes -1/2 times the heat coefficient.
    factors={mode:-sum(closed(mode,c) for c in (False,True))/2
             for mode in ("parallel","perp","normal")}
    result=[factors["parallel"]*g+factors["perp"]*(sum(gram[:10])-g)+factors["normal"]*gram[10]
            for g in gram[:10]]
    assert result==[-Q(13,27371520)]*3+[Q(89,191600640)]*7
    print("real h/C source, heat factors",factors,"parallel, transverse",result[0],result[-1])
    terms=[repeated(j) for j in range(3)]
    assert terms==[Q(factorial(j+4),factorial(j+9)) for j in range(3)]
    sharp=Q(16,9)*(terms[0]-2*terms[1]+terms[2])
    assert sharp==Q(1,31185)
    print("mixed scalar/Dirac test",terms[0],"sharp h_nn/Dirac test",sharp,"terms",terms)


if __name__=="__main__":
    main()
