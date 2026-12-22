"""Checks for the CJS form-gauge-adapted BFV symbol and all screened placements.

The KT invariance and finite-jet induction are proved in the accompanying note.
This is finite-dimensional exterior algebra, actual upper sources and arithmetic.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,combinations_with_replacement
from math import comb
from pathlib import Path
from random import Random
import json
from A0012_onepoint_contact import chart,screen,slot_n,form,states,moved,vp,G

WORK=Path(__file__).resolve().parent
DIM=10
MASK=(1<<DIM)-1

@cache
def signs(a,b):
    if a&b:return 0
    hits=0
    while a:
        bit=a&-a
        hits+=(b&(bit-1)).bit_count()
        a^=bit
    return (-1)**hits


def wedge(a,b):
    z=Counter()
    for i,x in a.items():
        for j,y in b.items():
            s=signs(i,j)
            if s:z[i|j]+=s*x*y
    return {i:x for i,x in z.items() if x}


def ext(*args):
    r={0:1}
    for a in args:r=wedge(r,a)
    return r


def integral(*args):
    return ext(*args).get(MASK,0)


def iota(v,a):
    z=Counter()
    for m,x in a.items():
        for i,y in enumerate(v):
            bit=1<<i
            if m&bit:z[m^bit]+=x*y*(-1)**((m&(bit-1)).bit_count())
    return {i:x for i,x in z.items() if x}


def formtests():
    rng=Random(18045)
    bases={j:[sum(1<<i for i in inds) for inds in combinations(range(DIM),j)] for j in (2,3)}
    def randform(j):
        return {i:rng.choice((-3,-2,-1,1,2,3)) for i in rng.sample(bases[j],28)}
    def covector(coords):
        return {1<<i:x for i,x in enumerate(coords) if x}
    n=48
    nonzero=Counter()
    for _ in range(n):
        a,b,A,constant=[randform(3) for _ in range(4)]
        p,q=[[rng.randint(-4,4) for i in range(DIM)] for _ in range(2)]
        k=[-i-j for i,j in zip(p,q)]
        v=[rng.randint(-3,3) for i in range(DIM)]
        da=wedge(covector(p),a);db=wedge(covector(q),b);F=wedge(covector(k),A)
        assert not wedge(covector(k),F)
        # E[a]=int a*(Pi-2 gamma A F); coefficient of 2 gamma.
        direct=integral(b,a,F)-integral(a,b,F)+integral(b,A,da)-integral(a,A,db)
        target=-3*integral(a,b,F)
        assert direct==target
        nonzero['electric-bracket']+=bool(target)
        # Lie diffeo minus Gauss[i_v A] gives (i_v F)*(Pi-2 gamma A F).
        # A single Fourier-mode F has F^2=0. Use two independent closed
        # modes to test this pointwise ten-dimensional exterior identity.
        flux=Counter(F)
        flux.update(da)
        first=integral(iota(v,A),flux,flux)
        assert first==-2*integral(iota(v,flux),A,flux)
        nonzero['covariant-shift']+=bool(first)
        # A -> A + alpha, Pi -> Pi + 2 gamma alpha dA is a symplectic shear.
        negp=covector([-i for i in p])
        shear=integral(a,constant,wedge(negp,b))
        assert shear==integral(b,constant,da)
        nonzero['shear']+=bool(shear)
        lam=randform(2);exact=wedge(covector(p),lam)
        assert not wedge(covector(p),exact)
    assert min(nonzero.values())>n//2
    return dict(fixtures=n,nondegenerate_tests=nonzero,
                Gauss='G[lambda]=int d(lambda) Pi - gamma lambda F F',
                electric_bracket='-6 gamma int a b F')


def screened():
    H,V,P=chart()
    fs,weights=vp.load_public()
    counts=Counter()
    for j,w in enumerate(weights):
        if not w:continue
        for i in range(8):
            n=slot_n(H[i],H[i],H[i])
            ph,gh=screen(P[i],n,form(H[i],tuple(fs[j][2][i])+(0,)))
            assert set(gh)=={'susy'} and not any(ph.values())
            counts['neutral_form_to_susy']+=1
    traces=[]
    for o in range(2):
        for t in range(4):
            for i,st in states(H,o,t)[1].items():
                n=slot_n(H[i],H[i],H[i])
                _,(tag,pol)=moved(st,H[i],n,V[i],Q(1))
                if tag=='C':
                    ph,gh=screen(P[i],n,(0,({},pol)))
                    assert set(gh)=={'susy'} and not any(ph.values())
                    counts['charged_form_to_susy']+=1
                else:
                    assert tag=='psi'
                    ph,gh=screen(P[i],n,(1,pol))
                    assert set(gh)=={'diff','form'} and any(ph.values())
                    counts['charged_spinor_to_diff_or_form']+=1
                    rows=[{k:v for (j,k),v in pol.items() if j==a} for a in range(11)]
                    trace=G['spinadd'](*[(1,G['gamma'](a,rows[a])) for a in range(10)])
                    assert not G['spinadd']((1,trace),(1,G['gamma'](10,rows[10])))
                    traces.append([o,t,len(trace),str(G['bil']({0:1},trace))])
    assert [counts[k] for k in ['neutral_form_to_susy','charged_form_to_susy','charged_spinor_to_diff_or_form']]==[1848,8,8]
    assert all(x[-1]=='0' for x in traces)
    old=json.loads((WORK/'A0012-upper-payload-231.json').read_bytes())
    split=json.loads((WORK/'A0018-source-split.json').read_bytes())
    curr={tuple(k.split(',')):v for k,v in old['counts_by_current'].items()}
    rigid={int(k):v for k,v in split['rigid_placements_by_required_bare_neutral_C'].items()}
    census={
        'rigid':rigid,
        'neutral compensators':{k-1:k*v for k,v in rigid.items() if k},
        'charged boson compensator':{8-int(k):v for (s,k),v in curr.items() if s=='S'},
        'charged spin compensator vars':Counter()
    }
    for (s,k),v in curr.items():
        if s in ('C','H'):census['charged spin compensator vars'][8-int(k)]+=v
    cap={'rigid':0,'neutral compensators':0,'charged boson compensator':0,'charged spin compensator vars':3}
    assert {k:sum(v.values()) for k,v in census.items()}==old['local_read_placements']
    assert [min(v) for v in census.values()]==[3,2,7,4]
    assert all(min(v)>cap[k] for k,v in census.items())
    return dict(compensator_wave_tests=counts,spatial_spin_trace_on_rigid_ghost=traces,
                bare_neutral_minimum={k:min(v) for k,v in census.items()},
                canonical_neutral_field_ceiling=cap,
                screened_source_placements={k:sum(v.values()) for k,v in census.items()})


def ghosts():
    admissible=[(r,s) for r in range(4) for s in range(r,4-r) if r or s<=1]
    assert admissible==[(0,0),(0,1),(1,1),(1,2)]
    # Every canonical contraction has total doubled weight 6. The charge has
    # doubled weight <=6, so a triple leaves -6 including the external ghosts.
    ghost={'D':-6,'A':-6,'S':-3,'L':0}
    rem={a+b:(-6-ghost[a]-ghost[b]) for a,b in combinations_with_replacement(ghost,2)}
    assert rem['DD']==6 and rem['DS']==3 and rem['SS']==0
    even=350+2*(32+10)
    odd=320+2*(11+45+1)
    assert even==odd==434
    dense=sum(comb(odd,j)*comb(even+3-j-1,3-j) for j in range(4))
    return dict(endpoint_ghost_momentum_degrees=admissible,remaining_doubled_weights=rem,
                gauss_vertex_physical_degree=2,linear_reducibility_vertices_total_degree=2,
                symmetric_frame_even_phase_directions=even,odd_phase_directions=odd,
                dense_third_jet_entries_at_one_point_before_spatial_derivatives=dense)


if __name__=='__main__':
    print(json.dumps(dict(form=formtests(),ghost=ghosts(),screened=screened()),indent=2))
