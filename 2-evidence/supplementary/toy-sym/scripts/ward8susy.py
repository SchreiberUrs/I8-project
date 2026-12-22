"""Necessary eight-point NMHV SUSY Ward relations on all-boson components.
Build the 35 SU(4)-singlet solutions delta8(Q) m_i1 m_j2 m_k3 m_l4,
then demand that calculated bosonic components lie in their image.
No Born-Infeld F8 coefficients are used to form or solve the system.
"""
from itertools import combinations,combinations_with_replacement,permutations,product
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
import json,random,time
import ward8 as w
w.D=10
w.MAP=[(3,1),(2,-1),(1,-1),(0,1),(5,1),(4,1),(7,1),(6,1),(9,1),(8,1)]
w.outer=lambda a,b:(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])+ (0,)*6
SCALARS={3:(4,1),12:(5,1),5:(6,1),10:(7,-1),9:(8,1),6:(9,1)}

def bracket(a,b):return a[0]*b[1]-a[1]*b[0]
def gsign(states):
    order=[4*i+A for A in range(4) for i,s in enumerate(states) if s>>A&1]
    return (-1)**sum(order[i]>order[j] for i in range(len(order)) for j in range(i+1,len(order)))
def pols(ls,ts,states):
    es=[]
    for i,s in enumerate(states):
        if s in SCALARS:
            axis,sgn=SCALARS[s];es.append(tuple(sgn*int(j==axis) for j in range(w.D)))
        elif s==0:
            den=bracket((1,9),ls[i]);es.append(tuple(Q(x,den) for x in w.outer((1,9),ts[i])))
        elif s==15:
            den=bracket(ts[i],(2,7));es.append(tuple(-Q(x,den) for x in w.outer(ls[i],(2,7))))
        else:raise ValueError(s)
    return es

def fourpoint_control():
    ls=[(1,0),(0,1),(1,1),(1,2)]; ts=[(-3,-4),(-5,-7),(1,1),(2,3)]
    ps=[w.outer(l,t) for l,t in zip(ls,ts)]
    count=0
    for states in product([0,15]+list(SCALARS),repeat=4):
        if not all(sum(s>>A&1 for s in states)==2 for A in range(4)):continue
        c=gsign(states)
        for A in range(4):
            i,j=[i for i,s in enumerate(states) if s>>A&1];c*=bracket(ls[i],ls[j])
        expected=16*Q(bracket(ts[2],ts[3])**2,bracket(ls[0],ls[1])**2)*c
        actual=w.Poly(list(zip(ps,pols(ls,ts,states)))).vertex(w.V4)
        assert actual==expected,(states,actual,expected)
        count+=1
    return count

@lru_cache(None)
def assignments(multiset):return list(set(permutations(multiset)))
def wardrow(ls,ts,states):
    rows=[]
    for A in range(4):
        a,b,c=[i for i,s in enumerate(states) if s>>A&1]
        vals=[]
        for j in range(4):
            ms={j:bracket(ts[4],ts[5]),4:bracket(ts[5],ts[j]),5:bracket(ts[j],ts[4])}
            vals.append(bracket(ls[a],ls[b])*ms.get(c,0)-bracket(ls[a],ls[c])*ms.get(b,0)+bracket(ls[b],ls[c])*ms.get(a,0))
        rows.append(vals)
    return [gsign(states)*sum(rows[0][a]*rows[1][b]*rows[2][c]*rows[3][d] for a,b,c,d in assignments(m)) for m in combinations_with_replacement(range(4),4)]

class Elim:
    def __init__(self):self.piv={}
    def add(self,row):
        row=list(map(Q,row))
        for p,rr in sorted(self.piv.items()):
            x=row[p]
            if x:row=[a-x*b for a,b in zip(row,rr)]
        p=next((i for i,x in enumerate(row[:-1]) if x),None)
        if p is None:
            assert row[-1]==0, 'Inconsistent sampled Ward system: investigate conventions before interpreting'
            return
        x=row[p];row=[v/x for v in row]
        for pp,rr in list(self.piv.items()):
            x=rr[p]
            if x:self.piv[pp]=[a-x*b for a,b in zip(rr,row)]
        self.piv[p]=row

def main():
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--count',type=int,default=70);ap.add_argument('--resume',action='store_true');args=ap.parse_args()
    checks=fourpoint_control();print('Four-point state normalization checks',checks,flush=True)
    seed=1;ls,ts,ps=w.fixture(seed)
    pools={m:[s for s in product(SCALARS,repeat=6-2*m) if all(sum(v>>A&1 for v in s)==3-m for A in range(4))] for m in range(4)}
    rng=random.Random(456);states=[]
    for ix in range(args.count):
        m=ix%4;st=list(rng.choice(pools[m]))+[15]*m+[0]*(2+m);rng.shuffle(st);states.append(tuple(st))
    data=[];el=Elim();start=time.time()
    if args.resume:
        old=json.loads((w.root/'results/ward8susy.json').read_text());data=old['data']
        for rec in data:el.add(list(map(Q,rec['ward']+rec['reduced_uv_rhs'])))
    for ix,st in enumerate(states[:args.count]):
        r=wardrow(ls,ts,st);ws=list(zip(ps,pols(ls,ts,st)))
        c,mix,tri=w.extract(ws)
        base=16*c[0]-4*c[2]+mix+tri
        u=12*c[0]-8*c[1]+c[2]+c[3]
        v=96*c[0]-64*c[1]+24*c[2]+c[4]
        row=r+[-u,-v,base];el.add(row)
        data.append({'states':st,'ward':list(map(str,r)),'contacts':list(map(str,c)),'mixed':str(mix),'triple_quartic':str(tri),'reduced_uv_rhs':list(map(str,[-u,-v,base]))})
        out={'fourpoint_normalization_checks':checks,'seed':seed,'data':data,'pivots':sorted(el.piv),'rref':{str(k):list(map(str,rr)) for k,rr in el.piv.items()}}
        (w.root/'results/ward8susy.json').write_text(json.dumps(out,indent=2)+'\n')
        print(ix+1,st,'rank',len(el.piv),'u,v',[(p,str(el.piv[p][-1])) for p in (35,36) if p in el.piv], 'seconds',round(time.time()-start,1),flush=True)
    print('Final rank',len(el.piv),flush=True)
if __name__=='__main__':main()


