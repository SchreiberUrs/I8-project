"""Four-plane cubic--nine first-jet attachment on the cubic trace, including scalar derivative and chart transport."""
from B9_upper_firstjet import Jet,U,E,vec,add,sub,pair,F,mat,vol
from B9_four_scalar_jet import scalar
from B9_trace_mixed import geometry,hard
from B9_mixed_jet import W,sha256,json,evaluate
from pathlib import Path
from itertools import combinations
from fractions import Fraction as Q
from time import monotonic
from functools import cache
Z=(0,)*5;e=(0,0,0,0,1);u5=[v+(0,) for v in U]+[e]
def det5(a):
    return mat(a).det()
def wd(X,Y):return pair(X[0],Y[0]),pair(X[1],Y[0])+pair(X[0],Y[1])
def mult(t,X):return vec(X[0],t[0]),add(vec(X[0],t[1]),X[1],t[0])
def minus(X,Y):return sub(X[0],Y[0]),sub(X[1],Y[1])
def bracket(h1,u,h2,v):
    k,a,b=u;l,d,g=v
    H=(h1,(h2)) # separate h on the two legs
    if k=='C' and l=='C':
        rows=[h1,(a,b),h2,(d,g)];v0=[];v1=[]
        for z in u5:
            v0.append(det5([t[0] for t in rows]+[z]))
            v1.append(sum(det5([s[int(i==j)] for j,s in enumerate(rows)]+[z]) for i in range(4) if any(rows[i][1])))
        return 'X',tuple(v0),tuple(v1)
    if k=='C':h1,h2=h2,h1;a,b,d,g=d,g,a,b
    x=minus(mult(wd((a,b),h2),(d,g)),mult(wd((a,b),(d,g)),h2))
    # relative sign to CC is fixed by the odd derivation for q X=-i_X b and q C=vol(b,C,-).
    return 'C',vec(x[0],-1),vec(x[1],-1)
def legs(h,c,the,odd,base=False,choice=0):
    a,r,b,s=the
    out=[('C',e,Z) for _ in range(len(h))];out[a]=('C',u5[r],Z);out[b]=('C',u5[s],Z)
    z=h[odd];nz=[j for j,x in enumerate(z) if x]
    p=nz[choice%len(nz)];n=vec(u5[p],Q(1,z[p]))
    if base:
        # A nonzero horizontal odd tester at any leg.
        j=next(j for j in range(4) if j!=p and (j==choice or choice not in range(4) or choice==p)) if choice==p or choice not in range(4) else choice
        x=sub(u5[j],n,z[j])
        out[odd]=('X',x,Z)
    else:out[odd]=('X',e,vec(n,-c[odd]))
    return out
def source(h,c,the,choice=0):
    waves=[];den=[]
    for i in range(len(h)):
        if i in (the[0],the[2]):continue
        s=legs(h,c,the,i,True,choice);pol=[list(t[1]) for t in s]
        from math import lcm
        d=lcm(*[Q(x).denominator for x in pol[i]]);pol[i]=[int(d*Q(x)) for x in pol[i]]
        waves.append(([v+(0,) for v in h],list(map(tuple,pol)),i));den.append(d)
    return [Q(x,d) for x,d in zip(evaluate(waves),den)]
def pairs(h,c,the,choice=0):
    n=len(h);odd=[i for i in range(n) if i not in (the[0],the[2])]
    dat=[[legs(h,c,the,i,x,choice) for i in odd] for x in (True,False)]
    out=[[[F(0),F(0)] for i in odd] for x in dat]
    H=[(a+(0,),vec(e,b)) for a,b in zip(h,c)]
    for a,b in combinations(range(n),2):
        rest=[i for i in range(n) if i not in (a,b)]
        hc=(add(h[a],h[b]),)+tuple(h[i] for i in rest)
        cc=(c[a]+c[b],)+tuple(c[i] for i in rest)
        t,grad=scalar(hc,cc)
        J=Jet(hc,cc,t,grad)
        for ii,choices in enumerate(dat):
            for jj,body in enumerate(choices):
                merge=bracket(H[a],body[a],H[b],body[b])
                if not (any(merge[1]) or any(merge[2])):continue
                v,d=J.evaluate([merge]+[body[i] for i in rest])
                out[ii][jj][0]+=v;out[ii][jj][1]+=d
    return out
def main():
    f0=W/'B9-trace-mixed.json';mixed=json.loads(f0.read_bytes());rows=[];clock=monotonic()
    for data in mixed['tables']:
        seed=data['seed'];h=geometry(seed);theta=hard(h);c=data['transverse_labels'][0]
        src=source(h,c,theta)
        vals=pairs(h,c,theta)
        base=[v for v,d in vals[0]]
        mults=[F(q)/v for q,v in zip(src,base) if v]
        print('seed',seed,'base',list(map(str,base)),'source',list(map(str,src)),'ratios',list(map(str,mults)),flush=True)
        assert len(set(mults))==1 and all(F(q)==mults[0]*v for q,v in zip(src,base))
        size=mults[0];first=sum(d for v,d in vals[1]);assert not any(v for v,d in vals[1])
        expected=F(Q(data['raw_trace'][0]))
        print('linear',str(first),'scaled',str(first*size),'source',str(expected),'diff',str(expected-first*size),round(monotonic()-clock,1),flush=True)
        rr=dict(seed=seed,base=list(map(str,base)),physical_base=list(map(str,src)),normalization=str(size),trace=str(first*size),
                physical_trace=str(expected),residual=str(expected-first*size))
        rows.append(rr)
    f=W/'B9-trace-upper.json';f.write_text(json.dumps(dict(rows=rows,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
          (Path(__file__),f0,W/'B9_upper_firstjet.py',W/'B9_four_scalar_jet.py')}),separators=(',',':'))+'\n')
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
