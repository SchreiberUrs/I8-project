"""Explicit cubic-regular hard Bose polynomials and determining longitudinal jets for every shape."""
from pathlib import Path
from itertools import permutations,combinations
from functools import cache
from collections import Counter
from math import prod
from hashlib import sha256
import random,json,sys
import numpy as np
R=Path(__file__).parent;P=1009
def parity(p):return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
def det(M):
    if len(M)==0:return 1
    if len(M)==1:return int(M[0][0])
    return sum((-1)**j*int(M[0][j])*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(len(M)) if M[0][j])
@cache
def action(n,h):
    ids=list(combinations(range(n),h));idx={x:i for i,x in enumerate(ids)};ps=list(permutations(range(n)));a=[];s=[]
    for c in ids:
        q=[tuple(p[i] for i in c) for p in ps]
        a.append([idx[tuple(sorted(z))] for z in q]);s.append([parity(z) for z in q])
    return ids,np.array(a),np.array(s,np.int16)
@cache
def signed(n):return np.array([parity(p) for p in permutations(range(n))],np.int16)
def flags(n,sz,seed):
    rr=random.Random(seed);out=[];m=n-3
    while len(out)<sz:
        a=[[rr.randint(-3,3) for _ in range(2)] for j in range(2)]
        if not det(a):continue
        D=[[rr.randint(-3,3) for j in range(m)] for i in range(2)]
        if any(not any(D[i][j] for i in range(2)) for j in range(m)):continue
        v=[[rr.randint(-3,3) for j in range(m)] for i in range(m)]
        if not det(v):continue
        x=[[3*a[i][0],3*a[i][1],-3*sum(a[i])]+[0]*m for i in range(2)]
        u=[[-sum(r)]*3+[3*k for k in r] for r in D]
        x+=[[0,0,-sum(r)]+r for r in v];u+=[[0]*n for r in v]
        at=[[k+l for k,l in zip(r,s)] for r,s in zip(x,u)]
        if not det([row[:2] for row in at[:2]]) or any(not any(at[i][j] for i in range(2)) for j in range(n)):continue
        out.append((x,u))
    return out
def tabs(n,H,ff,nodes):
    out={}
    for h in set(H):
        ix,map_,sg=action(n,h);short=[]
        for x,u in ff:
            # Determinants have degree at most two since only the first two rows vary.
            vv=[]
            for t in (0,1,-1):
                M=[[a+t*b for a,b in zip(A,B)] for A,B in zip(x,u)]
                vv.append(np.array([det([[M[i][c] for c in C] for i in range(h)]) for C in ix],np.int64)%P)
            b=(vv[1]-vv[2])*pow(2,-1,P)%P;c=(vv[1]+vv[2]-2*vv[0])*pow(2,-1,P)%P
            short.extend((vv[0]+b*t+c*t*t)%P for t in nodes)
        # Return compact evaluation at literal minor indices; apply orbit signs per candidate.
        out[h]=np.array(short)
    return out
def word(rr,n,H):
    # Random feasible 0/1 filling with all labels appearing at least three times.
    total=sum(H)
    while True:
        cnt=[3]*n
        for j in range(total-3*n):cnt[rr.randrange(n)]+=1
        if max(cnt)>len(H):continue
        used=[];fine=True
        for i,h in enumerate(H):
            avail=[j for j in range(n) if cnt[j]>0];forced=[j for j in avail if cnt[j]>=len(H)-i]
            if len(forced)>h or len(avail)<h:fine=False;break
            opt=[j for j in avail if j not in forced]
            pick=forced+rr.sample(opt,h-len(forced))
            for j in pick:cnt[j]-=1
            used.append(tuple(sorted(pick)))
        if fine and not any(cnt):return tuple(used)
def encode(n,W):return [(len(c),action(n,len(c))[0].index(c)) for c in W]
def evaluate(n,T,W):
    v=signed(n)
    for h,c in encode(n,W):
        _,m,s=action(n,h);v=(v*T[h][:,m[c]]*s[c])%P
    return v.sum(axis=1)%P
def insert(v,B):
    v=v.copy()%P
    for j,a in B.items():v=(v-v[j]*a)%P
    nz=np.flatnonzero(v)
    if not len(nz):return False
    j=int(nz[0]);B[j]=v*pow(int(v[j]),-1,P)%P;return True
def detmod(v):
    A=np.array(v,np.int64).copy()%P;d=1
    for j in range(len(A)):
        k=next(k for k in range(j,len(A)) if A[k,j])
        if k!=j:A[[j,k]]=A[[k,j]];d=-d
        a=int(A[j,j]);d=d*a%P;A[j]=A[j]*pow(a,-1,P)%P
        if j+1<len(A):A[j+1:]=(A[j+1:]-A[j+1:,j,None]*A[j])%P
    return d%P
def invV(k):
    V=np.array([[pow(a,i,P) for i in range(k)] for a in range(k)],np.int64);A=np.column_stack((V,np.eye(k,dtype=np.int64)))
    for j in range(k):
        i=next(i for i in range(j,k) if A[i,j]);A[[i,j]]=A[[j,i]];A[j]=A[j]*pow(int(A[j,j]),-1,P)%P
        for i in range(k):
            if i!=j:A[i]=(A[i]-A[i,j]*A[j])%P
    return A[:,k:]
def run(n,q,r):
    H=[sum(v>j for v in q) for j in range(q[0])];seed=sum(v*31**i for i,v in enumerate(q))+n
    ff=flags(n,2*r+5,seed);T=tabs(n,H,ff,[1]);rr=random.Random(seed+381);pool=[];B={};seen=set()
    for it in range(25000):
        W=word(rr,n,H)
        if W in seen:continue
        seen.add(W);z=evaluate(n,T,W)
        if insert(z,B):pool.append(W)
        if len(pool)==r:break
    assert len(pool)==r,(n,q,r,len(pool))
    degree=sum(q[:2]);nodes=list(range(degree+1));S=tabs(n,H,ff,nodes);V=invV(degree+1)
    def coeff(W):return evaluate(n,S,W).reshape(len(ff),len(nodes))@V.T%P
    mat=np.stack([coeff(W) for W in pool],axis=-1)
    Z={};selected=[];ranks=[];rows=[]
    for d in range(degree+1):
        for j in range(len(ff)):
            z=mat[j,d]
            if insert(z,Z):selected.append((j,d));rows.append(z.tolist())
        ranks.append(len(Z))
        if len(Z)==r:break
    assert len(Z)==r
    keep=sorted(set(j for j,d in selected));minor=detmod(rows)
    return dict(n=n,shape=q,dimension=r,words=pool,frames=[ff[j] for j in keep],rows=[(keep.index(j),d) for j,d in selected],minor=minor,matrix=rows,order_profiles=ranks,attempts=it+1)
def main(n):
    src=R/'B7-cubic-section-character.json';A=json.loads(src.read_bytes())['shapes'];results=[]
    for z in A:
        if z['n']!=n or not z['regular']:continue
        v=run(n,z['shape'],z['regular']);results.append(v)
        print(n,z['shape'],z['regular'],v['attempts'],'jet',len(v['order_profiles'])-1,flush=True)
    p=R/f'B7-all-longitude-flags-{n}.json';p.write_text(json.dumps(dict(prime=P,cases=results,inputs={z.name:sha256(z.read_bytes()).hexdigest() for z in (Path(__file__),src)}),separators=(',',':'))+'\n')
    print('DONE',n,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    for s in sys.argv[1:]:main(int(s))
