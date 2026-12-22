"""Assemble the physical scalar-normal detector in explicit coordinate rows.
The Cech connecting map consumes one symmetric column spin, one extra spin,
and inserts a transverse vector on the flavour of the consumed extra slot.
"""
from A0006_edge_matrix import *
from pathlib import Path
from math import gcd,lcm
def canonical(q):
    ds=lcm(*(s.denominator for s in q));v=[int(s*ds) for s in q];g=gcd(*v)
    if not g:return v
    if next(k for k in v if k)<0:g=-g
    return [s//g for s in v]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def inverse(A):
    n=len(A);L=[list(map(Q,r))+[Q(i==j) for j in range(n)] for i,r in enumerate(A)]
    for i in range(n):
        t=next(t for t in range(i,n) if L[t][i]);L[t],L[i]=L[i],L[t]
        q=L[i][i];L[i]=[x/q for x in L[i]]
        for j in range(n):
            if j!=i:
                q=L[j][i];L[j]=[x-q*y for x,y in zip(L[j],L[i])]
    return [r[n:] for r in L]
def output(row,col):
    spin,V=row;pair,(L,P,M,hidden)=col;val=0
    @cache
    def tensor(s,v):
        w=tuple(v[j] for j in P);words=(w[:L[0]],w[L[0]:]);out=0
        for h in (range(1,8) if hidden else (0,)):
            a,b=words
            if h:a=a+(h,);b=(h,)+b
            (i,j),(k,l)=M;out+=bil(s[i],s[j],a)*bil(s[k],s[l],b)
        return out
    for h0,h1 in (spin,spin[::-1]):
        sign=1 if h0==spin[0] else -1
        for vv in set(permutations(V)):
            labs,v=zip(*vv)
            for r in (0,1):
                ex=(labs[4],0) if r==0 else (0,labs[4])
                weight=sign*(-1)**r*label(ex+labs[:4],pair)
                if not weight:continue
                res=0
                for beta in range(8):
                    alpha,c=gamma(v[4],beta)
                    b=(beta,h1) if r==0 else (h1,beta)
                    res+=c*(tensor((h0,alpha)+b,v[:4])+tensor((alpha,h0)+b,v[:4]))
                val+=weight*res
    return val
def main():
    data=json.loads(Path(__file__).with_name('A0006-edge-matrix.json').read_bytes())
    B=data['edge_matrix'];inv=inverse(B);inc=data['incoming_transpose'];rng=Random(331)
    seen=[];cart=[]
    for _ in range(1000):
        v=[rng.randrange(1,8) for i in range(5)]
        if _%2==0:v[1]=v[0];v[3]=v[2];rng.shuffle(v)
        u=rng.randrange(8);w=u
        for z in v:w^=z
        if w==u:continue
        row=(tuple(sorted((u,w))),tuple(sorted(zip((0,1,1,2,3),v))))
        z=[output(row,c) for c in data['edge_columns']]
        if not any(z):continue
        read=canonical([dot(z,q) for q in zip(*inv)])
        assert all(dot(read,c)==0 for c in inc),('complex',read,inc)
        if seen:assert read==seen[0]
        seen.append(read);cart.append(row)
        if len(seen)==4:break
    assert seen and len(inc)==5,(seen,len(inc))
    outgoing=seen[0];killing=[canonical(list(map(Q,v))) for v in data['killing_rows']]
    target=next(q for q in killing if rank([outgoing,q])==2)
    assert rank(inc)==5 and rank([outgoing])==1 and rank([target,outgoing])==2
    cycle=next(list(map(Q,q)) for q in null([outgoing]) if dot(list(map(Q,q)),target))
    scale=dot(cycle,target)
    print(json.dumps(dict(probes=data['probes'],rank_in=5,rank_out=1,outgoing=outgoing,
        outgoing_cartesian=cart,detector=target,nonzero_scalar_reads=sum(bool(n) for n in target),
        test_closed_edge=list(map(str,cycle)),test_read=str(scale),
        spin_order='0,1,2,3,4,5,6,7; one double occupied spin and seven singletons',
        b4_coefficient_reads=8*sum(bool(n) for n in target)),indent=2))
if __name__=='__main__':controls();main()

