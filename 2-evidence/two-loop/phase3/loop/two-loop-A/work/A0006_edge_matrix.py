"""Direct physical Bott-edge coordinates on P(span(e2,e3)).
Columns use det M, a four-label alternating tensor and the two highest
labels 0,1. The exterior section at the line has fixed eta_0,eta_1 and
two further eta's. Incoming columns are the actual d_v connecting map.
"""
from A0006_edge_probes import bil,gamma,rank,sgn,det,controls,Random,perms
from itertools import permutations,combinations,product
from collections import Counter
from functools import cache,lru_cache
from fractions import Fraction as Q
import json,sys,time

epspairs=list(combinations(range(6),2))
@cache
def label(L,pair):
    i,j=epspairs[pair];h=(L[i],L[j])
    if set(h)!={0,1}:return 0
    left=[v for k,v in enumerate(L) if k not in (i,j)]
    if len(set(left))!=4:return 0
    return sgn(h)*sgn(left)
def make_rows(n):
    rng=Random(192749);out=[]
    while len(out)<n:
        m=rng.choice([1,2,3]);a=[0]*m+[1]*(4-m)
        u=[0]*(3-m)+[1]*(m-1)+[2,3]
        vec=[rng.randrange(1,8) for i in u];s=[rng.randrange(8) for j in range(3)]
        if len(out)%4 in (1,2):
            vec[2:]=[vec[0],vec[1]];rng.shuffle(vec)
        if len(out)%4 in (2,3):
            s[2]=s[1];rng.shuffle(s)
        s.append(s[0]^s[1]^s[2]^vec[0]^vec[1]^vec[2]^vec[3])
        X=tuple(sorted(zip(a,s)));V=tuple(sorted(zip(u,vec)))
        if len(set(X))==4 and (X,V) not in out:out.append((X,V))
    return out
@cache
def entries(row,pair,incoming):
    X,V=row;ret=Counter()
    for p in perms:
        a,s=zip(*(X[j] for j in p))
        if a[:2]!=(0,1):continue
        sign=sgn(p)
        for v in set(permutations(V)):
            L,U=zip(*v)
            if not incoming:
                z=label(a[2:]+L,pair)
                if z:ret[s,U,0]+=sign*z
            else:
                for r in range(3):
                    ext=a[2:2+r]+(L[3],)+a[2+r:]
                    z=label(ext+L[:3],pair)
                    if z:ret[s,U,r]+=(-1)**r*sign*z
    return [(s,v,r,k) for (s,v,r),k in ret.items() if k]
def pairings(S):
    if not S:yield ();return
    for t in range(1,len(S)):
        for q in pairings(S[1:t]+S[t+1:]):yield ((S[0],S[t]),)+q
def specs(incoming):
    rng=Random(43009+incoming);cs=[]
    if incoming:
        cuts=[(i,j,3-i-j) for i in range(4) for j in range(4-i)]
        for L in cuts:
            for w in permutations(range(3)):
                for p in pairings(tuple(range(6))):
                    cs.append((L,w,p))
    else:
        for k in range(5):
            for w in perms:
                for p in pairings(tuple(range(4))):
                    cs.append(((k,4-k),w,p))
    jobs=[(p,c+(h,)) for c in cs for h in (0,1) for p in range(15)]
    rng.shuffle(jobs);return jobs
def evaluate_rows(rows,pair,spec,incoming):
    L,P,M,hidden=spec
    @cache
    def value(s,v,r):
        ext=v[:3] if incoming else v
        w=tuple(ext[j] for j in P);words=[];b=0
        for h in L:words.append(w[b:b+h]);b+=h
        def tensor(Y):
            total=0
            for h in (range(1,8) if hidden else (0,)):
                out=1
                for ix,((i,j),word) in enumerate(zip(M,words)):
                    if h and ix==0:word=word+(h,)
                    if h and ix==1:word=(h,)+word
                    out*=bil(Y[i],Y[j],word)
                    if not out:break
                total+=out
            return total
        if not incoming:return tensor(s)+tensor((s[1],s[0],s[2],s[3]))
        total=0
        for beta in range(8):
            alpha,phase=gamma(v[3],beta)
            extra=s[2:2+r]+(beta,)+s[2+r:]
            total+=phase*sum(tensor(a+extra) for a in permutations((s[0],s[1],alpha)))
        return total
    return [sum(k*value(s,v,r) for s,v,r,k in entries(row,pair,incoming)) for row in rows]
def pick(rows,dim,incoming,limit):
    cols=[];chosen=[]
    for n,(pair,spec) in enumerate(specs(incoming)[:limit],1):
        if n%25==1:controls()
        col=evaluate_rows(rows,pair,spec,incoming)
        if rank(cols+[col])>len(cols):
            cols.append(col);chosen.append((pair,spec))
            if len(cols)==dim:break
    return cols,chosen,n
def null(rows):
    # Exact null vectors of a list of row constraints, seven unknowns.
    A=[list(map(Q,r)) for r in rows];piv=[];i=0
    for j in range(7):
        t=next((t for t in range(i,len(A)) if A[t][j]),None)
        if t is None:continue
        A[i],A[t]=A[t],A[i];q=A[i][j];A[i]=[z/q for z in A[i]]
        for k in range(len(A)):
            if k==i:continue
            q=A[k][j];A[k]=[x-q*y for x,y in zip(A[k],A[i])]
        piv.append(j);i+=1
    out=[]
    for j in range(7):
        if j in piv:continue
        z=[Q(0)]*7;z[j]=1
        for i,k in enumerate(piv):z[k]=-A[i][j]
        out.append(list(map(str,z)))
    return out
def main():
    start=time.perf_counter_ns();rows=make_rows(85)
    cols,which,n=pick(rows,7,False,800)
    assert len(cols)==7,(len(cols),n)
    rr=[];observe=[]
    for i,r in enumerate(rows):
        z=[c[i] for c in cols]
        if rank(rr+[z])>len(rr):rr.append(z);observe.append(r)
        if len(rr)==7:break
    assert det(rr)
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 150
    inc,iw,nt=pick(observe,6,True,limit)
    print(json.dumps(dict(probes=observe,edge_columns=which,edge_matrix=rr,edge_det=det(rr),edge_trials=n,
        incoming_columns=iw,incoming_trials=nt,incoming_transpose=inc,killing_rows=null(inc),rank_in=len(inc),
        wall_ns=time.perf_counter_ns()-start),indent=2))
if __name__=='__main__':main()





