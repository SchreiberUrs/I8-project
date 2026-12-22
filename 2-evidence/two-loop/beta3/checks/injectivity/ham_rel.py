# Independent check: relative CE (co)homology of formal Hamiltonians in two variables
# modulo constants, relative to sl2 (= quadratics), at fixed total input grade w.
# Letters x^a y^b with n=a+b>=1, n!=2, grade n-2.  Homology on sl2-coinvariant chains
# (dual to invariant cochains).  Ranks computed modulo two large primes; each modular rank
# is a lower bound for the rational rank, so homology dimensions printed are UPPER bounds;
# Euler characteristic (exact) is printed for consistency.
import sys, itertools
from collections import defaultdict
P1, P2 = 2147483647, 2305843009213693951

def letters(maxn):
    L=[]
    for n in range(1,maxn+1):
        if n==2: continue
        for a in range(n+1):
            L.append((a,n-a))
    return L

def chains(L, j, w, h):
    # sorted index tuples (letters sorted by grade) of length j, sum grade w, sum (a-b) h
    g=[a+b-2 for a,b in L]; t=[a-b for a,b in L]
    out=[]
    def rec(start, k, sg, st, cur):
        if k==0:
            if sg==w and st==h: out.append(tuple(cur))
            return
        for i in range(start,len(L)):
            if sg + g[i]*k > w: break
            cur.append(i); rec(i+1,k-1,sg+g[i],st+t[i],cur); cur.pop()
    rec(0,j,0,0,[])
    return out

def sort_sign(seq):
    seq=list(seq); s=1
    # bubble sort sign; return None if repeated
    if len(set(seq))<len(seq): return None, None
    for i in range(len(seq)):
        for k in range(len(seq)-1-i):
            if seq[k]>seq[k+1]:
                seq[k],seq[k+1]=seq[k+1],seq[k]; s=-s
    return s, tuple(seq)

def rank_mod(rows, p):
    # rows: list of dict col->val ; gaussian elimination mod p
    piv={}
    r=0
    for row in rows:
        v={c:x%p for c,x in row.items() if x%p}
        while v:
            c=min(v)
            if c in piv:
                pr=piv[c]; f=v[c]
                for cc,xx in pr.items():
                    v[cc]=(v.get(cc,0)-f*xx)%p
                    if v[cc]==0: del v[cc]
            else:
                inv=pow(v[c],p-2,p)
                v={cc:(xx*inv)%p for cc,xx in v.items()}
                piv[c]=v; r+=1; break
    return r

def run(w):
    maxn=w+4
    L=letters(maxn); index={l:i for i,l in enumerate(L)}
    g=[a+b-2 for a,b in L]
    # restrict letters to grade <= w+2 (at most two grade -1 letters)
    def bracket(i,k):
        a,b=L[i]; c,d=L[k]
        coef=a*d-b*c
        e,f=a+c-1,b+d-1
        if coef==0 or e<0 or f<0: return None
        if e+f in (0,2): return None   # constants / quadratics dropped (relative, mod constants)
        if (e,f) not in index: return None
        return coef, index[(e,f)]
    def lower(i):  # ad(y^2/2): x^a y^b -> -a x^(a-1) y^(b+1)
        a,b=L[i]
        if a==0: return None
        return -a, index[(a-1,b+1)]
    jmax=w+5
    C0={}; C2={}
    for j in range(0,jmax+1):
        C0[j]=chains(L,j,w,0); C2[j]=chains(L,j,w,2)
    pos={j:{c:n for n,c in enumerate(C0[j])} for j in C0}
    def boundary(ch):
        res=defaultdict(int)
        n=len(ch)
        for i in range(n):
            for k in range(i+1,n):
                br=bracket(ch[i],ch[k])
                if br is None: continue
                coef,z=br
                rest=[ch[m] for m in range(n) if m!=i and m!=k]
                s,srt=sort_sign([z]+rest)
                if s is None: continue
                res[srt]+=((-1)**(i+k))*coef*s
        return res
    def Fact(ch):
        res=defaultdict(int)
        for m in range(len(ch)):
            lw=lower(ch[m])
            if lw is None: continue
            coef,z=lw
            new=list(ch); new[m]=z
            s,srt=sort_sign(new)
            if s is None: continue
            res[srt]+=coef*s
        return res
    out=[]
    for p in (P1,P2):
        rF={}; rB={}
        for j in range(jmax+1):
            Frows=[{pos[j][c]:v for c,v in Fact(ch).items() if v} for ch in C2[j]]
            rF[j]=rank_mod(Frows,p)
        for j in range(1,jmax+1):
            rows=[{pos[j-1][c]:v for c,v in boundary(ch).items() if v} for ch in C0[j]]
            Frows=[{pos[j-1][c]:v for c,v in Fact(ch).items() if v} for ch in C2[j-1]]
            rB[j]=rank_mod(Frows+rows,p)-rF[j-1]
        rB[0]=0; rB[jmax+1]=0
        dimQ={j:len(C0[j])-rF[j] for j in range(jmax+1)}
        H={j:dimQ[j]-rB[j]-rB[j+1] for j in range(jmax+1)}
        out.append((dimQ,rB,H))
    dimQ,rB,H=out[0]
    chi=sum((-1)**j*dimQ[j] for j in dimQ)
    print(f"w={w}: coinvariant dims", {j:d for j,d in dimQ.items() if d})
    print(f"   outgoing ranks (j->j-1)", {j:r for j,r in rB.items() if r})
    print(f"   homology upper bounds p1", {j:h for j,h in H.items() if h}, " p2", {j:h for j,h in out[1][2].items() if h}, " Euler", chi)

for w in [int(a) for a in sys.argv[1:]]:
    run(w)
