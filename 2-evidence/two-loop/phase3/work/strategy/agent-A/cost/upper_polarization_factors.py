"""Factor the exact upper dual across its four single-occurrence physical neutral frequencies."""
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import combinations,permutations,product
from math import gcd,isqrt,lcm,prod
from time import process_time
import json,sys
from price_root_profiles import COST,check_stop,read

E=((1,0),(0,1))
cube=list(product(range(2),repeat=4))
def det(A):return A[0][0]*A[1][1]-A[0][1]*A[1][0]
def inv(A):
    d=det(A);return [[Q(A[1][1],d),Q(-A[0][1],d)],[Q(-A[1][0],d),Q(A[0][0],d)]]
def mm(A,B):return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def mv(A,v):return tuple(sum(x*y for x,y in zip(row,v)) for row in A)
def tr(A):return tuple(zip(*A))
def vec(v):
    f=lcm(*(Q(z).denominator for z in v))
    u=[int(z*f) for z in v];g=gcd(*u)
    assert g
    if next(z for z in u if z)<0:g=-g
    return Q(g,f),tuple(z//g for z in u)
def form(vs):
    scale=Q(1);out=[]
    for v in vs:
        s,a=vec(v);scale*=s;out.append(a)
    return scale,tuple(out)
def single2(B):
    cols=tr(B);col=next((v for v in cols if any(v)),None)
    if col is None:return []
    i=next(k for k,v in enumerate(col) if v)
    row=tuple(Q(z,col[i]) for z in B[i]);assert all(col[a]*row[b]==B[a][b] for a in range(2) for b in range(2))
    return [(col,row)]
def sqrtq(x):
    x=Q(x)
    if x<0:return None
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a==x.numerator and b*b==x.denominator:return Q(a,b)
def factor3(data):
    A,B=[[[data.get((i,j,k),0) for k in range(2)] for j in range(2)] for i in range(2)]
    K=None
    for t in (0,1,-1,2):
        U=[[a+t*b for a,b in zip(z,v)] for z,v in zip(A,B)]
        if det(U):K=U;break
    if K is None:return [(E[i],c,r) for i,U in enumerate((A,B)) for c,r in single2(U)]
    M=mm(inv(K),B);h=M[0][0]+M[1][1];d=det(M);sq=sqrtq(h*h-4*d)
    if M[0][1]==M[1][0]==0 and M[0][0]==M[1][1]:
        c=M[0][0];return [((1-t*c,c),(K[0][j],K[1][j]),E[j]) for j in range(2)]
    if sq is not None and sq:
        lam=[(h+sq)/2,(h-sq)/2];v=[]
        for a in lam:
            row=next(r for r in ((M[0][0]-a,M[0][1]),(M[1][0],M[1][1]-a)) if any(r))
            v.append((-row[1],row[0]))
        P=tr(v);KI=mm(K,P)
        return [((1-t*a,a),(KI[0][j],KI[1][j]),inv(P)[j]) for j,a in enumerate(lam)]
    for v in (*E,(1,1)):
        P=tr((v,mv(M,v)))
        if det(P):break
    else:raise ValueError('non-scalar with no cyclic vector')
    KI=mm(K,P);Pi=inv(P)
    factors=[((1,0),(1,-1),(1,0)),((0,1),(-d,h-1),(0,1)),((1,1),(0,1),(1,1))]
    return [((x-t*y,y),mv(KI,o),mv(tr(Pi),u)) for (x,y),o,u in factors]

def val(terms,v):
    return sum(scale*prod(L[t] for L,t in zip(vecs,v)) for scale,vecs in terms)
def canonical(terms):
    bag=defaultdict(Q)
    for scale,vecs in terms:
        c,vecs=form(vecs);bag[vecs]+=scale*c
    return [(a,b) for b,a in bag.items() if a]
def cost(terms):
    n=len(terms);mix=sum(all(z) for a,v in terms for z in v)
    heights=[max(abs(l).bit_length() for l in z) for a,v in terms for z in v if all(z)]
    return n,mix,max(heights,default=1),sum(heights)
def paired(A):
    rows=list(A);N=len(rows)
    @cache
    def match(mask):
        if not mask:return ()
        bit=mask&-mask;i=bit.bit_length()-1;others=mask^bit
        best=((i,),)+match(others)
        for j in range(i+1,N):
            if not (others>>j)&1 or sum(a!=b for a,b in zip(rows[i],rows[j]))!=1:continue
            z=((i,j),)+match(others^(1<<j))
            if len(z)<len(best):best=z
        return best
    terms=[]
    for piece in match((1<<N)-1):
        a=rows[piece[0]];v=[E[x] for x in a]
        if len(piece)==1:terms.append((A[a],v));continue
        b=rows[piece[1]];j=next(i for i in range(4) if a[i]!=b[i]);v[j]=[0,0];v[j][a[j]]=A[a];v[j][b[j]]=A[b]
        terms.append((1,v))
    return canonical(terms)
def compress(A):
    edge=paired(A);best=edge;why='pair'
    for first in range(4):
        pieces=[]
        for fix in (0,1):
            opts=[]
            for rest in permutations(i for i in range(4) if i!=first):
                sub={tuple(v[i] for i in rest):s for v,s in A.items() if v[first]==fix}
                if not sub:opts.append([]);continue
                signed=[]
                for a,b,c in factor3(sub):
                    v=[None]*4;v[first]=E[fix]
                    for i,z in zip(rest,(a,b,c)):v[i]=z
                    signed.append((1,v))
                opts.append(canonical(signed))
            pieces.extend(min(opts,key=cost))
        trial=canonical(pieces)
        assert all(val(trial,v)==A.get(v,0) for v in cube)
        if cost(trial)<cost(best):best=trial;why='three frequencies'
    return edge,best,why

def main():
    sys.set_int_max_str_digits(0);tic=process_time();s=read(COST/'multi-upper-dual-7-24-uniform.json')['variants'][0]
    cohorts=defaultdict(dict);nodes={};q=read(COST/'hard-pair-candidate-upper-prices.json')['rows']
    for r in q:nodes['old',r['ic']]=r['nodes']
    for i in range(40):
        a=read(COST/f'new-center-tariff-{i}.json')['rows'];assert len({r['nodes'] for r in a})==1;nodes['new',i]=a[0]['nodes']
    for r in s['support']:
        c=r['counts'];assert all(x in (0,2) for x in c[:2])
        key=r['origin'],r['ic'],*c[:2];tag=tuple(c[2:]);assert tag not in cohorts[key]
        cohorts[key][tag]=int(r['numerator'])
    rows=[];sizes=Counter();height=Counter();hist=Counter()
    for key,A in cohorts.items():
        check_stop();e,b,why=compress(A)
        assert all(val(e,v)==val(b,v)==A.get(v,0) for v in cube)
        nn=nodes[key[:2]];sizes['original']+=len(A);sizes['edge']+=len(e);sizes['factored']+=len(b)
        for k,v in [('original_nodes',len(A)),('edge_nodes',len(e)),('factored_nodes',len(b))]:sizes[k]+=nn*v
        for name,terms in [('edge',e),('factored',b)]:
            height[name]=max(height[name],cost(terms)[2])
            for s0,vs in terms:hist[name,sum(all(z) for z in vs)]+=1
        def serialize(terms):return [[str(sc),[[str(x),str(y)] for x,y in vs]] for sc,vs in terms]
        rows.append(dict(center=key[:2],repeated=key[2:],elementary_nodes=nn,why=why,original=len(A),edge=serialize(e),factored=serialize(b)))
    assert sizes['original']==s['active'] and sizes['original_nodes']==s['nodes']
    rec=dict(denominator=s['denominator'],literal_repeated_factor=4,rows=rows,counts=sizes,largest_wave_coefficient_bits=height,
             mixture_histogram=[[a,b,n] for (a,b),n in hist.items()],cpu_s=process_time()-tic)
    check_stop();(COST/'upper-polarization-factors.json').write_text(json.dumps(rec,separators=(',',':'))+'\n','ascii')
    print('sizes',dict(sizes),'max wave coefficient bits',dict(height),'mixed slots',dict(hist),'CPU',round(rec['cpu_s'],2),flush=True)
if __name__=='__main__':main()
