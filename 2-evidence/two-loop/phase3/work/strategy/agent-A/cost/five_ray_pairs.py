"""Two-leg physical maps for a four-pair, one-singleton five-ray Ward witness."""
from collections import defaultdict
from functools import cache
from itertools import combinations,product
from math import comb
from time import process_time
import json
from joint_signed_ward import np,physical_blocks,leg_masks,read,COST,check_stop

@cache
def expansion(mask,full):
    # First all eight collective creators when requested, then occupied relative creators.
    word=[(i,1) for i in range(8)] if full else []
    word.extend((i,-1) for i in range(8) if mask>>i&1)
    ans={0:1}
    for i,s in word:
        acc=defaultdict(int)
        for m,c in ans.items():
            for j,t in ((i,1),(8+i,s)):
                if not m>>j&1:acc[m|(1<<j)]+=c*t*(-1)**((m>>(j+1)).bit_count())
        ans={a:b for a,b in acc.items() if b}
    return ans

def maps():
    result={};test=0
    for r in range(9):
        br,_=physical_blocks(r,65521)
        for n,ir in enumerate(leg_masks(r)):
            for full in (False,True):
                z=expansion(ir,full)
                assert len(z)==2**(8-r if full else r)
                assert set(map(abs,z.values()))=={2**r if full else 1}
        for full in (False,True):
            for a in range(9):
                b=r+8*int(full)-a
                if not a<=b<=8:continue
                aa=leg_masks(a);bb=leg_masks(b);ma={k:i for i,k in enumerate(aa)};mb={k:i for i,k in enumerate(bb)}
                ba,_=physical_blocks(a,65521);bc,_=physical_blocks(b,65521)
                tax={}
                for f in sorted({q for ir,q,x in ba}):
                    for g in sorted({q for ir,q,x in bc}):tax[f,g]=[]
                for ir,field,h in br:
                    # The physical input basis from the compact Chevalley model is orthogonal across summands.
                    out=np.zeros((len(aa),len(bb)),np.int64)
                    for k,v in zip(leg_masks(r),h[:,0]):
                        if not v:continue
                        for m,c in expansion(k,full).items():
                            x,y=m&255,m>>8
                            if x in ma and y in mb:out[ma[x],mb[y]]+=int(v)*c
                    for (f,g),hit in tax.items():
                        A=np.column_stack([z for _,s,z in ba if s==f]);B=np.column_stack([z for _,s,z in bc if s==g])
                        ab=A.T@out@B
                        if np.any(ab):hit.append(ir)
                        test+=1
                for (f,g),hits in tax.items():
                    result[full,a,f,b,g]=hits;result[full,b,g,a,f]=hits
    # Full and empty boundary maps are dual under particle-hole conjugation.
    for (full,a,f,b,g),v in result.items():
        if full:assert set(v)==set(result[False,8-a,f,8-b,g])
    return result,test

def controls():
    from fractions import Fraction as Q
    # Four paired rays and the singleton are ordered A,B,S,C,D.
    t=[0,0,1,1,2,3,3,4,4];groups=[[0,1],[2,3],[4],[5,6],[7,8]]
    weights=[Q((-1)**j*comb(4,j),len(g)) for j,g in enumerate(groups) for i in g]
    L=np.array([[1]*9,t],np.int64);B=np.zeros((5,9),np.int64)
    B[2]=np.array(t)**2
    for i,g in enumerate(groups):
        if len(g)==2:B[i,g[0]]=1;B[i,g[1]]=-1
    X=np.vstack([L,B]);M=(X*np.asarray(weights,dtype=object))@X.T
    assert not np.any(M[:2]) and all(M[i,i] for i in range(2,7))
    from flint import fmpz_mat
    assert fmpz_mat(X.tolist()).rank()==7
    # For each one-flavour residual monomial compare the lex-leading packet
    # total and the entire leading coefficient with the tensorized pair rules.
    checks=0
    for mask in range(32):
        rows=np.vstack([L,B[[i for i in range(5) if mask>>i&1]]])
        k=len(rows);actual={}
        for col in combinations(range(9),k):
            v=int(fmpz_mat(rows[:,col].tolist()).det())
            if v:actual[col]=v
        def grade(col):return tuple(sum(i in col for i in g) for g in groups)
        lead=max(map(grade,actual));expect=tuple(int(mask>>i&1)+(1 if i<2 else 0) for i in range(5))
        assert lead==expect
        leadvals=[abs(z) for col,z in actual.items() if grade(col)==lead]
        pcount=sum(((i<2) != bool(mask>>i&1)) for i in (0,1,3,4))
        assert len(leadvals)==2**pcount and len(set(leadvals))==1
        checks+=1
    return dict(slopes=t,weights=list(map(str,weights)),residual=B.tolist(),rank=7,
                lex_one_flavour_full_minor_tables=checks)
def main():
    st=process_time();z,high=maps();ctl=controls()
    check_stop();out=dict(maps=[[int(k[0]),*k[1:],v] for k,v in z.items()],highest_vector_products=high,
        positive=sum(map(len,z.values())),control=ctl,cpu_s=process_time()-st)
    (COST/'five-ray-pair-maps.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('ordered pair cases',len(z),'tested highest matrices',high,'CPU',round(out['cpu_s'],2))
if __name__=='__main__':main()
