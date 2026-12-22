"""Reconstruct the two 3111 rows from B's actual emitter roots. Exhibit a
simultaneous finite-field lower restoration for every tested component,
when the initialized column belongs to the reduced lower image."""
from A0010_verify_matrix import W,read,P,piv,vandermonde,controls
from itertools import combinations
import numpy as np,json
def solve(m,b):
    a=[[q%P for q in [*row,v]] for row,v in zip(m,b)];js=[];k=0
    for j in range(len(a[0])-1):
        h=next((i for i in range(k,len(a)) if a[i][j]),None)
        if h is None:continue
        a[k],a[h]=a[h],a[k];d=pow(a[k][j],-1,P);a[k]=[x*d%P for x in a[k]]
        for h in range(len(a)):
            if h!=k:
                d=a[h][j];a[h]=[(x-d*y)%P for x,y in zip(a[h],a[k])]
        js.append(j);k+=1
    if any(row[-1] for row in a[k:]):return None
    v=[0]*len(m[0])
    for k,j in enumerate(js):v[j]=a[k][-1]
    assert all(sum(a*b for a,b in zip(row,v))%P==q%P for row,q in zip(m,b));return v
def main():
    controls();bd=W.parents[1]/'two-loop-B/work';ref=read(bd/'B6-3111-all-flag0.json')
    out=[]
    for j,k in zip(range(3,7),(1,3,1,1)):
        its=sorted({int(s.split('/')[1]) for s in ref['values'] if s.startswith(str(j)+'/')})
        assert len(its)==2
        sums=[]
        for t in its:
            rows=[]
            for i in range(7):
                if i==j:continue
                z=ref['values'][f'{j}/{t}/{i}'];p=np.array(z['poly'],dtype=np.int64)
                p[:,:,0]=(p[:,:,0]+np.array(z['poles']))%P;rows.append(p)
            sums.append(sum(rows)*pow(t,-1,P)%P)
        p=vandermonde([x*x for x in its],sums,(3-k)//2)
        assert p.tolist()==ref['summary'][str(j)]
        out.append(p)
    rows=sum(out).sum(axis=1)%P
    earlier=read(bd/'B6-joint-before-3111.json')
    m=list(earlier['matrix'])+[r.tolist() for r in rows]
    low=[r[1:] for r in m];fixed=[r[0] for r in m]
    h=solve(low,fixed)
    cols,d=piv(low);r=len(cols)
    ri=next(ids for ids in combinations(range(len(m)),r) if len(piv([[low[i][c] for c in cols] for i in ids])[0])==r)
    d=piv([[low[i][c] for c in cols] for i in ri])[1]
    # Short integral representative of the common congruence, found by
    # lattice reduction. Validate directly on every actual reconstructed row.
    num=[0,12,2,8,0,-5,0,-8];den=504
    assert all((sum(x*y for x,y in zip(v,num))-den*q)%P==0 for v,q in zip(low,fixed))
    return dict(short_numerator=num,short_denominator=den,prime=P,rows_3111_GX_then_h=rows.tolist(),minor_3111=piv(rows[:,1:].tolist())[0],
                all_rows=[*earlier['labels'],'3111 compact 0','3111 compact 1'],columns=['GX']+['h'+str(i) for i in range(8)],matrix=m,
                homogeneous_rank_mod_p=r,augmented_rank_mod_p=len(piv(m)[0]),minor=dict(rows=ri,columns=cols,det=d),
                fixed_equals_lower_mod_p=h)
if __name__=='__main__':print(json.dumps(main(),indent=2))

