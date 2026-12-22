"""Raw jet support after ghost Euler contraction, no Lorentz/covariance reduction.
IBP moves all primary-ghost derivatives onto the other independent local jets.
"""
from math import comb
import json
def jets(d,nmax,e=42):
    a=[[0]*(e+1) for n in range(nmax+1)];a[0][0]=1
    for r in range(e//2+1):
        size=comb(r+d-1,d-1)
        for odd,g in [(0,231*size),(1,352*size)]:
            w=2*r+odd
            for n in range(nmax,0,-1):
                for k in range(1,n+1):
                    if k*w>e:break
                    c=comb(g,k) if odd else comb(g+k-1,k)
                    for j,z in enumerate(a[n-k][:e+1-k*w]):
                        if z:a[n][j+k*w]+=z*c
    return a
def counts():
    L=jets(9,9);amb=jets(11,10);z={};columns={}
    for n in range(10):
        z[n]=dict(susy=32*L[n][41],diffeomorphism=11*L[n][42],two_form=55*L[n][42])
    for v in range(1,11):
        n=v-2;h=s=0
        if n>=0:
            # K_H,C intrinsic weight 2; K_psi weight 3/2, with derivatives.
            for gw,m in ((1,32),(2,66)):
                for r in range(22):
                    mult=comb(10+r,10);i=40+gw-4-2*r;j=40+gw-3-2*r
                    if i>=0:h+=m*231*mult*amb[n][i]
                    if j>=0:s+=m*352*mult*amb[n][j]
        columns[v]=dict(ordinary_before_total_divergences=amb[v][40],field_antifield_primary_ghost=h+s)
    assert L[1][41]==352*comb(28,8) and L[1][42]==231*comb(29,8)
    return dict(raw_nine_plane_by_physical_slots=z,total_lower=sum(sum(x.values()) for x in z.values()),
       raw_ambient_by_total_slots=columns,ambient_count=sum(sum(x.values()) for x in columns.values()),
       caption='Raw noninvariant polynomial coefficients after Bose statistics. Ghost-free ordinary columns retain divergences; admissibility and covariance can reduce both spaces.')
if __name__=='__main__':print(json.dumps(counts(),indent=2))

