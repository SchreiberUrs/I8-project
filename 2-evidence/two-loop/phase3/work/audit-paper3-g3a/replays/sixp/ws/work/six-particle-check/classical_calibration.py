"""Evaluate the released regular Ward row from its separate angular and channel samples.
Read entries in place. The numerical computation never opens fitted Ward columns.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb,prod
from functools import cache
from pathlib import Path
from zipfile import ZipFile
import json

ARCHIVE=Path(__file__).resolve().parent/'../../../I8/2-evidence/order-two-code/replays/phase2-batch3.zip'
NODES=(11,13,17,19,23,29,31,37)
def lagrange(nodes,n):
    v=[F(1)]
    for x in nodes:
        if x==n:continue
        a=[F(0)]*(len(v)+1)
        for j,y in enumerate(v):
            a[j]-=F(x,n-x)*y
            a[j+1]+=y/(n-x)
        v=a
    return v
@cache
def line_weights(d,n,y):
    a=lagrange(range(d+1),y)
    b=lagrange(NODES[:d+1],n)
    return sum(a[i]*b[i]/comb(d,i) for i in range(d+1))
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
def angular(h,m,y,order,patterns):
    probe=[-7-F(3,2)*y,y,1]
    ans=0
    for direction in (1,2):
        axes=[(1,0,0),h,probe] if direction==1 else [(1,0,0),probe,h]
        jac=[cross(axes[(i+1)%3],axes[(i+2)%3]) for i in range(3)]
        det=dot(axes[0],jac[0])
        if not det or not axes[2][2]:continue
        def elem(a,b,c):
            return sum(jac[a][i]*jac[b][j]*axes[c][k]*m[k][i][j]
                       for i in range(3) for j in range(3) for k in range(3))
        value=sum(F(weight)*dot(axes[idx],[-8,-12,-56])*prod(elem(*t) for t in tensor)
                  for ax,_,tensor,idx,weight in patterns if ax==direction)
        ans+=axes[2][2]*det**(6-2*order)*value
    return ans
def calibrate():
    pref='stage/audit/workspace/work/'
    with ZipFile(ARCHIVE) as z:
        def read(p):return json.loads(z.read(p))
        kernels={k:read(pref+f'run2-sextic/angular-kernel-{k}.json')['terms'] for k in (1,2)}
        samples=read('receipts/physical-triples-2.json')
        assert len(samples)==80
        first=F(0)
        second=F(0)
        for row in samples:
            x=int(row['x'])
            h=list(map(F,row['h']))
            m=[[[F(v) for v in r] for r in m0] for m0 in row['M']]
            w=F(0)
            for k in (1,2):
                d=8-k
                if x not in NODES[:d+1]:continue
                w+=sum(angular(h,m,y,k,kernels[k])*line_weights(d,x,y) for y in range(d+1))
            w*=F(row['a'])/F(row['alpha'])
            rat=F(row['left'])/F(row['right'])
            first+=w
            second+=w*(rat+1/rat)
        for i,j in combinations(range(6),2):
            for x in NODES:
                item=read(pref+f'run2-adjoint/pair-jets-d2/ell-base-{i}{j}-{x}.json')
                assert item['cut']==[i,j] and item['x']==x
                for sectors in item['two_orders_three_sectors']:
                    second+=dot((128,F(16,63),8),map(F,sectors))
    return first,second,-first/second
if __name__=='__main__':print(*calibrate(),sep='\n')

