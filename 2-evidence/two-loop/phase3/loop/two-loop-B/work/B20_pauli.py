"""Finite ambient-minus-plane read for the full curved Pauli H,H,C sunset at two physical fixtures."""
import argparse
from fractions import Fraction as Q
from math import comb, factorial, prod
from B20_projectors import WORK, record
from B19_pauli_sew import run
from B19_pauli_data import AW
import json


def half_gamma(k):
    x=Q(1)
    for i in range(k):
        x *= Q(2*i+1,2)
    return x


def beta_period():
    # After two massless convolutions the coefficient of the covariance metric is
    # (d-2)/2 Gamma(2-d) Gamma(d/2-1)^2 Gamma(d/2) / Gamma(3d/2-1).
    # At d=11-2eps the residue of Gamma(-9+2eps) is -1/(2*9!).
    return -Q(9,4*factorial(9))*half_gamma(4)**2*half_gamma(5)/half_gamma(15)


def half(k):
    return half_gamma(k) if k>=0 else Q((-4)**(-k)*factorial(-k),factorial(-2*k))


def radial(d,a,b,c):
    assert a+b+c==d
    j=(d-1)//2
    return prod(half(j-i)/factorial(i-1) for i in (a,b,c))/(2*half(j))


def local_period():
    # Taylor-expand the shifted scalar chain to order eighteen before tensor
    # integration. The integer j marks the number of pairs of q.P.
    answer = Q()
    for j in range(10):
        base=(1,1,10+j)
        term=Q()
        for k in range(j+1):
            for last in (0,1):
                extra=(k,j-k+1-last,last)
                powers=tuple(x+y for x,y in zip(base,extra))
                lift=prod(factorial(x+y-1)//factorial(x-1) for x,y in zip(base,extra))
                term+=comb(j,k)*lift*radial(13+2*j,*powers)
        count=(-1)**(9+j)*comb(9+j,2*j)*2**(2*j)*prod(range(1,2*j,2))
        answer+=Q(count,2**(j+1))*term
    return answer


def normal(t):
    # H is E8 plus a unit tangent in the three-dimensional Witt complement.
    g=((0,1,0),(1,0,0),(0,0,1))
    n=(0,0,1) if t is None else (t,1/(2*t),0)
    assert sum(n[i]*g[i][j]*n[j] for i in range(3) for j in range(3)) == 1
    h=[[g[i][j]-n[i]*n[j] for j in range(3)] for i in range(3)]
    assert sum(h[i][j]*g[j][i] for i in range(3) for j in range(3)) == 2
    assert all(sum(h[i][k]*g[k][l]*h[l][j] for k in range(3) for l in range(3))==h[i][j]
               for i in range(3) for j in range(3))
    return h


def check():
    period=beta_period()
    assert period==local_period()==-Q(1,23956349788800)
    base=json.loads((WORK/'B19-pauli-sunset.json').read_bytes())
    cases=[]
    for rank,index in ((4,0),(8,1)):
        calculated=run(rank,'full')
        z=next(row for row in base['tests'] if row['rank']==rank and row['frame_differentiation']=='full')
        assert calculated==z
        fn=json.loads((WORK/'B19-pauli-inputs.json').read_bytes())['fixtures'][index]['file']
        raw=json.loads((AW/fn).read_bytes())['fixture']
        assert raw['twice_normal_weights']==[4,4,-4,-4,0,-1,-1,-1,-1]
        assert all(all(p[j]==0 for j in (4,9,10)) for p in raw['momenta'])
        assert all(all(b[j]==0 for j in (4,9,10)) and
                   all(i & 16 for i,x in enumerate(spin) if x) for b,spin in raw['vector_spinors'])
        terms=z['partitions']
        assert len(terms)==96 and all(Q(q[-1]) for q in terms)
        values={}
        # The external weights sum to -2 in the physical convention. Of the
        # two derivative indices only the u.u contravariant tensor can pair.
        for label,t in [('fixed',None),('one',Q(1)),('two',Q(2)),('three_halves',Q(3,2))]:
            h=normal(t);total=Q()
            for a,b,c,d,mask,mass,source,old in terms:
                ferm=(a,b,c,d)
                sign=(-1)**sum(x>y for i,x in enumerate(ferm) for y in ferm[i+1:])
                bare=sign*Q(source)*mass**9
                assert bare==-Q(old)
                total+=h[0][0]*period*bare
            values[label]=str(total)
        assert Q(values['fixed'])==0 and Q(values['one'])==Q(z['stripped_normal_residue'])
        assert Q(values['two'])==4*Q(values['one'])
        assert Q(values['three_halves'])==Q(9,4)*Q(values['one'])
        cases.append(dict(momentum_rank=rank,complete_signed_assignments=96,virtual_indices=[66,66,165],
                          finite_ambient_minus_plane_over_pi=values))
    return dict(cases=cases,normal_dimension=2,metric_pole_factor_over_pi=str(period),
                scheme='Common scalar determinant and common strict pole. Plane Gaussian second moment is K*(g-2*epsilon*h/N) plus unchanged mean product.',
                normalization='Strips the common Pauli action, identical-line factor and measure as in B19. The finite differences are in units of pi.',
                scope='Every diagram of this CJS Pauli pair with H,H,C free internal lines and all five external metrics assigned to the vertices.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');args=p.parse_args()
    data=check();record('B20-pauli',data,args.verify)
    for c in data['cases']:print(c['momentum_rank'],c['finite_ambient_minus_plane_over_pi'])
