"""Thirteen-site ten-point differences kill all first-ten gauge-Ward contacts.
A field-dependent complete tree may have a leading soft pole. Nothing is integrated.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from pathlib import Path
from random import Random
import argparse
import json
from B15_soft_trade import dot,nvec,plus,scale,regular
from B15_multisoft import solve3

ROOT=Path(__file__).resolve().parent


def chart():
    rng=Random(37491)
    for trial in range(1500):
        pts=[nvec(rng) for _ in range(7)];anchor=nvec(rng);allhard=scale(-1,plus(*pts))
        if not dot(allhard,anchor):continue
        a=scale(dot(allhard,allhard)/(2*dot(allhard,anchor)),anchor);pts.extend((a,plus(allhard,scale(-1,a))))
        if not regular(pts):continue
        q=nvec(rng)
        if any(not dot(q,p) for p in pts):continue
        # v lies in the fixed four-dimensional isotropic summand. The recoil pair
        # v,-q-v and the soft momentum q are in one totally null two-plane.
        v=solve3([pts[0][4:],pts[1][4:],q[4:]],[Q(0),-dot(pts[1],q),Q(0)])
        if v is None or not any(v):continue
        w=scale(-1,plus(q,v))
        if not (dot(q,v)==dot(v,v)==dot(w,w)==dot(v,pts[0])==dot(w,pts[1])==0):continue
        eik=sum(dot(v,p)**2/(2*dot(p,q)) for p in pts)
        if not eik:continue
        shifts=[v,w]+[(Q(0),)*8]*7+[q];const=pts+[(Q(0),)*8]
        pol=[]
        for k in range(2,9):
            for I in combinations(range(9),k):
                b=plus(*(const[i] for i in I));c=plus(*(shifts[i] for i in I))
                pol.append((dot(b,b),2*dot(b,c)))
                assert not dot(c,c)
        assert len(pol)==501
        if not all(any(row) for row in pol):continue
        nodes=[]
        for i in range(1,1100):
            z=Q(i,1009)
            if all(b+z*c for b,c in pol):nodes.append(z)
            if len(nodes)==13:break
        assert len(nodes)==13
        weights=[1/(z*z*prod(z-y for y in nodes if y!=z)) for z in nodes]
        assert all(sum(c*z**k for c,z in zip(weights,nodes))==0 for k in range(2,14))
        pole=sum(c/z for c,z in zip(weights,nodes));assert pole
        return {'trial':trial,'nonzero_soft_factor_for_v_tensor_v':str(eik),'proper_mass_checks':501*13,
                'nodes':[str(x) for x in nodes],'weights':[str(x) for x in weights],
                'annihilated_monomials':list(range(2,14)),'simple_pole_divided_difference':str(pole)}
    raise ArithmeticError('no usable soft recoil')


def certificate():
    z=chart()
    # Four prescribed normal gravitons have tangent boost zero. Five residual
    # ordinary legs have total normal weight -2. Occupied negative weight slots
    # of q-perp have one tangent and one normal direction for a three-form.
    # A vector-spinor adds half a unit to the combined bound and subtracts
    # half a derivative from the available integer number.
    allowances=[]
    for f in (0,2,4):
        d=20-f//2
        opposite=8+f//2
        top=(d+opposite-2)//2
        assert top==13
        allowances.append({'fermions_on_five_free_slots':f,'explicit_derivatives':d,
             'opposite_tangent_weight_ceiling':opposite,'upper_z_degree':top,'minimum_z_degree':2})
    a=ROOT.parents[1]/'two-loop-A'/'work'
    A20=json.loads((a/'A0020-price-stationary.json').read_bytes())
    A19=json.loads((a/'A0019-symmetric-price.json').read_bytes())
    gale=json.loads((a/'A0020-gale-rank.json').read_bytes())['by_grade']
    note=(a.parent/'outbox'/'NOTE-A-0020-7.md').read_text(encoding='utf-8')
    assert 'five-particle capacity is seven' in note and gale['5']>=7
    flag_cap=1+7+sum(v for k,v in gale.items() if k!='5')
    return {'A20_crossed_flag_lower_plus_target':flag_cap,'with_A20_flag_upper_only':13*flag_cap+A20['upper'],
            'rational_chart':z,'weight_bounds':allowances,'per_difference':13,
            'A20_closed_lower_plus_target':A20['lower'],'A20_fixed_upper':A20['upper'],
            'A20_upper_only_price':13*A20['lower']+A20['upper'],
            'A19_upper_only_price':13*A19['elementary_lower']+A19['elementary_upper'],
            'degree_only_fallback_A20':22*A20['lower']+A20['upper']}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');a=p.parse_args()
    z=certificate();path=ROOT/'B15-divided-upper.json'
    if a.verify:assert json.loads(path.read_bytes())==z
    else:path.write_bytes((json.dumps(z,sort_keys=True,indent=2)+'\n').encode())
    print(z['A20_upper_only_price'],z['A19_upper_only_price'],z['rational_chart']['nonzero_soft_factor_for_v_tensor_v'],flush=True)
