"""Entire bare one-loop self-energy on the measured C-to-C path, including the directed commuting FP loop."""
import argparse
from fractions import Fraction as F
from itertools import combinations
from B21_common import AW,WORK,controls,record,timing,sha256,perf_counter,process_time,json
from B21_integrate import integrate
from A0012_complete_short_bubble import values,wave,unit,add,scale,exterior,vec,stress,M3,dualmask,hpair,IX3,inner,lower,G
from flint import fmpq_mat

NAMES=('two_forms_CS','metric_internal_differentiated_form_k','metric_internal_differentiated_form_l','two_RS_Pauli','commuting_SUSY_FP')
BOSON=(F(1),F(1),F(1),-F(1,(4*81)**2),F(2,12**2))


def dot(a,b):
    return sum(v*b[G['dual'](i)] for i,v in enumerate(a))


def interior(p,A):
    out={}
    for mask,c in A.items():
        ids=[i for i in range(11) if mask>>i&1]
        for j,i in enumerate(ids):
            m=mask^(1<<i);out[m]=out.get(m,0)+(-1)**j*p[G['dual'](i)]*c
    return {i:v for i,v in out.items() if v}


def raw(q,k,C):
    a,b,c,d=values(q,k,C)
    l=add(q,scale(-1,k));Fq=exterior(vec(q),C)
    H=[stress(Fq,exterior(vec(l),{m:1})) for m in M3]
    rev=F()
    for i,m in enumerate(M3):
        j,sg=dualmask(m);rev+=F(sg,2)*hpair(H[i],H[IX3[j]])
    return [F(v) for v in (a,b,rev,c,d)]


def polynomial(q,k,C):
    assert not interior(q,C)
    q2=dot(q,q);k2=dot(k,k);t=dot(q,k);norm=inner(C,lower(C))
    H=interior(k,C);normH=inner(H,lower(H))
    # q^2 |C|^2 [a k_perp^2+b (q.k)^2/q^2+c q.k+d q^2]+g q^2 |i_k C|^2.
    return [norm*(q2*k2-t*t),norm*t*t,norm*q2*t,norm*q2**2,q2*normH]


def transverse(q,v):
    return add(scale(dot(q,q),v),scale(-dot(q,v),q))


def calibration():
    controls();q=unit(11,10);u=[add(unit(11,i),unit(11,5+i)) for i in range(5)]
    C=wave(u[1:4]);ks=[(0,)*11,q,scale(-1,q),u[0],u[1]]
    A=fmpq_mat([[str(v) for v in polynomial(q,k,C)] for k in ks])
    rhs=fmpq_mat([[str(v) for v in raw(q,k,C)] for k in ks])
    sol=A.solve(rhs);coeff=[[F(str(sol[i,j])) for i in range(5)] for j in range(5)]
    assert [row[-1] for row in coeff]==[20,22,22,6811776,64]
    examples=[]
    for j,(q0,k) in enumerate([
        (q,add(scale(2,q),add(u[1],u[4]))),(u[0],add(q,scale(3,u[2]))),
        (add(u[0],u[1]),add(scale(-2,u[2]),q)),(add(u[0],scale(2,q)),add(u[1],scale(3,u[3]))) ]):
        controls()
        v=[transverse(q0,x) for x in u+[q]]
        c=wave(v[1:4]);c2=wave([v[2],v[4],v[5]])
        for m,z in c2.items():c[m]=c.get(m,0)+2*z
        c={m:z for m,z in c.items() if z}
        vals=raw(q0,k,c);r=polynomial(q0,k,c)
        assert vals==[sum(a*b for a,b in zip(co,r)) for co in coeff]
        examples.append(dict(q=q0,k=k,c=sorted(c.items()),values=list(map(str,vals))))
    signed=[sum(w*c[i] for w,c in zip(BOSON,coeff)) for i in range(5)]
    # Independent A12 identity in bosonic CS sign units, after both short roles are included.
    # 26 (k^2+l^2) + (64/3) k.l = (92/3)(k_perp^2+k_parallel^2) -(92/3) q.k +26 q^2.
    assert signed==[F(92,3),F(92,3),F(-92,3),F(26),0],signed
    return coeff,examples,signed


def numbers(coeff):
    js=json.loads((WORK/'B21-path-integral.json').read_bytes())
    frames=[[F(),F(),F()] for _ in range(2)]
    for row in js['terms']:
        order,v,part=row['spin_order'],row['axis_block'],row['part']
        val=F(row['signed_contribution_over_pi'])
        if part=='outer':frames[order][0]+=val/(-20*7)
        if part=='short':frames[order][1]+=val/20
        if part=='isotropic':frames[order][2]+=val
    assert all(c==0 for a,b,c in frames)
    out=[];summed=F()
    for i,(w,co) in enumerate(zip(BOSON,coeff)):
        a,b,c,d,g=co
        # B(d)=-4(d-1) C(d). On the strict transverse space, sum over the three occupied form indices.
        scalar=10*(a-b-2*c-4*d)+3*g
        vals=[w*(scalar*outer+g*occ) for outer,occ,_ in frames]
        out.append(dict(species=NAMES[i],statistical_and_relative_action_weight=str(w),
                        unweighted_outer_scalar_per_covariance=str(scalar),unweighted_axis_anisotropy=str(g),
                        signed_ordered_single_path_over_pi=list(map(str,vals)),
                        signed_twelve_labelled_placements_over_pi=str(6*sum(vals))))
        summed+=6*sum(vals)
    assert F(out[0]['signed_twelve_labelled_placements_over_pi'])==F(js['labelled_twelve_placements_over_pi'])
    assert sum(w*co[-1] for w,co in zip(BOSON,coeff))==0
    # Independent shortcut in these units is +(32/3) q^2 times the scalar bubble.
    reduced=6*sum(outer*F(-1280,3) for outer,_,_ in frames)
    assert reduced==summed and summed
    return out,summed


def main(verify):
    controls();start,cpu=perf_counter(),process_time();c,ex,sig=calibration();t=perf_counter();s,v=numbers(c)
    out=dict(coefficient_basis=['q^2 ||C||^2 k_perp^2','||C||^2 (q.k)^2','q^2 ||C||^2 q.k','q^4 ||C||^2','q^2 ||i_k C||^2'],
       short_kernel_coefficients=[[name,list(map(str,row))] for name,row in zip(NAMES,c)],
       independent_cartesian_holdouts=ex,signed_sum_in_bosonic_CS_units=list(map(str,sig)),
       physical_and_ghost_parts=s,labelled_sum_over_pi=str(v),theta_factor_minus_one_twelfth_over_pi=str(-v/12),
       theta_including_common_long_Pauli_ratio_squared_over_pi=str(-v/192),
       scope='The full bare short C-to-C self-energy in the A12/A22 simple gauge, on the two-switch/one compiled seven-boson Maxwell path. Two real form lines, both metric/form assignments, a real Majorana RS pair and a directed complex commuting SUSY ghost pair are included with their relative determinant, propagator and action weights. CS has +1 in the displayed sign units. The common theta factor and optional two long Pauli ratios are shown separately.')
    print(record('signed-short-path',out,verify),str(v),flush=True)
    timing('signed-short-path',dict(cartesian_species_seconds=t-start,period_sew_seconds=perf_counter()-t,
           wall_seconds=perf_counter()-start,cpu_seconds=process_time()-cpu),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

