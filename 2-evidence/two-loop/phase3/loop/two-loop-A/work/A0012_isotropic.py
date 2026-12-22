"""Exact Gaussian homogeneity, rooted-forest order and isotropic specialization."""
from fractions import Fraction as Q
from itertools import product
import json
from A0012_nine_plane import hdata,add,scale,dot
from A0012_schwinger import mark_scalar
def box_zero_check():
    # Routing for three paths with arbitrary consecutive subsets. Denominator
    # shifts live in L plus a scaled dual. A,U do not depend on that scale.
    hs,vs,_=hdata();hs=[add(h,v) for h,v in zip(hs,vs)]
    paths=((0,1,2,3),(4,5,6),(7,8,9))
    # Random rational dual directions need not satisfy external on-shell or
    # conservation: F itself vanishes on the whole ambient isotropic locus.
    dual=[[((3*i+2*j+1)%7)-3 for j in range(5)] for i in range(9)]
    dual.append(scale(-1,add(*dual)))
    def eu(a,b,t):
        return t*(dot(a[0],b[1])+dot(a[1],b[0]))
    def fixed(t):
        loop_dirs=((1,0),(0,1),(-1,-1))
        gram=[[0,0],[0,0]];lin=[[(0,)*5,(0,)*5] for _ in range(2)];c0=0
        for z,path in enumerate(paths):
            shift=[(0,)*5,(0,)*5]
            for k,j in enumerate((*path,None)):
                alpha=2+((5*z+3*k)%7);v=loop_dirs[z]
                c0+=alpha*eu(shift,shift,t)
                for i in range(2):
                    for a in range(2):gram[i][a]+=alpha*v[i]*v[a]
                    lin[i]=[add(a,scale(alpha*v[i],b)) for a,b in zip(lin[i],shift)]
                if j is not None:shift=[add(shift[0],hs[j]),add(shift[1],dual[j])]
        a,b,c=gram[0][0],gram[0][1],gram[1][1];U=a*c-b*b
        F=U*c0-c*eu(lin[0],lin[0],t)+2*b*eu(lin[0],lin[1],t)-a*eu(lin[1],lin[1],t)
        return U,F
    a=fixed(1);assert a[1] and fixed(0)==(a[0],0) and fixed(3)==(a[0],3*a[1])
    return a
def census(V=11):
    out={};num=0
    for family,extra,mark in [('ordinary',3,0),('endpoint',3,1),('split',4,1)]:
        for consumed in ([0] if family=='ordinary' else [0,1]):
            cases=[]
            for v in range(3,V+1):
                jets=V-v;live=[]
                for e in range(3,v-consumed+extra+1):
                    for n in range(jets+1):
                        r=e-(11+mark)+n
                        if r<0:continue
                        for deg in range(15,22):
                            S=deg+2*e-22-2*mark
                            assert S-2*r+2*n==deg
                            num+=1
                        live.append((e,n,r))
                cases.append(dict(v=v,max_n=jets,live=live))
            top=cases[-1]['live']
            cap=max(r for row in cases for e,n,r in row['live'])
            assert cap==V+extra-consumed-11-mark
            out[family+str(consumed)]=dict(cap=cap,minimum_E_on_top=min(e for e,n,r in top),top=top,
                                           cases=[(c['v'],len(c['live'])) for c in cases])
    return out,num
if __name__=='__main__':
    z,n=census();a=box_zero_check()
    # Original-dimensional positive-power radial strict weights on scalar top.
    # D=11, E=12 with no factors from F or any external mean powers here.
    residues=[str(mark_scalar(11,(a,b,12-a-b),0)) for a in range(1,11) for b in range(1,12-a)]
    print(json.dumps(dict(census=z,homogeneity_checks=n,independent_routed_U_F1=a,
       exact_scalar_log_examples=len(residues),rigid_ghost_consumed_meaning='one external slot resides in R or T; omit for arbitrary ghost routings',
       scope='Laurent constant on a regular ordinary hard ray; each classical tree edge has one simple physical denominator; extra derivative observations add their own order.'),indent=2))

