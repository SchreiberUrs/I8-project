"""Calibrate the two harmonic scalar directions using ordinary component inputs."""
from fractions import Fraction as F
from itertools import combinations
from cjs_aux import write_result

def inner(v,w):
    # Coordinates are e_bar diag, e_z diag, e_t, C_bar,z,t diag, and w_0.
    # The target includes 2*w and each of the three diagonal 5-plets.
    return sum(k*a*b for k,a,b in zip([5,5,1,5,4],v,w))

def main():
    v=(1,1,5,1,0);w=(0,2,0,0,1)
    a,b,c=inner(v,v),inner(v,w),inner(w,w)
    traces=(F(23115,43),F(929795,1806))
    ds={}
    for name,y in [
        ("unit_holomorphic_divergence_delta_e_equals_minus_partial_c",(0,-F(1,5),0,0,0)),
        ("sum_C_bar_i_z_i_t",(0,0,0,1,0))]:
        l,r=inner(v,y),inner(w,y)
        x,z=F(c*l-b*r,a*c-b*b),F(a*r-b*l,a*c-b*b)
        h=tuple(xx-x*i-z*j for xx,i,j in zip(y,v,w))
        assert inner(v,h)==inner(w,h)==0
        ds[name]=dict(harmonic_coefficients=[str(x),str(z)],derivative_log_J=str(x*traces[0]+z*traces[1]))
    write_result("scalar-directions.json",dict(gram=[[a,b],[b,c]],projections=ds))
    print(ds)
if __name__=="__main__":
    main()
