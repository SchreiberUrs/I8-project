"""Character counts and characteristic-zero exactness of the hard merger summand."""
from B5_five_hard_predecessor import *
from math import factorial,prod
from collections import Counter
from B4_seven_label_bound import schur_trace,partitions
from B5_soft_tate_weights import nmod_mat
def mult(n,shape):
    result=0
    for z in partitions(n):
        den=prod(i**v*factorial(v) for i,v in Counter(z).items())
        result+=factorial(n)//den*(-1)**(n-len(z))*schur_trace(shape,z)
    assert result%factorial(n)==0
    return result//factorial(n)
def cert(z):
    _,cs,rs=rr(z,P)
    return len(cs),int(nmod_mat(z[np.ix_(rs,cs)].tolist(),P).det())
def run():
    dims=[mult(n,(n+3,n+3,3)) for n in (4,5,6)]
    assert dims==[2,10,100]
    a=merge(frames(5,20,293),pred);b=hardmerge()
    w=words();ff=Family(5);t=ff.tabs(frames(5,26,299))
    b0=cert(np.column_stack([ff.value(t,v) for v in w]))
    assert b0[0]==10
    print('sign characters',dims,'middle basis',b0,'incoming',cert(a),'outgoing',cert(b),flush=True)
    assert cert(a)[0]+cert(b)[0]==10
    u,_=soft_rows();both=cert(np.vstack((u,b)))
    print('single-soft regularity',cert(u),'combined',both,flush=True)
    assert both[0]==8
    main()
if __name__=='__main__':run()

