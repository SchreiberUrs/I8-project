"""Exact 40000 decision from the scalar-harmonic amplitude and the four physical coordinate divisors."""
from B7_amplitude_contacts import *
from B7_five_relative_windows import Leg,window,concise
import B7_five_relative_windows as B
from fractions import Fraction as Q
from B7_five_mark_hardening import shape_dim
def scalar_screen():
    # Each S16 exterior weight is a sum of j distinct +-1 torus vectors.
    # The exterior times Delta term has maximal doubled coordinate at most 8+4.
    # Weyl density adds 14. Mod prime Fourier quadratures at odd periods 37,41
    # have no aliases. CRT is beyond the absolute dimension bound (one chirality).
    rows=[]
    for L in (37,41):
        bound=128*(comb(16,8)+comb(16,7));data=[];mod=1;vals=[0]*9;p=L*(10000000//L)+1
        while mod<=bound:
            while not isprime(p):p+=L
            T=torus(L,p);cs=[int((T.weight*T.screen(b,0)%p).sum()%p) for b in range(9)]
            vals=[x+mod*((v-x)*pow(mod,-1,p)%p) for x,v in zip(vals,cs)]
            X=T.b4((2,2,2,0));Y=T.b4((2,2,2,0),2);Z=T.b4((2,2,2,0),3)
            cube=(pw(X,3,p)+3*X*Y+2*Z)%p*pow(6,-1,p)%p
            assert int((T.weight*cube%p).sum()%p)==0
            data.append((p,cs));mod*=p;p+=L
        assert vals==[1,0,0,0,0,0,1,0,0]
        rows.append(dict(period=L,absolute_bound=bound,values=vals,primes=data))
    return rows
def page(remove):
    base=Leg(0,0,False);mark=Leg(1,4,False);op=B.options
    def opts(g,r):
        ls=op(g,r);return [v for v in ls if not(remove and g==mark and v==(0,2))]
    B.options=opts
    try:
        z,L,p=window([(base,4),(mark,1)],{base:3,mark:2})
        return dict(dimensions=concise(z),rows=z,period=L,primes=p)
    finally:B.options=op
def zero_control():
    # Extend only the requested range of totals in the archived ledger.
    import inspect
    namespace={}
    original=inspect.getsource(B.pivots)
    assert original.count('h not in (1,2,3)')==1
    exec(original.replace('h not in (1,2,3)','h not in (0,1,2,3)'),B.__dict__,namespace)
    previous=B.pivots
    B.pivots=namespace['pivots']
    try:
        full=page(False)
        return [sum(t for h,i,k,t in full['rows'] if h==j) for j in range(4)]
    finally:B.pivots=previous
def main():
    branch=scalar_screen();a=page(False);b=page(True)
    assert a['dimensions']==[1,6,0] and b['dimensions'][0]==0
    adj=zero_control();assert adj==[0,1,6,0]
    assert shape_dim(4,0)==128
    # Opposite-frame Householder has trace 7 on V9. Haar average acts by character / dimension.
    tr=7;gs=Q((tr**2+9)//2-1,44);fs=Q(comb(8,3)-comb(8,2),84)
    assert (gs,fs)==(Q(7,11),Q(1,3))
    p=R/'B7-five-one-mark-relation.json';p.write_text(json.dumps(dict(
        scalar_fibre=branch,full_totals_zero_to_three=adj,full=a,mark_order_at_least_one=b,marked_bottom_shape=128,
        scalar_projection_on_grav_and_form=[str(gs),str(fs)],normalized_degree=12,after_four_divisors=8,
        ordinary_h0=0,ordinary_h1=5,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (
           Path(__file__),R/'B7_amplitude_contacts.py',R/'B7_five_relative_windows.py',R/'B7_five_mark_hardening.py')}),separators=(',',':'))+'\n')
    print(a['dimensions'],b['dimensions'],sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
