"""Complementary 220 rows on the existing square/rectangular projection."""
import json
from fractions import Fraction
import numpy as np
from B5_sixplane_11_sizes import ARCH
from geometric_trace_map import rr,det
from five_quartic_pencil import reverse
P=1009
def read(s):return json.loads((ARCH/('seven-gram-'+s+'.json')).read_bytes())
def rat(x):
    q=Fraction(x)
    return q.numerator*pow(q.denominator,-1,P)%P
def main():
    e=read('square-old-replay');lo=read('square-twotwo-sections');re=read('rectangle-lower-replay')
    assert e['patterns']==lo['patterns'] and e['seeds'][:130]==lo['seeds'] and re['seeds']==e['seeds']
    head=np.array(e['matrix'])[:643];sq=np.array(lo['matrix'])
    r=np.array(re['matrix']);assert re['lengths']==[161,242,130,80]
    g=np.array([[Fraction(x) for x in row] for row in read('label-twotwo-reduction')['normalized_reduced']],dtype=object)
    c=reverse(g[:,2:6])@g[:,6]
    upper=np.column_stack((head,np.pad(r[:403],((0,240),(0,0)))))
    lower=np.column_stack((sq,np.vstack([rat(x)*r[403:533]%P for x in c[2:]])))
    def check(m):
        _,ci,rs=rr(m,P);d=int(det(m[np.ix_(rs,ci)],P));assert d
        return len(ci),d
    old=check(upper);new=check(np.vstack((upper,lower)))
    print('quotient',old,new,'complementary gains',new[0]-old[0],flush=True)
    return old,new
if __name__=='__main__':main()
