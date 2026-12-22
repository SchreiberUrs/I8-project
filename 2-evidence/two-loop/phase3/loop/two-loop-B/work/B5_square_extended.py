"""Complete 321 flags on a shared subset of the square/rectangle quotient contacts."""
import json
import numpy as np
from B5_square_comparison import read,rr,det,P
def main():
    names=['square-joint321-internal','square-joint321-bridges','rectangle-only','square-joint321-replay']
    ds=[read(s) for s in names];a,b,c,d=[np.asarray(x['matrix']) for x in ds]
    c=np.pad(c,((0,len(a)-len(c)),(0,0)))
    m=np.column_stack((a,b,c));n=len(d)
    def rank(x):
        _,ci,rs=rr(x,P)
        return len(ci),int(det(x[np.ix_(rs,ci)],P))
    parent=rank(np.column_stack((m[:n],d)));sub=rank(m[:n]);big=rank(m)
    print(parent,sub,big,'total',parent[0]-sub[0]+big[0],flush=True)
if __name__=='__main__':main()
