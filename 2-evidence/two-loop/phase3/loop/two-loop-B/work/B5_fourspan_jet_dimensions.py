"""Ranks of the successive highest rotation on all label fibres."""
from itertools import product
import B5_fourspan_cluster as C
M=C.M
def main(k):
    orig=M.L.E.higher
    def high(v):
        for _ in range(k+1):v=orig(v)
        return v
    M.L.E.higher=high
    ws=[w for w in product(range(-4,5),repeat=3) if w[0]>=w[1]>=w[2] and sum(w)%4==2*k%4 and w>=tuple(-i for i in w[::-1]) and any(M.L.valid(n,w) for n in M.order)]
    for w in ws:
        order=tuple(M.order);bs,mats=C.blocks(w,order);piv={}
        row=[]
        for b in mats:
            n=len(piv)
            for col in b.T:
                M.L.pivot({i:int(col[i]) for i in C.np.flatnonzero(col)},piv)
            row.append(len(piv)-n)
        if sum(row):print(k,w,row,flush=True)
if __name__=='__main__':
    import sys
    main(int(sys.argv[1]))
