"""Small exact hard and soft longitudinal polarizations for the minimal surviving sectors."""
from itertools import product,combinations
from B5_soft_tate_weights import nmod_mat
from flint import fmpz_mat
def row(L):return (L[0],L[1],-sum(L))
def Q(a,b):return sum(u*v for u,v in zip(a,b))
def C(a,b,c):return sum(u*v*w for u,v,w in zip(a,b,c))
def basis(La,Lb,Lc):
    a,b,c=map(row,(La,Lb,Lc))
    return [Q(a,c)*Q(b,b)*Q(c,c),Q(a,b)*Q(b,c)*Q(c,c),Q(a,c)*Q(b,c)**2,C(a,b,b)*C(c,c,c)]
def run():
    rays=[(1,0),(0,1),(1,1),(1,-1),(2,1),(1,2)];flags=[];read=[]
    for A,B,C0 in product(rays,repeat=3):
        v=basis(A,B,C0)
        if fmpz_mat(read+[v]).rank()>len(read):
            flags.append((A,B,C0));read.append(v)
            if len(read)==4:break
    print('3210 flags',flags,'rows',read,'det',fmpz_mat(read).det(),flush=True)
    ds=[basis(L,L,L) for L in rays];assert fmpz_mat(ds).rank()==2
    z=list(map(row,[(1,0),(0,1),(1,1)]));h=[Q(z[i],z[i])*Q(z[(i+1)%3],z[(i+2)%3])**2 for i in range(3)]
    print('3111 standard vector (subtract mean)',h,'3321 mixed cubic',C(row((1,0)),row((1,1)),row((1,1))),flush=True)
    assert len(set(h))>1
if __name__=='__main__':run()

