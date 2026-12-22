"""Two low origins of the two-origin Killing line, including its next axial degree."""
from B5_soft_zero_hard_degree import *
def vand(n):
    V=np.array([[pow(t,j,P) for j in range(n)] for t in range(n)],np.int64)
    return rr(np.column_stack((V,np.eye(n,dtype=np.int64))),P)[0][:,n:]
def run(balanced=False):
    f,ws=base(5);st=vand(19);rows=[[],[]]
    rng=np.random.default_rng(833);z=np.zeros((3,5),np.int64);z[:2,:3]=[[1,0,-1],[0,1,-1]]
    for A,B in rng.integers(0,P,(14,2,2)):
        a=np.zeros_like(z);a[:2,3]=A;a[:2,2]=-A
        b=np.zeros_like(z);b[:2,4]=B;b[:2,2]=-B
        if balanced:
            a[:2,:3]=(-pow(3,-1,P)*A%P)[:,None]
            b[:2,:3]=(-pow(3,-1,P)*B%P)[:,None]
        ar=np.array([(z+x*a+y*b)%P for x in range(19) for y in range(19)])
        H=sections(5,ar).reshape(19,19,7)
        for m,i in enumerate((3,4)):
            v=np.tensordot(st[i],H,1)%P;rows[m].append(st[3]@v%P)
    print('compensated momentum coordinate orders (3,3), (4,3)',[cert(np.array(x)) for x in rows],flush=True)
    # Exact stabilizer characters on intrinsically projected first jets.
    from B5_soft_three_hard_sections import three
    # Sym^4 E has traces 5,1,-1; Sym^3 E has 4,0,1.
    assert (5*4-3*1*0+2*(-1)*1)//6==3
if __name__=='__main__':run();run(True)


