"""The (3,3,3,0) elementary soft class and the extra fixed-plane primitive."""
from B5_soft_sixscreen import *
from B5_soft_clifford_modules import masks,sg
def null(A):
    R,cs,_=rr(A,P);fs=sorted(set(range(A.shape[1]))-set(cs))
    z=np.zeros((A.shape[1],len(fs)),np.int64);z[fs]=eye(len(fs));z[cs]=-R[:,fs]%P
    return z
def run():
    # Physically missing at d=2,0. Here d=2-t and wedge degree j=4+t.
    physical=[]
    for t in (0,2,2):
        missing=six('large',2-t).C
        physical.append(null(missing.T))
    # Coordinate pairing is primal-dual, so complement the *index masks* of
    # the three chosen physical exterior coefficients to fill their top words.
    poly=[]
    for j,H in zip((4,6,6),physical):
        poly.append([{255^m:int(c)*sg(255^m,m)%P for m,c in zip(masks(8,j),col) if c} for col in H.T])
    for a,A in enumerate(poly[0]):
        for b,B in enumerate(poly[1]):
            for c,C in enumerate(poly[2]):
                v=sum(x*y*C.get(255^(u|w),0)*sg(u,w)*sg(u|w,255^(u|w)) for u,x in A.items() for w,y in B.items() if not u&w)%P
                if v:
                    print('six-plane allowed input sizes',*[len(x) for x in poly],'top q8 pivot',a,b,c,v,'mod',P,flush=True)
                    return
    raise AssertionError('missing primitive')
if __name__=='__main__':run()
