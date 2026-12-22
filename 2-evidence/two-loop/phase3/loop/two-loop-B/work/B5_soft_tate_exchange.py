"""Two equal soft factors: decompose the finite Tate matrices under their exchange."""
from B5_soft_tate_maps import *
def swap(degree):
    offsets={};h=0
    for d in configs(degree):
        for a in weightlist[degree]:
            H=highest(d,a);offsets[d,a]=slice(h,h+H.shape[1]);h+=H.shape[1]
    J=np.zeros((h,h),np.int64)
    for (d,a),sl in offsets.items():
        e=(*d[:2],d[3],d[2]);H=highest(d,a)
        if not H.shape[1]:continue
        src,_=basis(d,a);_,ix=basis(e,a);Y=np.zeros_like(H)
        Y[[ix[x,y,v,u] for x,y,u,v in src]]=((-1)**(d[2]*d[3]))*H
        J[offsets[e,a],sl]=msolve(highest(e,a),Y)
    assert not np.any((J@J-np.eye(h,dtype=np.int64))%P)
    return J
def rank(A):return nmod_mat((A%P).tolist(),P).rank()
def run():
    A=make(1);D=make(2);J1=swap(1);J=swap(2);J3=swap(3)
    assert not np.any((J@A-A@J1)%P) and not np.any((J3@D-D@J)%P)
    for sign in (1,-1):
        T=J+sign*np.eye(len(J),dtype=np.int64)
        cs,ra,rd=rank(T),rank(T@A),rank(D@T)
        print('Tate exchange',sign,'middle/ranks/H2-upper',cs,ra,rd,cs-ra-rd,flush=True)
if __name__=='__main__':run()
