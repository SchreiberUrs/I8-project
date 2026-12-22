"""Bulk rows to the public FLINT nmod_mat API for bounded-memory exact finite-field minors."""
from B9_raw_jet import P,np,nm,pivot
from pathlib import Path
import flint,ctypes as C
from contextlib import contextmanager
lib=C.CDLL(str(next((Path(flint.__file__).resolve().parent.parent/'python_flint.libs').glob('libflint*'))))
ptr=C.c_void_p;idx=C.c_ssize_t;u=C.c_uint64
for name,args,res in [('init',[ptr,idx,idx,u],None),('clear',[ptr],None),('entry_ptr',[ptr,idx,idx],C.POINTER(u)),
                      ('rref',[ptr],idx),('rank',[ptr],idx),('det',[ptr],u),('lu',[C.POINTER(idx),ptr,C.c_int],idx)]:
    f=getattr(lib,'nmod_mat_'+name);f.argtypes=args;f.restype=res
@contextmanager
def native_mat(arr):
    a=np.asarray(arr);h,w=a.shape
    if (a<0).any() or (a>=P).any():a=a%P
    buf=(u*32)();lib.nmod_mat_init(buf,h,w,P)
    try:
        for i,row in enumerate(a):
            dest=lib.nmod_mat_entry_ptr(buf,i,0);v=np.ascontiguousarray(row,dtype=np.uint64);C.memmove(dest,v.ctypes.data,8*w)
        yield buf
    finally:lib.nmod_mat_clear(buf)
def pickrows(a):
    h,w=a.shape
    with native_mat(a) as M:
        perm=(idx*h)();r=int(lib.nmod_mat_lu(perm,M,0))
        return [int(perm[i]) for i in range(r)]
def pivcols(a):
    with native_mat(a) as M:
        r=int(lib.nmod_mat_rref(M));cols=[]
        for i in range(r):
            row=np.ctypeslib.as_array(lib.nmod_mat_entry_ptr(M,i,0),shape=(a.shape[1],))
            ids=np.flatnonzero(row);cols.append(int(ids[0]))
        return cols
def detmod(a):
    with native_mat(a) as M:return int(lib.nmod_mat_det(M))
def selftest():
    from random import Random
    R=Random(761)
    for h,w,k in [(41,19,15),(13,43,7),(18,18,18)]:
        a=np.array([[R.randrange(P) for _ in range(k)] for i in range(h)])@np.array([[R.randrange(P) for _ in range(w)] for i in range(k)])%P
        a[:2]=0;a[:,1]=0
        pr=pickrows(a);pc=pivcols(a);assert pc==pivot(nm(a))[1];b=a[np.ix_(pr,pc)]
        assert len(pc)==len(pr) and detmod(b)==int(nm(b).det())!=0
if __name__=='__main__':selftest();print('FLINT bulk row and column pivots agree with python-flint')

