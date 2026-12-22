"""Owned FLINT integer arrays, indexed tensor operations, and reference controls."""
from B6_exact_six import oddform, pa, pb, off
from pathlib import Path
from ctypes import CDLL,c_void_p,c_int64,c_uint64,cast,POINTER
from weakref import finalize
import flint,numpy as np
W=Path(__file__).parent
F=CDLL(str(next((Path(flint.__file__).parents[1]/'python_flint.libs').glob('libflint*.dll'))))
K=CDLL(str(W/'B6_orbit_native.dll'))
I=c_int64;V=c_void_p
def sig(lib,name,ret,*args):
    f=getattr(lib,name);f.restype=ret;f.argtypes=list(args);return f
alloc=sig(F,'_fmpz_vec_init',V,I)
clear=sig(F,'_fmpz_vec_clear',None,V,I)
maxbits=sig(F,'_fmpz_vec_max_bits',I,V,I)
asptr=lambda f:cast(f,V)
setarray=asptr(F.fmpz_set_signed_ui_array);getarray=asptr(F.fmpz_get_signed_ui_array)
add=asptr(F.fmpz_addmul);sub=asptr(F.fmpz_submul);zero=asptr(F.fmpz_zero)
write=sig(K,'write_words',None,I,I,V,V,V)
read=sig(K,'read_words',None,I,I,V,V,V)
atom={b:sig(K,'atom'+str(b),None,I,*[V]*8) for b in (1,2)}
matadd=sig(K,'matadd',None,I,I,*[V]*6)
edgeadd=sig(K,'edgeadd',None,I,I,*[V]*11)
def indices(a):return np.ascontiguousarray(a,dtype=np.int64)
class Array:
    def __init__(self,shape):
        self.shape=tuple(shape);self.n=int(np.prod(shape,dtype=np.int64))
        self.p=alloc(max(1,self.n))
        self._cleanup=finalize(self,clear,self.p,max(1,self.n))
    def words(self):
        return np.ctypeslib.as_array(cast(self.p,POINTER(I)),shape=(self.n,)).reshape(self.shape)
    def unpack(self):
        if not self.n:return np.empty(self.shape,dtype=object)
        bits=abs(maxbits(self.p,self.n))+1
        limbs=max(1,(bits+63)//64)
        raw=np.empty((self.n,limbs),np.int64)
        read(self.n,limbs,raw.ctypes.data,self.p,getarray)
        if limbs==1:return raw[:,0].astype(object).reshape(self.shape)
        data=raw.tobytes();width=8*limbs
        return np.array([int.from_bytes(data[i:i+width],'little',signed=True) for i in range(0,len(data),width)],dtype=object).reshape(self.shape)
    @classmethod
    def pack(cls,x):
        x=np.asarray(x,dtype=object);a=cls(x.shape)
        if not a.n:return a
        bits=max(abs(int(z)).bit_length() for z in x.flat)+1
        limbs=max(1,(bits+63)//64)
        if limbs==1:raw=np.ascontiguousarray(x,dtype=np.int64)
        else:
            nbytes=limbs*8
            data=b''.join(int(z).to_bytes(nbytes,'little',signed=True) for z in x.flat)
            raw=np.frombuffer(data,dtype=np.int64)
        write(a.n,limbs,raw.ctypes.data,a.p,setarray)
        return a

def atom_accumulate(b,features,i,h,out,ix,iy,iz):
    ix,iy,iz=map(indices,(ix,iy,iz))
    fw=features.shape[1]*6
    atom[b](len(ix),features.p+8*i*fw,features.p+8*h*fw,out.p,ix.ctypes.data,iy.ctypes.data,iz.ctypes.data,add,sub)

def matrix_accumulate(a,F,t,out,ix,iz):
    ix,iz=map(indices,(ix,iz))
    d=out.shape[1]
    matadd(len(ix),d,a.p,F.p+8*t*d*d,out.p,ix.ctypes.data,iz.ctypes.data,add)

def edge_accumulate(a,b,m,z,ix,iy,im,iz,tmp):
    ix,iy,im,iz=map(indices,(ix,iy,im,iz))
    edgeadd(len(ix),a.shape[1],a.p,b.p,m.p,z.p,ix.ctypes.data,iy.ctypes.data,im.ctypes.data,iz.ctypes.data,tmp.p,add,zero)

def controls():
    rng=np.random.default_rng(83222)
    def rand(shape):
        v=rng.integers(-7,8,shape).astype(object)
        e=rng.integers(0,180,shape)
        return v*np.array([1<<int(i) for i in e.flat],dtype=object).reshape(shape)
    v=rand((2,7,6));f=Array.pack(v)
    assert np.array_equal(f.unpack(),v)
    assert np.array_equal(f.words()!=0,v!=0)
    for x in (-2**130,-2**64,-2**63,-2**62,-2,0,1,2**62,2**63,2**100):
        assert Array.pack([x]).unpack().tolist()==[x]
    for b,d in ((1,10),(2,21)):
        acc=Array((5,d));ref=np.zeros((5,d),dtype=object)
        x0,y0,k0=map(indices,([3,0,4,6,0,1],[0,2,5,4,2,6],[0,1,0,2,3,3]))
        atom_accumulate(b,f,0,1,acc,x0,y0,k0)
        for u,w,k in zip(x0,y0,k0):
            x,y=v[0,u],v[1,w]
            if b==1:
                (aa,bb),mat=oddform();ref[k]+=(x[aa]*y[bb]-x[bb]*y[aa])@mat//2
            else:ref[k]+=x[pa]*y[pb]+x[pb]*y[pa]*off
        assert np.array_equal(acc.unpack(),ref)
        mat=rand((3,d,d));fm=Array.pack(mat);dst=Array((3,d))
        xx,zz=indices([3,0,3,2]),indices([2,0,1,2])
        matrix_accumulate(acc,fm,1,dst,xx,zz);want=np.zeros((3,d),dtype=object)
        for i,j in zip(xx,zz):want[j]+=ref[i]@mat[1]
        assert np.array_equal(dst.unpack(),want)
        m=rand((8,));mass=Array.pack(m);edges=Array((4,));tmp=Array((1,))
        ix,iy,im,iz=map(indices,([0,1,2,1],[2,0,3,2],[3,4,7,6],[0,3,0,3]))
        edge_accumulate(dst,acc,mass,edges,ix,iy,im,iz,tmp)
        target=np.zeros(4,dtype=object)
        for i,j,h,k in zip(ix,iy,im,iz):target[k]+=(want[i]@ref[j])*m[h]
        assert np.array_equal(edges.unpack(),target)
    print('All signed multi-limb packing, both orbit tensors, sparse matrix applications and repeated edge destinations agree over Z.',flush=True)
if __name__=='__main__':controls()

