"""Reconstruct the selected upper comparison blocks by exact ordinary rank-one tensors."""
from itertools import product, permutations
from math import gcd,lcm,prod
from time import process_time
import argparse,json,sys
from single_site_tensor import COST,read,DIMS,PAT,np,check_stop
from bench_b21_join import single_core
from flint import fmpq_mat as Mat,fmpq as Q,fmpz as Z

def eye(n):return Mat([[int(i==j) for j in range(n)] for i in range(n)])
def column(x):return Mat([[y] for y in x])
def col(M,j):return [M[i,j] for i in range(M.nrows())]
def row(M,i):return [M[i,j] for j in range(M.ncols())]
def unit(n,j):return [int(k==j) for k in range(n)]
def norm(v):
    v=[Q(x) for x in v];d=Z(1)
    for z in v:d=d.lcm(z.q)
    b=[z.p*(d//z.q) for z in v];g=Z(0)
    for x in b:g=g.gcd(x)
    assert g
    if next(x for x in b if x)<0:g=-g
    return [x//g for x in b],Q(g,d)

def pencil(A,B):
    """Use the last column of a rational companion matrix as one rank-one correction."""
    I=eye(3)
    for t in (0,1,-1,2):
        K=A+t*B
        if K.det():break
    else:return []
    M=K.inv()*B
    for v in [unit(3,j) for j in range(3)]+[[1,r,s] for r,s in product(range(4),repeat=2)]:
        v=column(v);w=M*v;u=M*w;C=Mat([[v[i,0],w[i,0],u[i,0]] for i in range(3)])
        if C.det():break
    else:return []
    J=Mat([[1,0,0],[0,1,-1],[-1,1,1]])
    G=C*J;L=K*G;R=G.inv()
    ret=[(col(L,i),row(R,i),[1-t*b,b]) for i,b in enumerate((0,1,-1))]
    # In the cyclic basis, the replacement last column (0,1,0) has eigenvalues 0,+1,-1.
    u=M*u-w
    if any(col(u,0)):ret.append((col(K*u,0),row(C.inv(),2),[-t,1]))
    return ret

def slice_rows(A,B):
    best=None
    for flip in (False,True):
        att=[]
        for j,M in enumerate((A,B)):
            for i in range(3):
                r=col(M,i) if flip else row(M,i)
                if any(r):att.append((r,unit(3,i),unit(2,j)) if flip else (unit(3,i),r,unit(2,j)))
        if best is None or len(att)<len(best):best=att
    for free in (0,1,2):
        shape=[3,3,2];fixed=[i for i in range(3) if i!=free];att=[]
        for a,b in product(*(range(shape[i]) for i in fixed)):
            p=[0]*3;p[fixed[0]]=a;p[fixed[1]]=b;v=[]
            for k in range(shape[free]):
                p[free]=k;v.append((A,B)[p[2]][p[0],p[1]])
            if any(v):
                z=[unit(n,h) for n,h in zip(shape,p)];z[free]=v;att.append(z)
        if len(att)<len(best):best=att
    return best

def main():
    ap=argparse.ArgumentParser();ap.add_argument('kind',choices=['line','pencil']);ap.add_argument('--version',type=int,default=0)
    z=ap.parse_args();single_core();check_stop();sys.set_int_max_str_digits(0);tic=process_time()
    src=f'block-upper-{z.kind}-{z.version}.json';rule=read(COST/src);terms=[];results=[];total_checks=0;maxbits=0
    for no,g in enumerate(rule['groups']):
        check_stop();W={tuple(map(int,np.unravel_index(int(k),DIMS))):Z(s) for k,s in g['weights'].items()}
        free=g['free'];base=g['fixed'];shape=[range(DIMS[i]) if x is None else [x] for i,x in enumerate(base)]
        if z.kind=='line':
            d=free[0];vec=[next((s for p,s in W.items() if p[d]==k),0) for k in range(3)];decom=[({d:vec},1)];method='line'
        else:
            d=g['short'];pair=g['pair'];shape[d]=pair;x,y=[j for j in free if j!=d]
            def M(k):
                def at(a,b):
                    p=base.copy();p[x]=a;p[y]=b;p[d]=pair[k];return W.get(tuple(p),Z(0))
                return Mat([[at(a,b) for b in range(3)] for a in range(3)])
            A,B=M(0),M(1);simple=slice_rows(A,B);cp=pencil(A,B)
            parts=cp if cp and len(cp)<len(simple) else simple;method='companion' if parts is cp else 'slices'
            decom=[]
            for a,b,c in parts:
                v=[0]*3
                for i,w in zip(pair,c):v[i]=w
                decom.append(({x:a,y:b,d:v},1))
        groupterms=[]
        for coord,scale in decom:
            vec=[];factor=Q(scale)
            for i,j in enumerate(base):
                v,f=norm(coord[i] if i in coord else unit(DIMS[i],j));vec.append(v);factor*=f
            groupterms.append((vec,factor))
        for p in product(*shape):
            got=sum(s*prod(b[j] for b,j in zip(v,p)) for v,s in groupterms)
            assert got==W.get(p,0),(no,p)
            total_checks+=1
        for v,f in groupterms:
            bits=max(abs(int(x)).bit_length() for b in v for x in b);maxbits=max(maxbits,bits)
            terms.append(dict(group=no,coords=[[hex(int(x)) for x in b] for b in v],scalar=[hex(int(f.p)),hex(int(f.q))]))
        results.append(dict(group=no,method=method,terms=len(groupterms),nonzero=len(W)))
        print(no,method,len(groupterms),'CPU',round(process_time()-tic,2),flush=True) if z.kind=='pencil' else None
    out=dict(source=src,verified_grid_cells=total_checks,groups=results,terms=terms,products=len(terms),nodes=280*len(terms),
             largest_basis_bits=maxbits,integer_encoding='signed hexadecimal in coords and scalar',cpu_s=process_time()-tic)
    check_stop();(COST/f'block-factors-{z.kind}-{z.version}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('verified strict products',len(terms),'nodes',out['nodes'],'largest basis bits',maxbits,'CPU',out['cpu_s'],flush=True)
if __name__=='__main__':main()
