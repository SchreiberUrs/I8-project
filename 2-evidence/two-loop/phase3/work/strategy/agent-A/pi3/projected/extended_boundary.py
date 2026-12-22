"""Three disjoint form-pair determinants, two one-form determinants, a pivot
determinant, and a momentum determinant. Projected boundary on the public fixture.
The symbol and the eight-state reduction are defined in REPORT-projected.md.
"""
from itertools import combinations, permutations
from math import prod
import json,random,sys,time
import numpy as np
import absolute_boundary as ab
from project_rows import kernel,mod
P=ab.P
V=ab.PERMS.T
def prepare_basis(h,a,i):
    other=[j for j in range(8) if j!=i];k=np.vstack([h[other],-h[other].sum(axis=0)])
    tri=list(combinations(range(8),3))
    cf=np.array([ab.det(ab.E,*k[list(t)]) for t in tri],dtype=np.int64)
    idx3=np.zeros((8,)*3,dtype=np.int64);idx4=np.zeros((8,)*4,dtype=np.int64)
    for t in permutations(range(8),3):
        sign=(-1)**sum(x>y for ix,x in enumerate(t) for y in t[ix+1:])
        idx3[t]=sign*(1+tri.index(tuple(sorted(t))))
    for t in permutations(range(8),4):idx4[t]=ab.det(*k[list(t)])
    # Positive indices are ordinary polarizations, negative ones the distinguished
    # polarization contracted after the two trace orientations have been combined.
    pair=np.zeros((8,8),dtype=np.int64);single=np.zeros((8,8,8),dtype=np.int64)
    ordinary=[np.zeros(262,dtype=np.int64)];special=[np.zeros((len(tri),262),dtype=np.int64)]
    b=a[:,i]@cf.T
    hv=h[i]@cf.T
    val=b[:,:,None]*h[i] - hv[None,:,None]*a[:,i,None,:]  # row, triple, component
    def save(f):
        if f.ndim==1:
            ordinary.append(f%P)
            return len(ordinary)-1
        special.append(f.T%P)
        return 1-len(special)
    for x,y in combinations(range(8),2):
        if y==7:q=ab.det(k[7],val,k[x],a[:,other[x],None,:])
        else:q=ab.det(k[x],a[:,other[x]],k[y],a[:,other[y]])
        pair[x,y]=pair[y,x]=save(q)
    for x in range(8):
        for y,z in combinations(range(8),2):
            if x in (y,z):continue
            av=val if x==7 else a[:,other[x]]
            single[x,y,z]=save(ab.det(k[x],av,k[y],k[z]))
    return pair,single,idx3,idx4,np.array(ordinary),np.array(special)
def column(word,preps):
    s,t,trip,quad=word
    first,second=(np.sort(V[list(jj)],axis=0) for jj in (s,t))
    bsign=np.sign(V[s[1]]-V[s[0]])*np.sign(V[t[1]]-V[t[0]])
    result=np.zeros(262,dtype=np.int64)
    for pair,single,id3,id4,ordinary,special in preps:
        j3=id3[tuple(V[x] for x in trip)]
        z=id4[tuple(V[x] for x in quad)]*bsign*np.sign(j3)
        fac=np.array([pair[V[0],V[1]],pair[V[2],V[3]],pair[V[4],V[5]],single[V[6],first[0],first[1]],single[V[7],second[0],second[1]]])
        live=(z!=0)&(fac!=0).all(axis=0)
        if not live.any():continue
        args=np.column_stack([np.sort(fac[:,live],axis=0).T,abs(j3[live])-1])
        rows,inv=np.unique(args,axis=0,return_inverse=True)
        weights=np.zeros(len(rows),dtype=np.int64);np.add.at(weights,inv,z[live])
        rows,weights=rows[weights!=0],weights[weights!=0]%P
        for j in range(0,len(rows),400):
            f=rows[j:j+400];v=special[-f[:,0],f[:,5]]*weights[j:j+400,None]%P
            for n in range(1,5):v=(v*ordinary[f[:,n]])%P
            result=(result+v.sum(axis=0))%P
    return result*pow(2,-1,P)%P
def main():
    start=time.process_time();fixed,h,a,cov,check=ab.load()
    prep=[prepare_basis(h,a,i) for i in range(8)]
    pdoc=json.loads((ab.HERE/("projection-"+str(P)+".json")).read_text())
    import gzip,zipfile
    with zipfile.ZipFile(ab.D9.parents[2]/"order3-centered-separation/order3-centered-separation.zip") as z:
        aff=json.loads(gzip.decompress(z.read("morning-affine-tests.json.gz")))["rows"]
    L=np.array([[int(x)%P for x in line["coeff"]] for line in aff])
    lift=np.array([[mod(x) for x in line] for line in fixed["primitive_upper_columns"]])
    rows=kernel(lift.T)[1]@L%P
    image=np.array(pdoc["basis_columns_on_rows"])
    rng=random.Random(235053);winners=[];n=0
    for n in range(int(sys.argv[2])):
        word=[sorted(rng.sample([i for i in range(8) if i!=6],2)),sorted(rng.sample(range(7),2)),sorted(rng.sample(range(8),3)),sorted(rng.sample(range(8),4))]
        col=column(word,prep);projected=rows@col%P
        aug=np.column_stack([image,projected]);piv,_=kernel(aug)
        if len(piv)>image.shape[1]:
            image=aug
            winners.append(dict(index=n,word=word,source_row=int(cov@col%P),column=col.tolist(),projected=projected.tolist()))
            print("word",n,"rank",len(piv),"cpu seconds",round(time.process_time()-start,2),flush=True)
            doc=dict(prime=P,seed_rank=pdoc["projected_rank"],rank=len(piv),last=n,source=check,entries=winners)
            (ab.HERE/("extended-"+str(P)+".json")).write_text(json.dumps(doc,separators=(",",":"))+"\n",encoding="ascii")
        if image.shape[1]==32:break
    print("tried",n+1,"rank",image.shape[1],"rank with source",len(kernel(np.column_stack([image,pdoc["source_on_rows"]]))[0]),"cpu",round(time.process_time()-start,2),flush=True)
if __name__=="__main__":main()
