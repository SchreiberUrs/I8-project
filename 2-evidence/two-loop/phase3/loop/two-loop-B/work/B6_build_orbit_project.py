"""Derive the FLINT-array implementation while retaining the checked valuation plan verbatim."""
from pathlib import Path
W=Path(__file__).parent
src=(W/'B6_Q_batch_project.py').read_text()
def edit(old,new):
    global src
    assert src.count(old)==1,old
    src=src.replace(old,new)
edit('from time import perf_counter','from time import perf_counter\nfrom B6_orbit_native import Array, atom_accumulate, matrix_accumulate, edge_accumulate')
edit('    for b in (1,2):','    features=Array.pack(feat);tmp=Array((1,))\n    for b in (1,2):')
a=src.index('        for t,D in enumerate(deg):')
e=src.index('        for j,(ids,fhas,uf) in jj.items():',a)
src=src[:a]+'''        mass_native=Array.pack(mass.T)
        for t,D in enumerate(deg):
            ix=np.flatnonzero(np.all((D>=av)&(D<=pcap),axis=1))
            z=Array((len(ix),dim))
            if len(ix):
                left,right=p0[ix],p1[ix]
                for i,h in J.dots[t]:
                    keep=np.flatnonzero(present[left,i]&present[right,h])
                    if len(keep):atom_accumulate(b,features,i,h,z,left[keep],right[keep],keep)
                live=np.flatnonzero(np.any(z.words()!=0,axis=1))
            else:live=np.array([],dtype=int)
            lookup=np.full(n0,-1,np.int32)
            lookup[ix[live]]=live
            atom.append(z);index.append(lookup)
'''+src[e:]
edit('            edge=np.zeros(len(ids),dtype=object)','            edge=Array((len(ids),));Fn=Array.pack(F)')
edit('left=np.zeros((len(use),dim),dtype=object)','left=Array((len(use),dim))')
edit('                    A=atom[a][nu[nz]]\n                    left[nz]+=X.prodconst(A,F[t]) if len(nz)*dim>120 else A@F[t]','                    matrix_accumulate(atom[a],Fn,t,left,nu[nz],nz)')
edit('actual=np.any(left!=0,axis=1)','actual=np.any(left.words()!=0,axis=1)')
a=src.index('                    who=live[nz];z=')
e=src.index('    norm=(',a)
src=src[:a]+'''                    who=live[nz]
                    edge_accumulate(left,atom[y],mass_native,edge,ll[nz],rhs[nz],im0[who]+e*len(mass),who,tmp)
            non=np.flatnonzero(edge.words()!=0)
            # The odd native tensor strips the common factor two from each of
            # its two antisymmetric atom tensors. Restore the product here.
            if len(non):raw[j,b]+=(4 if b==1 else 1)*(edge.unpack()[non]@cc[non])
        print('native exact orbit sector',b,len(rows),sum(z.shape[0] for z in atom),round(perf_counter()-start,2),flush=True)
'''+src[e:]
(W/'B6_Q_orbit_project.py').write_text(src)

