"""Finite test of Q1: F*(partial F)*rho -> F*(partial F)^2.

Independent character bounds are 110 in the domain and 88 in the target.
A rank-88 image would prove surjectivity. Smaller sampled ranks do not
prove the rank is smaller. The stored image is 12Q1 to clear denominators.
"""
import cubic_descent_engine as c
from check_generator_gradient_defect import gradient, H12s
from sixform_cubic_gauge_probe import contract
import numpy as np
from pathlib import Path
import json, time, sys
from contraction_graphs import graphs

root=Path(__file__).parent;e=c.e;x=c.x;prime=2147483629

def insert(v,basis):
    v=v%prime
    for p,b in basis:
        if v[p]:v=(v-int(v[p])*b)%prime
    nz=np.flatnonzero(v)
    if not len(nz):return False
    p=int(nz[0]);basis.append((p,v*pow(int(v[p]),-1,prime)%prime));return True

def inputs():
    path=root/'gradient_scalar_gauge_inputs.npz'
    if path.exists():return np.load(path)
    FF=[];DD=[];RR=[];QQ=[];H=H12s()
    for i in range(120):
        seed=35000+3*i;f=np.random.default_rng(seed).integers(-1,2,330)
        df=gradient(seed+1);rho=c.fermion(seed+2)
        qr=np.einsum('aj,bjk->abk',df,H,optimize=True);qr=-qr+qr.swapaxes(0,1)
        FF.append(c.flux(f));DD.append([c.flux(v) for v in df]);RR.append(rho);QQ.append(qr)
    np.savez_compressed(path,F=FF,DF=DD,rho=RR,Qrho12=QQ)
    return np.load(path)

def pattern(family,rng):
    degrees=list(family)+[2,4,1,4]
    for _ in range(50):
        stubs=[i for i,v in enumerate(degrees) for j in range(v)];rng.shuffle(stubs);edges=[]
        while stubs:
            i=stubs.pop();choices=[j for j,k in enumerate(stubs) if i!=k and {i,k}!={4,5}]
            if not choices:break
            j=int(rng.choice(choices));edges.append(tuple(sorted((i,stubs.pop(j)))))
        if stubs or len(edges)*2!=sum(degrees):continue
        labs=['']*6
        for j,(i,k) in enumerate(sorted(edges)):
            ch=chr(97+j);labs[i]+=ch;labs[k]+=ch
        return {'family':list(family),'blocks':labs}

def main():
    start=time.time();limit=float(sys.argv[1]) if len(sys.argv)>1 and not sys.argv[1].startswith('--') else 480
    data=inputs();F=data['F'];DF=data['DF'];R=data['rho'];QR=data['Qrho12']
    B={p:c.bilinear_value(p) for p in [2,5,6]};M={};QM={}
    def evaluate(item,rho,cache):
        p,r=item['family'];u,g,h,f,j,k=item['blocks']
        if r>=4:
            labs=[u,g+'I','D'+h+'I','D'+f,'D'+j+k]
            ar=[B[p],c.gamma_row(r),rho,F,DF]
        else:
            if r not in cache:cache[r]=np.einsum('...i,Dabi->D...ab',c.gamma_row(r),rho,optimize=True)
            labs=[u,'D'+g+h,'D'+f,'D'+j+k];ar=[B[p],cache[r],F,DF]
        try:
            return contract(labs,ar,out='D')
        except ValueError:
            # A batch-memory refusal is not a zero tensor. Smaller batches
            # can admit contraction paths that the full sample set cannot.
            chunks=[]
            for lo in range(0,len(rho),8):
                aa=[v[lo:lo+8] if lab.startswith('D') else v for lab,v in zip(labs,ar)]
                try:chunks.append(contract(labs,aa,out='D'))
                except ValueError:
                    small=[]
                    for j in range(min(8,len(rho)-lo)):
                        bb=[v[j:j+1] if lab.startswith('D') else v for lab,v in zip(labs,aa)]
                        small.append(contract(labs,bb,out='D'))
                    chunks.append(np.concatenate(small))
            return np.concatenate(chunks)
    if '--replay' in sys.argv:
        meta=json.loads((root/'gradient_scalar_gauge_probe.json').read_text())
        saved=np.load(root/'gradient_scalar_gauge_probe.npz');db=[];ib=[]
        for i,item in enumerate(meta['patterns']):
            v=evaluate(item,R,M);q=evaluate(item,QR,QM)
            assert np.array_equal(v,saved['values'][i])
            assert np.array_equal(q,saved['images'][i])
            insert(v,db);insert(q,ib)
        qr_pairs=np.array([[v[a,b] for a,b in e.pairs] for v in QR]).reshape(len(QR),1760)
        assert not np.any(e.T@qr_pairs.T)
        assert not np.any(e.Q@qr_pairs.T)
        assert (len(db),len(ib))==(meta['domain_rank'],meta['image_rank'])
        report={'status':'PASS','domain_columns':len(db),'image_rank':len(ib),
                'seconds':time.time()-start,'maximum_bound':x.maximum_bound,
                'scope':'Reproduces the saved lower rank witnesses. Completeness requires the independent character bounds.'}
        (root/'gradient_scalar_gauge_replay.json').write_text(json.dumps(report,indent=2))
        print(report,flush=True)
        return
    domain=[];image=[];patterns=[];values=[];images=[];seen=set();previous_bound=0
    meta_path=root/'gradient_scalar_gauge_probe.json'
    if meta_path.exists():
        old=json.loads(meta_path.read_text());stored=np.load(meta_path.with_suffix('.npz'))
        patterns=old['patterns'];values=list(stored['values']);images=list(stored['images'])
        previous_bound=old['maximum_bound']
        for item,v,q in zip(patterns,values,images):
            assert insert(v,domain)
            insert(q,image);seen.add(json.dumps(item))
    rng=np.random.default_rng(36000+len(domain))
    families=[(2,1),(2,3),(5,0),(5,2),(6,1),(6,3),(5,4),(2,5),(6,5)]
    def save(trial):
        rep={'status':'SURJECTIVE' if len(image)==88 else 'PARTIAL_SEARCH',
             'domain_dimension_bound':110,'target_dimension_bound':88,
             'domain_rank':len(domain),'image_rank':len(image),'patterns':patterns,
             'prime':prime,'image_pivot_rows':[p for p,b in image],
             'seconds':time.time()-start,'trial':trial,'maximum_bound':max(previous_bound,x.maximum_bound),
             'normalization':'Images are 12Q1; multiplying by12 does not change rank over Q.',
             'scope':__doc__}
        (root/'gradient_scalar_gauge_probe.json').write_text(json.dumps(rep,indent=2))
        np.savez_compressed(root/'gradient_scalar_gauge_probe.npz',values=values,images=images)
    exhaustive='--exhaustive' in sys.argv
    if exhaustive:
        items=[{'family':[p,r],'blocks':labs} for p,r in families
               for labs in graphs([p,r,2,4,1,4],[(4,5)])]
        rng.shuffle(items)
    refused=[];evaluated=0
    for trial in range(len(items) if exhaustive else 100000):
        if time.time()-start>limit:break
        item=items[trial] if exhaustive else pattern(families[trial%len(families)],rng)
        if item is None:continue
        key=json.dumps(item)
        if key in seen:continue
        seen.add(key)
        try:v=evaluate(item,R,M)
        except ValueError as exc:
            refused.append({'pattern':item,'reason':str(exc)});continue
        evaluated+=1
        # A dependent domain evaluation need not be an identity until the
        # complete dimension is reached. Use only independent columns;
        # this cannot create a false lower bound on the image rank.
        if insert(v,domain):
            try:q=evaluate(item,QR,QM)
            except ValueError:
                domain.pop();continue
            patterns.append(item);values.append(v);images.append(q);insert(q,image)
            assert len(domain)<=110 and len(image)<=88
            if len(domain)%5==0 or len(image)==88:
                save(trial);print('domain',len(domain),'image',len(image),'seconds',time.time()-start,flush=True)
            if len(image)==88 or len(domain)==110:break
    save(trial);print('FINISHED',len(domain),len(image),'seconds',time.time()-start,flush=True)
    if exhaustive:
        (root/'gradient_scalar_graph_audit.json').write_text(json.dumps({
            'total_graphs':len(items),'last_trial':trial,'evaluated':evaluated,
            'refused_count':len(refused),'refused':refused,
            'domain_rank':len(domain),'image_rank':len(image),
            'complete_enumeration':trial==len(items)-1},indent=2))

if __name__=='__main__':main()
