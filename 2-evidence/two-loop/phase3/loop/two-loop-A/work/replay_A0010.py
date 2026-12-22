"""Verify immutable inputs, independently reconstruct soft reads and rerun
the exact certificates. --full recomputes every saved attachment in memory.
The replay makes no writes; run with Python -B."""
from pathlib import Path
from hashlib import sha256
import argparse,json,sys,os,subprocess
from A0006_benchmark import controls
W=Path(__file__).resolve().parent
def read(n):return json.loads((W/n).read_bytes())
def digest(p):
    h=sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()
def check_saved():
    from A0010_verify_matrix import main as verify,red,reconstruct,vandermonde,P
    from A0010_joint import main as joint
    import numpy as np
    a=verify();b=joint()
    assert a==read('A0010-matrix-final.json') or json.loads(json.dumps(a))==read('A0010-matrix-final.json')
    assert json.loads(json.dumps(b))==read('A0010-joint-final.json')
    for fi in range(2):
        z=read(f'A0010-3330-reference-{fi}.json');s=[]
        for j in range(3,7):
            its=sorted({int(k.split('-')[1]) for k in z['values'] if k.split('-')[0]==str(j)})
            v=[sum(np.array(z['values'][f'{j}-{th}-{i}'],dtype=np.int64) for i in range(7) if i!=j)*pow(th if j!=3 else 1,-1,P)%P for th in its]
            q=vandermonde([th*th for th in its],v,2 if j==3 else 0)
            assert q.tolist()==z['summary'][str(j)];s.append(q)
        a0,b0=z['flag'][0]
        q=sum(s)*pow(-b0*a0*(b0-a0),-1,P)%P
        assert q.tolist()==z['normalized_ordered']
        wall=read('A0010-topwall.json')[fi]
        assert (int(q[0]+q[1])+wall['normalized_oriented_mod_65537'])%P==(-36)%P
    return a['rank_lower_bound_over_Q'],b['global_rigid_and_lower_image_dimension_at_least']
def attachments():
    from A0010_chart import install
    from A0010_native import enable
    import A0010_matrix as M,A0010_gxexchange as G,A0010_modcut as cut
    import A0010_top3330 as T,A0010_topGX as top
    install();enable();count=0
    for f in range(4):
        z=read(f'A0010-3210-all-lower-flag{f}.json')
        e=read(f'A0010-3210-GX-exchange-{f}.json')
        for k,entry in z['values'].items():
            controls();j,th,i=map(int,k.split('-'));d=entry['direction']
            L,R,p=M.blocks(j,i,th,f,d)
            assert M.allcols(L,R,p).tolist()==entry['values'],('contact',f,k)
            count+=1
        for k,entry in e['values'].items():
            controls();j,th,i=map(int,k.split('-'));d=entry['direction']
            v,parts,n=G.pick(j,i,th,f,d)
            assert v==entry['values'] and json.loads(json.dumps(parts))==entry['parts'] and n==entry['analytic_size'],('exchange',f,k)
            count+=1
    cut.alpha={3:3,4:0,5:0,6:0}
    for f in range(2):
        z=read(f'A0010-3330-reference-{f}.json')
        for k,entry in z['values'].items():
            controls();j,th,i=map(int,k.split('-'));d=M.shortlist(j,th,f)
            v=T.one(j,i,th,d,f);e=top.exchange(j,i,th,f,d)
            assert [v[0],e,*v[1:]]==entry,('3330',f,k)
            count+=1
    return count
def main():
    args=argparse.ArgumentParser()
    args.add_argument('--full',action='store_true')
    args.add_argument('--fast',action='store_true')
    opts=args.parse_args();controls()
    m=read('A0010-certificate.json')
    for p,h in m['inputs'].items():assert digest(W/p)==h,p
    for p,h in m['receipts'].items():assert digest(W/p)==h,p
    ranks=check_saved();done=[]
    env=os.environ.copy();env.update(PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    for script,output,level in m['cases']:
        if opts.fast and level!='fast':continue
        controls();proc=subprocess.run([sys.executable,'-B','-X','utf8',str(W/script)],cwd=W,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        if proc.returncode:raise RuntimeError(proc.stderr.decode(errors='replace'))
        got=json.loads(proc.stdout);assert got==read(output),script
        done.append(script)
    from A0010_native import verify
    from A0010_ordered import check
    verify();check()
    count=attachments() if opts.full else 0
    return dict(source_hashes=len(m['inputs']),receipt_hashes=len(m['receipts']),recomputed=done,
                certified_rank_bounds=list(ranks),recomputed_attachments=count,status='passed')
if __name__=='__main__':print(json.dumps(main(),indent=2))

