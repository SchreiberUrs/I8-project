"""Use the two-dimensional invariant residual after two full five-ray orbits to reduce template assignments."""
from finite_cluster_dictionary import *
def run(save):
    data=json.loads((ROOT/'five-ray-single-centers.json').read_bytes());table=json.loads((ROOT/'finite-cluster-dictionary.json').read_bytes())
    assert [r['total_rank'] for r in data['receipts']]==[1920,2923,2924,2925] and data['trivial_multiplicity']==4
    totals={};parts=[]
    for n in range(5,10):
        val=0
        for nn,k,clusters,num,perm,per,old in table['allocations']:
            if n!=nn or k!=5:continue
            cnt=(2*perm+2)*per
            val+=cnt;parts.append([n,clusters,perm,per,cnt])
        totals[n]=val
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'five-ray-single-centers.json',ROOT/'finite-cluster-dictionary.json')},counts=totals,partitions=parts)
    if save:(ROOT/'cluster-orbit-allocations.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(totals)
if __name__=='__main__':run('--save' in sys.argv)
