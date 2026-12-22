"""Isolate which single raised slot sees the final undetected one-origin direction."""
from B6_one_origin_corners import W,evaluate,Path,json,sha256,fmpz_mat
def run():
    old=json.loads((W/'B6-one-origin-exact-orders.json').read_bytes());K=fmpz_mat(old['kernel']).transpose()
    h=json.loads((W/'B6-higher-3111-determining.json').read_bytes());U=fmpz_mat(h['invisible_kernel']).transpose()
    ws=json.loads((W/'B5-one-soft-hook.json').read_bytes())['words']
    flags=json.loads((W/'B7-hard-flags.json').read_bytes());results={}
    oldmap=fmpz_mat([[int(x) for x in row] for row in old['on_kernel']]+[[int(x) for x in row] for row in h['values']]);assert oldmap.rank()==6 and not any(oldmap*U)
    u=(K*U).tolist();test=[j for j,r in enumerate(u) if r[0]];subset=[ws[j] for j in test]
    for raised,cap in [(0,(1,2,4)),(1,(1,3,3)),(2,(2,2,3))]:
        values=[]
        for cov in flags[f'3210/{raised}']['flags']:
            rays=[(b,-a) for a,b in cov];aux=((1,0,0),(0,1,0))
            r=evaluate(subset,cap,rays,aux,1009);q=sum(v*int(u[j][0]) for v,j in zip(r,test))%1009
            if not q:continue
            r=evaluate(ws,cap,rays,aux);row=fmpz_mat([r])*K;v=(row*U)[0,0];assert int(v)%1009==q and v
            assert fmpz_mat(oldmap.tolist()+row.tolist()).rank()==7
            values.append(dict(covectors=cov,rays=rays,cap=cap,auxiliary_rows=aux,tableau_row=list(map(str,r)),kernel_row=list(map(str,row.tolist()[0])),value=str(v),residue=q));break
        results[str(raised)]=values;print('raised',raised,[(v['covectors'],v['value']) for v in values],flush=True)
        if values and raised==0:break
    paths=[Path(__file__),W/'B7-hard-flags.json',W/'B6-one-origin-exact-orders.json',W/'B6-higher-3111-determining.json',W/'B5-one-soft-hook.json',W/'B6_one_origin_corners.py']
    out=W/'B7-last-one-origin.json';out.write_text(json.dumps(dict(tests=results,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in paths}),indent=1)+'\n')
    print(sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
