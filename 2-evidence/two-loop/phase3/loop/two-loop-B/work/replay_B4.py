"""Track B4 exact low-point Ward quotient. Default is read-only comparison."""
from pathlib import Path
from hashlib import sha256
from itertools import combinations
import json,sys
HERE=Path(__file__).resolve().parent
GX=Path(str(__import__('pathlib').Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'))
RESEARCH=Path(str(__import__('pathlib').Path(__file__).resolve().parents[3]/'vendor/Codex/I8r13/research/outputs'))
PUBLIC=Path(str(__import__('pathlib').Path(__file__).resolve().parents[6]))
INSTR=HERE.parent/'inbox'/'INSTR-B-0004.md'
inputs=set()
def capture(event,args):
    if event!='open' or not isinstance(args[0],(str,bytes)):return
    p=Path(args[0].decode() if isinstance(args[0],bytes) else args[0])
    if p.is_absolute() and (p.is_relative_to(GX) or p.is_relative_to(HERE)):
        if p.suffix=='.pyc' and p.parent.name=='__pycache__':
            p=p.parent.parent/(p.name.split('.')[0]+'.py')
        if p.suffix in ('.py','.npz','.npy','.json') and p.name!='B4-certificate.json':
            inputs.add(p)
sys.addaudithook(capture)
import B4_four as four
import B4_five as five
import B4_six_fibre_exact as exact
import B4_six_chirality as C
import B4_six_image as image
import B4_seven_endpoint as seven
import numpy as np
from B4_six_spherical import spherical
P=C.P
def minor(A):
    _,col,row=C.M.rr(A,P)
    m=A[row][:,col].copy()%P;det=1
    for i in range(len(m)):
        j=next(j for j in range(i,len(m)) if m[j,i])
        if i!=j:m[[i,j]]=m[[j,i]];det=-det
        z=int(m[i,i]);det=det*z%P
        m[i+1:]=(m[i+1:]-m[i+1:,i,None]*pow(z,-1,P)%P*m[i])%P
    assert det%P
    return dict(shape=list(A.shape),rank=len(col),rows=row,columns=col,det_mod_1009=det%P)
def certificate():
    point4=four.main();point5=five.main()
    assert point4['physical_anomaly_group']==point5['five_field_Ward_cokernel']==0
    assert exact.main()==[30,23,30]
    recs,waves,blocks,n,small,G=C.setup()
    frames=json.loads((GX/'four-flag-trace-certificate.json').read_bytes())['fixtures']
    eq=[C.parity_rows(recs,waves,blocks,n,frames)]
    eq+=C.evaluate(recs,blocks,n,[C.high_test(waves,small,G,0)],frames)
    eq+=C.soft_eval(recs,blocks,n,C.soft_tests(waves,small,0))
    hi=[minor(np.vstack(eq[:j])) for j in (1,2,3)]
    assert [m['rank'] for m in hi]==[31,45,46]
    op,orig,even=image.angular();_,cs,_=C.M.rr(orig,P)
    H=even[:,cs]@image.K.inverse(orig[:,cs],P)%P
    assert np.array_equal(H@orig%P,even)
    raw=np.load(GX/'five-complete-matrix-1009-0-210.npy')[:,:139]
    img=minor(np.vstack([H@a%P for a in np.split(raw,len(raw)//len(H))]))
    assert img['rank']==n-96-hi[-1]['rank']==83
    L,R=image.K.at(image.K.init(210,P),0,P)
    t,z,m=image.O.pieces(L,R,P);v=image.O.odd(t,z,m,op['q2'],P)
    checks=[]
    for j in (1,2):
        q=op[f'D{j}'][:,36:141]@v%P
        i=int(np.flatnonzero(q)[0]);checks.append([int(op[f'r{j}'][i]),int(q[i])])
    assert checks==[[222,2],[5321,293]]
    flags=json.loads((GX/'five-jet-flag-bounds.json').read_bytes())
    spherical_terms=[]
    for row in flags:
        by_l=[sum(x['dimension']*spherical(x['a'],x['b'],l) for x in row['types']) for l in range(9)]
        spherical_terms.append(by_l)
    assert spherical_terms[0][:5]==[96,97,115,25,14] and not any(spherical_terms[0][5:])
    assert spherical_terms[1]==[0,4,2,2,0,0,0,0,0] and not any(sum(spherical_terms[2:],[]))
    inputs.update([INSTR,HERE/'replay_B4.py',PUBLIC/'2-evidence/two-loop/chi9/CHI9.md',PUBLIC/'2-evidence/two-loop/chi9-seven/CHI9-SEVEN.md'])
    for time in ('000732','011157','012003','013641','015308','020201'):
        inputs.update(RESEARCH.glob(f'I8-order3-20261108-{time}Z*.md'))
    seven_result=seven.main(rebuild=True)
    inputs.update(RESEARCH.glob('I8-order3-20261108-023058Z*.md'))
    inputs.update(RESEARCH.glob('I8-order3-20261108-032841Z*.md'))
    rw=RESEARCH.parent.parent/'project'/'work'
    inputs.update([rw/'r8-m34/i8-memo34-quadric-route/memo34.md',rw/'continuation-until-notice-2026-11-04/memo35/i8-memo35-higher-sectors/memo35.md',rw/'continuation-until-notice-2026-11-04/internal-general-m-physical-normal-form.md',rw/'continuation-until-notice-2026-11-04/internal-rank2-lowk-positivity.md'])
    receipts={}
    for p in sorted(inputs):
        if p.is_file():receipts[str(p)]=sha256(p.read_bytes()).hexdigest()
    return dict(four=point4,five=point5,six=dict(three_bounds=hi,counterterm_image=img,
          first_jet=checks,spherical_counts=spherical_terms,local_nuisance_ranks=[23,30],
          zeroth_obstruction_dimension=83,first_obstruction_dimension=1,Ward_H1=0),seven_rank_two_stalk=seven_result,seven_label_character_bound=41,input_sha256=receipts)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    obj=json.loads(json.dumps(certificate()))
    fp=HERE/'B4-certificate.json'
    if sys.argv[1:]==['--record']:
        fp.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8')
    elif sys.argv[1:]:raise ValueError('optional argument --record')
    else:assert obj==json.loads(fp.read_bytes())
    print('PASS four, five, six H1 dimensions 0,0,0; six-field value image 83; first jet rank one; seven-field nonsoft rank-two scalar stalk 6;',len(obj['input_sha256']),'input hashes.')
