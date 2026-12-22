"""Check the filtered upper bound using the undressed leading map and a single joint contact rank."""
from contextlib import redirect_stdout
from pathlib import Path
from io import StringIO
from hashlib import sha256
import json
import numpy as np
from B11_restore import det_mod
from B11_contacts import W,PROJ,CHI,digest
from B11_hook_reference import setup
def main():
    pp=W/'B11-value-rank-prior.json';pl=W/'B11-value-rank-later.json';pg=W/'B11-geometry.json'
    prior=json.loads(pp.read_bytes());later=json.loads(pl.read_bytes());geo=json.loads(pg.read_bytes())
    setup()
    import B5_fourspan_scalar as scalar
    with redirect_stdout(StringIO()) as out:k=scalar.main()
    assert k==38 and 'rank 19 33' in out.getvalue()
    r=k+prior['total']+later['total'];assert r==1446
    cert={};deps=[Path(__file__),pp,pl,pg,W/'B11_restore.py',W/'B11_value_rank.py',W/'B5_fourspan_scalar.py',W/'B11_true_contacts.py']
    for p in (1009,1013):
        f=W/f'B11-true-contacts-{p}.json';d=json.loads(f.read_bytes());binary=W/d['matrices']
        assert digest(binary)==d['matrices_sha256']
        depflags=CHI/'work/symmetric-contact-block'
        for row in d['integral_flags']:
            assert digest(depflags/row['source'])==row['source_sha256']
        mats=np.load(binary);rowvalues={}
        for key,b in d['blocks'].items():
            v=mats[key];s=v[b['rows']][:,b['columns']]
            assert b['rank_at_least']==len(s) and s.shape==(len(s),len(s)) and b['physical_spinor_degree']==24
            q=det_mod(s,p)
            assert q==b['minor_mod_p'] and q
            rowvalues[key]=[len(s),q]
        cert[str(p)]=rowvalues;deps.extend([f,binary])
    blocks={k:v[0] for k,v in cert['1009'].items()}
    assert blocks=={k:v[0] for k,v in cert['1013'].items()}==dict(scalar=19,alternating=126,historical=119,hook=228,square=161)
    c=sum(blocks.values());assert c==653
    y=geo['leading_high']+geo['leading_two']-r
    j=sum(geo['positive_raw_by_jet'])
    assert [y,j,y-c+j]==[1188,7,542]
    n9=PROJ/'work/note9-check'
    deps.extend([n9/'REPORT-note9.md',n9/'results/replay_cluster_five.log',n9/'results/replay_000.log',W.parent/'outbox/REPORT-B-0007.md'])
    dst=W/'B11-corrected-bound.json'
    dst.write_text(json.dumps(dict(route='direct undressed Gram descent; filter simultaneous leading physical outputs by high projection',
        ambient_high=403,ambient_angular_two=2231,rotation_on_high_zero_values=r,prior_scalar=k,prior_nonscalar=prior['ranks'],
        later_value_ranks=later['ranks'],positive_raw_ceiling=j,simultaneous_leading_outputs_at_most=y,
        no_contact_subtraction_bound=y+j,joint_contact_rank_lower=c,diagonal_blocks=cert,remaining_leading_ceiling=y-c,
        seven_field_upper=y-c+j,rigid_lower=5,lower_image_lower=5,after_all_lower_changes_upper=y-c+j-5,
        old_bounds={'1472':'numerical inequality re-derived; original right-inverse proof fails','756':'numerical inequality re-derived; old proof withdrawn',
          '102':'unproved','33':'unproved','13':'unproved'},single_gram_existence='open on the tested proof route',
        independent_geometric_inputs=['regular fixed-six-plane primitive','regular hard-pair local eleven-dimensional primitive',
          'five-plane section and Fourier parity upper estimates','successive Taylor and normality/Euler extension comparison'],
        inputs={p.name:digest(p) for p in deps}),indent=2)+'\n',encoding='utf-8')
    print(r,c,y,j,y-c+j,digest(dst),flush=True)
if __name__=='__main__':main()

