"""Freeze the numeric A22 NOTE 2 inputs and certify the local adaptation of its labelled-path engine."""
from functools import cache
from hashlib import sha256
from io import BytesIO
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED
import argparse
import json

from B18_flags import WORK,publish
from B19_price import A

ARCH=WORK/'B19-a22-inputs.zip'
NAMES=('A0022Flow.cs','A0022-price-joint1.json','A0022-all-normal-outer.json','A0022-all-normal-merge.json',
       'A0022-joint-first.json','A0022-support.json')
PARENT='cb4a7cfd67fa6dff35932495dab31a248a724be3909fb266b7eed9651729dc12'


@cache
def frozen(name):
    with ZipFile(ARCH) as z:return json.loads(z.read(name+'.json'))


def verify_adaptation(parent):
    own=(WORK/'B19HardJoint.cs').read_text(encoding='utf-8')
    s=parent.decode('utf-8-sig').replace('\r\n','\n')
    changes=[
        ('class A22Flow {',own[own.index('// Track B extends'):own.index('    const string Species')].rstrip('\n')),
        ('return a+","+b+","+c+","+q[m,0]','return KnownAxes(m)+","+a+","+b+","+c+","+q[m,0]'),
        ('if(Fits(q[m,0]+A[i][0]','if(FitsAt(m,q[m,0]+A[i][0]'),
        ('if(Fits(q[m,0]+x[0]','if(FitsAt(m,q[m,0]+x[0]'),
        ('k=t.Length-5;if(k<1||k>3)throw new Exception("axis count");',
         'visibleAxes=int.Parse(t[5]);hardMask=int.Parse(t[6]);k=t.Length-7;\n            if(k!=3||visibleAxes<1||visibleAxes>3)throw new Exception("axis count");'),
        ('var weights=t.Skip(5)','var weights=t.Skip(7)')]
    for src,dest in changes:
        assert s.count(src)==1
        s=s.replace(src,dest)
    assert s==own
    assert 'return Fits(x,k0>=2?y:0,k0>=3?z:0,derivatives);' in s
    assert 'return (labels & ~hardMask)==0 ? 3 : visibleAxes;' in s


def compute(verify):
    if not ARCH.is_file():
        assert not verify
        out=BytesIO()
        with ZipFile(out,'w') as z:
            for name in NAMES:
                z.writestr(ZipInfo(name,(1980,1,1,0,0,0)),(A/name).read_bytes(),compress_type=ZIP_DEFLATED,compresslevel=6)
        ARCH.write_bytes(out.getvalue())
    with ZipFile(ARCH) as z:
        assert z.namelist()==list(NAMES);hashes={k:sha256(z.read(k)).hexdigest() for k in NAMES}
        assert hashes[NAMES[0]]==PARENT;verify_adaptation(z.read(NAMES[0]))
    assert frozen('A0022-support')['rank_bins']==[1880990,753503,287810,265256,4483]
    return dict(frozen_input_sha256=hashes,archive_sha256=sha256(ARCH.read_bytes()).hexdigest(),
                reference_angular_seconds=frozen('A0022-price-joint1')['models']['angular']['seconds'])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=compute(v.verify);publish('B19-a22-inputs.json',z,v.verify);print(z['archive_sha256'])
