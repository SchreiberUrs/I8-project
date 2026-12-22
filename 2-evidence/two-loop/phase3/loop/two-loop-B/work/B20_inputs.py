"""Freeze contemporaneous project texts and record primary paper hashes without retaining PDF files."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from urllib.request import Request,urlopen
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED
from B20_projectors import WORK,record

TRACK=WORK.parent
LOOP=TRACK.parent
ROOT=LOOP.parent
ZIP=WORK/'B20-comparison-inputs.zip'
INPUTS=(
 'loop/PROTOCOL.md',
 'loop/two-loop-D/work/THEORY-D1.md','loop/two-loop-D/outbox/REPORT-D-0001.md',
 'loop/two-loop-D/work/gr_identities.py','loop/two-loop-D/work/qed3_twoloop.py',
 'loop/two-loop-D/work/normal_wishart.py','loop/two-loop-D/outbox/NOTE-D-0002-1.md',
 'work/two-loop-strategy/TWO-LOOP-PROOFS.md','work/two-loop/gateA/handoffs/G1-category.md',
 'work/paper3/src/sec-setting.tex','work/paper3/src/sec-equation.tex',
 'work/audit-paper3-g3b/AUDIT-paper3-g3b.md','work/audit-paper3-g1/AUDIT-paper3-g1.md',
 'loop/two-loop-A/work/A0005-rules.md','loop/two-loop-A/outbox/REPORT-A-0005.md',
 'loop/two-loop-B/inbox/INSTR-B-0020.md','loop/two-loop-B/outbox/REPORT-B-0003.md',
 'loop/two-loop-B/outbox/REPORT-B-0010.md','loop/two-loop-B/outbox/REPORT-B-0019.md',
)
OLD={
 'https://arxiv.org/pdf/1606.08171v2':'966b5b5b0be92a69d51e44cefa18876c2ce56adb7e3242aef42f213756e9ef16',
 'https://arxiv.org/pdf/hep-ph/0503129v3':'d9ece0ebe6f58c1b977bc9cfb6d92951b0e73f2e1e5ba54aa4967e743a322415',
 'https://arxiv.org/pdf/hep-th/9802162v2':'33ce05e674af3264599514a2e835b4e502a64e1d5512133be67c6610c89f887c'}
NEW=('0901.2038v2','0806.4600v2','1112.1180v1')


def docs(verify):
    if not verify and not ZIP.exists():
        buf=BytesIO()
        with ZipFile(buf,'w') as z:
            for name in INPUTS:
                entry=ZipInfo(name,(2026,11,20,10,0,0));entry.compress_type=ZIP_DEFLATED
                z.writestr(entry,(ROOT/name).read_bytes())
        ZIP.write_bytes(buf.getvalue())
    with ZipFile(ZIP) as z:
        assert z.testzip() is None and z.namelist()==list(INPUTS)
        hashes={name:sha256(z.read(name)).hexdigest() for name in INPUTS}
        assert hashes['loop/two-loop-D/work/THEORY-D1.md']=='61b337f77addb9b7d92bc3e0724d0ca608a355c7c7ca214b4c8c7c056709454e'
        assert hashes['loop/two-loop-B/outbox/REPORT-B-0019.md']=='cf61d28bb9c8f7a080b31663347bbc823755265c9681675e82876b272c8603e6'
    q={'project_texts':hashes,'archive_sha256':sha256(ZIP.read_bytes()).hexdigest()}
    record('B20-comparison-inputs',q,verify)


def literature(fetch):
    archive=json.loads((LOOP/'two-loop-A/work/A0005-sources.json').read_bytes())
    out={k:{'sha256':v,'bytes':next(x['bytes'] for x in archive if x['url']==k and x['sha256']==v)} for k,v in OLD.items()}
    path=WORK/'B20-literature.json'
    if fetch:
        for arxiv in NEW:
            url='https://arxiv.org/pdf/'+arxiv
            digest=sha256();length=0
            with urlopen(Request(url,headers={'User-Agent':'I8 research bibliography'}),timeout=25) as response:
                if response.status!=200:raise RuntimeError((url,response.status))
                first=response.read(8192);assert first.startswith(b'%PDF-')
                digest.update(first);length+=len(first)
                while raw:=response.read(65536):
                    digest.update(raw);length+=len(raw)
            out[url]={'sha256':digest.hexdigest(),'bytes':length}
        record('B20-literature',out,False)
    else:
        saved=json.loads(path.read_bytes())
        assert all(saved[k]==v for k,v in out.items())
        assert sorted(saved)==sorted([*OLD,*('https://arxiv.org/pdf/'+n for n in NEW)])
        assert all(v['bytes']>20000 and len(v['sha256'])==64 for v in saved.values())


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');p.add_argument('--fetch',action='store_true')
    o=p.parse_args();docs(o.verify);literature(o.fetch)
    print('project texts',len(INPUTS),'primary papers',len(OLD)+len(NEW),sha256(ZIP.read_bytes()).hexdigest())

