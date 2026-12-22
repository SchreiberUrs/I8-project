"""Pin primary sources. Run only to populate missing sources; replay is offline."""
import hashlib,json
from pathlib import Path
from urllib.request import Request,urlopen
from shutil import copyfile

HERE=Path(__file__).resolve().parent
MIRROR=HERE.parent/'audit-two-loop-strategy/literature'
SOURCES={
    'Green-Wen':('https://arxiv.org/pdf/1904.13394v2','Green-Wen.pdf'),
    'compact-box':('https://arxiv.org/pdf/hep-th/9707134v3','Russo-Tseytlin.pdf'),
    'two-loop-four-point':('https://arxiv.org/pdf/1405.6226v2','DGPR.pdf'),
    'three-loop-four-point':('https://arxiv.org/pdf/1308.6567v3','Gomez-Mafra.pdf'),
    'soft-backgrounds':('https://arxiv.org/pdf/1505.05861v2','Wang-Yin.pdf'),
    'six-point-numerators':('https://arxiv.org/pdf/2211.00638',None),
    'four-dimensional-sewing':('https://arxiv.org/pdf/1009.1643',None),
    'KLT-expansion':('https://arxiv.org/pdf/1205.1516v3',None),
    'soft-graviton':('https://arxiv.org/pdf/1404.4091',None),
    'chiral-splitting':('https://arxiv.org/pdf/hep-th/0501196',None),
    'general-genus-splitting':('https://arxiv.org/pdf/2203.09099',None),
    'five-dimensional-R-symmetry':('https://arxiv.org/pdf/hep-th/0412173',None),
}
MATRICES={n+'-disk-matrices.txt':'https://wwwth.mpp.mpg.de/members/stieberg/mzv/matrices/'+suffix
          for n,suffix in [('five','5ptz2z9'),('six','6ptP2P6')]}
def pin():
    folder=HERE/'sources'
    folder.mkdir(exist_ok=True)
    output={}
    for key,(url,existing) in SOURCES.items():
        p=folder/(key+'.pdf')
        if not p.exists():
            if existing and (MIRROR/existing).is_file():
                copyfile(MIRROR/existing,p)
            else:
                req=Request(url,headers={'User-Agent':'I8 research source verification'})
                with urlopen(req,timeout=30) as reply:payload=reply.read()
                if not payload.startswith(b'%PDF-'): raise ValueError(url)
                p.write_bytes(payload)
        raw=p.read_bytes()
        assert raw.startswith(b'%PDF-')
        output[str(p.relative_to(HERE)).replace('\\','/')]={'url':url,'sha256':hashlib.sha256(raw).hexdigest(),'bytes':len(raw)}
    for name,url in MATRICES.items():
        raw=(HERE/name).read_bytes()
        output[name]={'url':url,'sha256':hashlib.sha256(raw).hexdigest(),'bytes':len(raw)}
    (HERE/'source-hashes.json').write_text(json.dumps(output,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':pin()


