"""Stream primary sources into SHA-256 only. No PDFs are written."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from urllib.request import Request,urlopen

ids = ['hep-ph/0503129v3','hep-ph/9711266v1','2412.12270v2','hep-th/9609122v2',
       'hep-th/9603142v1','hep-th/9803205v1','hep-th/0305129v2','hep-th/9405109v2']

def fetch(ident):
    url='https://arxiv.org/pdf/'+ident
    with urlopen(Request(url,headers={'User-Agent':'research source hash/1.0'}),timeout=45) as f:
        head=f.read(5)
        assert head==b'%PDF-', (url,head)
        h=sha256(head)
        size=len(head)
        for data in iter(lambda:f.read(65536),b''):
            h.update(data)
            size+=len(data)
    return dict(url=url,bytes=size,sha256=h.hexdigest())

if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        print(json.dumps(list(pool.map(fetch,ids)),indent=2))
