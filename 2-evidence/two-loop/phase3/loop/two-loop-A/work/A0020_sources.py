"""Fingerprint the cited sources without storing copies of their documents."""
from hashlib import sha256
from urllib.request import Request,urlopen
import json
from A0013_angular_transfer import controls
def main():
    controls()
    entries=[
      ('Bott: Homogeneous Vector Bundles','https://doi.org/10.2307/1969996','https://api.crossref.org/works/10.2307/1969996','Crossref bibliographic record'),
      ('Akin, Buchsbaum, Weyman: Schur Functors and Schur Complexes','https://doi.org/10.1016/0001-8708(82)90039-1','https://cdn.prod.website-files.com/69c19dc391eb37d617c813ce/69cc3be3405f5e9e171b7db4_JW%231_Schur.pdf','author PDF'),
      ('Fuchs, Ray, Schellekens, Schweigert: Twining characters and orbit Lie algebras','https://arxiv.org/abs/hep-th/9612060','https://arxiv.org/pdf/hep-th/9612060','arXiv PDF')]
    out=[]
    for title,citation,url,kind in entries:
        request=Request(url,headers={'User-Agent':'I8-research-source-check/1.0'})
        with urlopen(request,timeout=20) as response:
            data=response.read(32768);assert data.startswith(b'%PDF') if 'PDF' in kind else data[:1]==b'{'
            h=sha256();n=0
            while data:
                h.update(data);n+=len(data);data=response.read(32768)
        out.append(dict(title=title,citation_url=citation,checked_url=url,representation=kind,bytes=n,sha256=h.hexdigest()))
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
