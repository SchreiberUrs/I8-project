"""Version, bibliographic metadata and SHA-256 only. All PDF bytes stay in RAM."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import json
import sys
from A0016_sources import current_record,fetch,PdfReader

WORK=Path(__file__).resolve().parent
IDS=('hep-th/9310167','hep-th/9601124','hep-th/0606105','1008.1763','1606.08171','hep-th/9405109')
DOIS=('10.1103/PhysRevD.33.2801','10.1103/PhysRevD.33.2809')


def bibliographic(doi):
    url='https://api.crossref.org/works/'+doi
    d=json.loads(fetch(url))['message']
    record=dict(doi=d['DOI'],title=d['title'],journal=d['container-title'],volume=d['volume'],
                page=d['page'],author=[a['given']+' '+a['family'] for a in d['author']],
                published=d['published']['date-parts'],url='https://doi.org/'+doi,
                crossref_url=url)
    relevant=json.dumps(record,sort_keys=True,separators=(',',':')).encode()
    return dict(**record,metadata_sha256=sha256(relevant).hexdigest())


def main(check=False):
    if check:
        saved=json.loads((WORK/'A0018-primary-sources.json').read_bytes())
        result={}
        for row in saved['versioned_pdfs']:
            payload=fetch(row['pdf_url'])
            assert payload.startswith(b'%PDF-') and sha256(payload).hexdigest()==row['pdf_sha256']
            assert len(payload)==row['pdf_bytes'] and len(PdfReader(BytesIO(payload)).pages)==row['pdf_pages']
            result[row['arxiv']]=row['pdf_sha256']
        assert [bibliographic(i) for i in DOIS]==saved['diaz_bibliography']
        return dict(refetched_pdfs=result,stable_Diaz_metadata=[r['metadata_sha256'] for r in saved['diaz_bibliography']])
    return dict(versioned_pdfs=[current_record(i) for i in IDS],
                diaz_bibliography=[bibliographic(i) for i in DOIS],
                diaz_access='Publisher abstracts and bibliographic records; no full-text formula transcription. The formula-level CJS checks use the open sources above.')


if __name__=='__main__':print(json.dumps(main('check' in sys.argv[1:]),indent=2,ensure_ascii=False))
