"""Hash read-only inputs; fetch papers into memory only (never save PDFs)."""
from pathlib import Path
import hashlib, json, urllib.request, io
from datetime import datetime, timezone
ROOT=Path(__file__).resolve().parents[1]
PUBLIC=ROOT.parents[2]/'I8'
FIRST=ROOT.parent/'first-order'
PUBLIC_FILES=[
 '2-evidence/order-two-code/lower_descent/linearized_susy_fullspin.py',
 '2-evidence/order-two-code/lower_descent/cubic_descent_engine.py',
 '2-evidence/order-two-code/lower_descent/secondary_exact.py',
 '2-evidence/order-two-code/lower_descent/tensor_path_plan.py',
 '2-evidence/order-two-code/lower_descent/extended_cycle_patterns.py',
 '2-evidence/order-two-code/lower_descent/full_cubic_input.json',
 '2-evidence/order-two-code/lower_descent/full_weyl_input.json',
 '2-evidence/order-two-code/lower_descent/full_gradient_input.json',
 '1-papers/src/overview/main.tex',
 '1-papers/src/order-two/main.tex',
 '1-papers/src/order-two/appendices/superspace-theorem.tex',
 '1-papers/src/order-two/appendices/slots.tex',
 '1-papers/src/order-two/appendices/literature.tex',
 '1-papers/src/order-two/appendices/first-order.tex',
 '1-papers/src/order-two/appendices/leading-terms.tex',
 '1-papers/src/order-two/appendices/classical.tex',
 '1-papers/src/order-three/superspace.tex',
 '1-papers/src/order-three/onshell.tex',
 '1-papers/src/order-three/classification.tex',
 '2-evidence/CLAIMS.yaml',
 '2-evidence/audits/AUDIT-superspace.md',
 '2-evidence/provenance/collab/order3-onshell/N1-formulation.md',
 '2-evidence/order-two-code/lower_descent/k07_character_bounds.py',
 '2-evidence/order-two-code/lower_descent/k07_character_bounds.json',
 '2-evidence/order-two-code/lower_descent/replay_k07_exact.py',
 '2-evidence/order-two-code/lower_descent/k07_exact_replay.json',
 '2-evidence/order-two-code/lower_descent/k07_injectivity_certificate.json',
 '2-evidence/order-two-code/lower_descent/k07_F2rho_certificate.npz',
 '2-evidence/order-two-code/lower_descent/k07_Wrho_certificate.npz',
]
PAPERS=[('hep-th/0305129','hep-th-0305129'),('hep-th/0409107','hep-th-0409107'),
 ('hep-th/0407271','hep-th-0407271'),('1612.02021','1612.02021'),
 ('1303.6211','1303.6211'),('hep-th/0010167','hep-th-0010167')]
def record(path,kind,url=None):
    raw=path.read_bytes()
    return {'kind':kind,'path':str(path),'url':url,'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest()}
def main():
    records=[record(ROOT/'BRIEF.md','task'),record(FIRST/'FIRST-ORDER.md','read-only prior work')]
    for f in PUBLIC_FILES:
        p=PUBLIC/f
        if p.exists(): records.append(record(p,'read-only public release'))
    for ident,stem in PAPERS:
        records.append(record(FIRST/'inputs'/(stem+'.pdf'),'third-party PDF read in place','https://arxiv.org/pdf/'+ident))
    from pypdf import PdfReader
    for ident in ('hep-th/0110069','1001.0112','hep-th/0002245'):
        url='https://arxiv.org/pdf/'+ident
        raw=urllib.request.urlopen(url,timeout=60).read()
        reader=PdfReader(io.BytesIO(raw))
        records.append({'kind':'third-party PDF fetched into memory only','url':url,'bytes':len(raw),
                        'sha256':hashlib.sha256(raw).hexdigest(),'pages':len(reader.pages)})
        print(ident,len(raw),hashlib.sha256(raw).hexdigest())
    result={'created_utc':datetime.now(timezone.utc).isoformat(),'no_third_party_pdf_copied':True,'inputs':records}
    (ROOT/'certificates'/'input-manifest.json').write_text(json.dumps(result,indent=2)+'\n')
    print('hashed',len(records),'inputs')
if __name__=='__main__':main()

