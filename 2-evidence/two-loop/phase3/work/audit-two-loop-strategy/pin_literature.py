"""Pin primary sources used in the audit. Sequential public downloads. No external writes.

Run python -B pin_literature.py online to populate literature/. Existing PDF files
are kept. audit_replay.py records and checks their content digests for offline use.
"""
from pathlib import Path
from urllib.request import Request, urlopen
import hashlib

HERE = Path(__file__).resolve().parent
ARXIV = {
    "GGV": "hep-th/9706175v2",
    "GKV": "hep-th/9910055v3",
    "Russo-Tseytlin": "hep-th/9707134v3",
    "Bern-et-al": "hep-th/9802162v2",
    "DHP": "hep-th/0503180v1",
    "Gomez-Mafra": "1308.6567v3",
    "DGPR": "1405.6226v2",
    "Sen": "1609.00459v1",
    "Mamade-Zwiebach": "2506.00120v2",
    "Wang-Yin": "1505.05861v2",
    "Green-Wen": "1904.13394v2",
    "Kunitomo-Sugimoto": "1911.04103v2",
    "Vafa-Witten": "hep-th/9505053v1",
    "Liu-Minasian": "1304.3137v1",
    "Movshev": "1105.0127v3",
    "Hahner-Saberi": "2304.12371v2",
    "Grana-Orsi": "1105.4855v1",
    "Kallosh-Soroush": "0802.4106v2",
    "Landsberg-Manivel": "math/0203241v2",
    "Michishita": "1606.08171v2",
}
SOURCES = {k: "https://arxiv.org/pdf/" + v for k, v in ARXIV.items()}
SOURCES["Zagier"] = "https://people.mpim-bonn.mpg.de/zagier/files/rankin-selberg/fulltext.pdf"


def main():
    root = HERE / "literature"
    root.mkdir(exist_ok=True)
    for key, url in SOURCES.items():
        target = root / (key + ".pdf")
        if target.exists():
            data = target.read_bytes()
        else:
            request = Request(url, headers={"User-Agent": "Independent I8 research audit / primary source verification"})
            with urlopen(request, timeout=45) as stream:
                data = stream.read()
            if not data.startswith(b"%PDF-"):
                raise ValueError(f"Expected a PDF at {url}")
            target.write_bytes(data)
        print(hashlib.sha256(data).hexdigest(), key, len(data), url, flush=True)


if __name__ == "__main__":
    main()
