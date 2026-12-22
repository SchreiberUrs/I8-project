"""Read versioned primary sources in memory and emit an auditable URL/hash list.

No paper, image or extracted text is written by this program. "catalog" finds
the current versions. "check" refetches the exact versions in the frozen list.
For reading, "equations ID" lists numbered HTML equations, "find ID PATTERN"
prints matching paragraphs, and "pages ID N M" reads specified PDF pages.
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
from lxml import html
from pypdf import PdfReader


WORK = Path(__file__).resolve().parent
IDS = ("0912.1814", "1001.0112", "1212.5175", "1412.5983", "1506.07505",
       "hep-th/0609012", "hep-th/0201151", "hep-th/0408171", "1004.2692", "1009.5906",
       "1705.06316", "1804.06979", "1905.03737", "2212.13653", "2508.19744", "2508.19748",
       "hep-th/0203015", "0901.4661", "2304.12371", "1105.0127", "hep-th/0305129", "1612.02021",
       "2506.16391", "hep-th/0503075", "1703.05116", "hep-th/0211279", "0901.4860", "2111.01162", "1606.08171")
INDEX = WORK / "A0016-primary-sources.json"


def fetch(url):
    for attempt in range(3):
        try:
            request = Request(url, headers={"User-Agent": "I8 research primary-source verification/1.0"})
            with urlopen(request, timeout=32) as response:
                return response.read()
        except HTTPError as error:
            if error.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise
        except URLError:
            if attempt == 2:
                raise
        time.sleep(3 * (attempt + 1))


def current_record(identifier):
    document = html.fromstring(fetch("https://arxiv.org/abs/" + identifier).decode("utf-8"))
    history = document.xpath('string(//div[@class="submission-history"])')
    versions = re.findall(r"\[v(\d+)\]", history)
    version = identifier + "v" + str(max(map(int, versions)))
    url = "https://arxiv.org/pdf/" + version
    payload = fetch(url)
    assert payload.startswith(b"%PDF-")
    return dict(arxiv=version, title=document.xpath('string(//meta[@name="citation_title"]/@content)'),
                authors=document.xpath('//meta[@name="citation_author"]/@content'),
                doi=document.xpath('string(//meta[@name="citation_doi"]/@content)') or None,
                abs_url="https://arxiv.org/abs/" + version, pdf_url=url,
                pdf_sha256=sha256(payload).hexdigest(), pdf_bytes=len(payload),
                pdf_pages=len(PdfReader(BytesIO(payload)).pages))


def versioned(identifier):
    if re.search(r"v\d+$", identifier):
        return identifier
    if INDEX.is_file():
        for record in json.loads(INDEX.read_bytes()):
            if record["arxiv"].rsplit("v", 1)[0] == identifier:
                return record["arxiv"]
    return identifier


def html_rows(identifier):
    document = html.fromstring(fetch("https://arxiv.org/html/" + versioned(identifier)).decode("utf-8"))
    for node in document.xpath("//math[@alttext]"):
        replacement = html.Element("span")
        replacement.text = " " + node.get("alttext") + " "
        replacement.tail = node.tail
        node.getparent().replace(node, replacement)
    for node in document.xpath("//h2|//h3|//h4|//p[contains(@class,'ltx_p')]|//table[contains(@class,'ltx_equation')]"):
        if any(p.tag == "table" and "ltx_equation" in p.get("class", "") for p in node.iterancestors()):
            continue
        content = " ".join(node.text_content().split())
        if content:
            yield node.tag, node.get("id") or node.getparent().get("id") or "", content


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("catalog", "check", "equations", "find", "pages"))
    parser.add_argument("arguments", nargs="*")
    args = parser.parse_args()
    if args.mode == "catalog":
        records = []
        for identifier in args.arguments or IDS:
            records.append(current_record(identifier))
            time.sleep(2)
        print(json.dumps(records, indent=2, ensure_ascii=False))
    elif args.mode == "check":
        records = json.loads(INDEX.read_bytes())
        results = {}
        for record in records:
            payload = fetch(record["pdf_url"])
            assert len(payload) == record["pdf_bytes"]
            assert sha256(payload).hexdigest() == record["pdf_sha256"], record["arxiv"]
            results[record["arxiv"]] = record["pdf_sha256"]
            time.sleep(2)
        print(json.dumps(results, indent=2))
    elif args.mode == "pages":
        identifier, *numbers = args.arguments
        payload = fetch("https://arxiv.org/pdf/" + versioned(identifier))
        reader = PdfReader(BytesIO(payload))
        for number in map(int, numbers):
            print("PDF PAGE", number)
            print(reader.pages[number-1].extract_text(extraction_mode="layout"))
    else:
        identifier, *tests = args.arguments
        pattern = re.compile(" ".join(tests), re.I) if tests else None
        for tag, locator, content in html_rows(identifier):
            if args.mode == "equations" and tag != "table":
                continue
            if pattern and not pattern.search(content):
                continue
            print(locator, content)


if __name__ == "__main__":
    main()

