"""Hash versioned primary-source PDFs in memory, without saving them."""
from concurrent.futures import ThreadPoolExecutor
import json
from A0004_sources import fetch

ids=['1606.08171v2','0801.2385v1','0907.2276v2','hep-ph/0503129v3','hep-th/9802162v2']
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        print(json.dumps(list(pool.map(fetch,ids)),indent=2))
