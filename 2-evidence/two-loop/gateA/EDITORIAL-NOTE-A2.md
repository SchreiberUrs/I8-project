# Editorial note on the Gate A2 files (20 November 2026)

Two files in this folder differ from the versions whose SHA-256 hashes are recorded in `A2-MANIFEST.json` and `A2-EXACT-RECEIPT.json`. Those two JSON files are kept unchanged as the original records.

| File | Hash recorded in the manifest/receipt | Current SHA-256 | Reason |
|---|---|---|---|
| `GATE-A2.md` | `ee1ebde2261f085e1fc9115dcdabd122fc6ca09f13e2c3a12ff93c59c68df615` | `153863c887aa50c03bd82c681118575511e5ffdaae2a194bf10d68ee5c428584` | Private local paths redacted at release (17 November 2026). |
| `REPLAY-GATE-A2.py` | `2a22478fba6e1f67d47afbdbccbc658680e4f0e56f9e416529ff3de43f7c84fb` | `8298c6dee6e4dc9d580d5cef63e6a19be61255b4f2d7e09a0d92b75af791bb84` | Paths redacted at release; on 20 November 2026 the location of the public certificate archive was made relative to the script (`PUBLIC=HERE.parents[1]/'order-three-code'/'certificates.zip'`), so that the replay runs on any platform and from any working directory. No computation was changed. |

**Replay check.** With the current files, `python -B REPLAY-GATE-A2.py --output <file in this folder>` reproduces `A2-EXACT-RECEIPT.json` exactly in every key except the recorded hash of `REPLAY-GATE-A2.py` itself (checked on 20 November 2026 on Linux, from a working directory outside the release folder). An independent audit of paper 3 (audit G3a) had found the same before the path change. Without `--output` the script prints the receipt without its two long integers.
