import importlib.util, hashlib, glob, os, datetime
spec=importlib.util.spec_from_file_location('o','scripts/oldnew.py'); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
head=open('report_head.md').read()
# ---- Old/New section ----
L=["### 3.2 Old/New replacements","",
   "Each Old string was checked to occur **exactly once** in the snapshot copy and in the live file `work/paper3/src/`, and no New string is already present (`check_oldnew.py`, run on the device; output in `out/check_oldnew.txt`). The live files had the same SHA-256 as the snapshot when checked. The same pairs are machine-readable in `scripts/oldnew.py`.",""]
for e in m.OLDNEW:
    L+=[f"#### {e['id']} — `{e['file']}` — {e['where']}","",f"*Reason:* {e['why']}","","Old:","","```latex",e['old'],"```","","New:","","```latex",e['new'],"```",""]
oldnew="\n".join(L)
# ---- hashes section ----
H=["## 7. Input hashes","",
   "**Snapshot** (copied 20 Nov 2026 06:38Z from `loop/` and `work/paper3/` into `snapshot/`; `SNAPSHOT-sha256.txt`). The reports were frozen at these versions. Agents A and B were still running, and REPORT-A-0021 did not exist.","","```text"]
H+=open('/mnt/user-data/uploads/nLab materials/I8-workspace/work/audit-paper3-g4b/SNAPSHOT-sha256.txt').read().strip().splitlines()
H+=["```","","**Audit scripts and outputs** (SHA-256 at the time of writing):","","```text"]
for p in sorted(glob.glob('scripts/*.py'))+sorted(glob.glob('out/*.txt')):
    if os.path.basename(p)=='check_oldnew.txt': continue
    H.append(hashlib.sha256(open(p,'rb').read()).hexdigest()+"  "+p)
H+=["```","",
"**Local literature PDFs used** (read-only, from `work/audit-two-loop-strategy/literature/`; no PDFs were downloaded, because arXiv is blocked for direct download from both shells):","","```text",
"82dd7f5c7d12362837f4fa663a585f5551b6ef92a7dc4ae335c293160a7ac854  Hahner-Saberi.pdf (arXiv:2304.12371)",
"803d1aa096db1405adcb94fdf5470f280e5fb19e591368f4e5ad18874f328ca7  Movshev.pdf (arXiv:1105.0127v3)","```","",
"**arXiv texts read through WebFetch** (version identities as pinned in `loop/two-loop-A/work/A0016-primary-sources.json`; I could not rehash the PDFs myself): 1212.5175v2 (a9b623d1…), 1001.0112v1 (da008f69…), hep-th/0609012v2 (1591f5da…), hep-th/0201151v4 (04712555…), hep-th/0408171v3 (a0385e1b…), 1004.2692v4 (006ac754…), 1009.5906v1 (8809b345…), hep-th/0211279v1 (3f0896a6…), 2508.19744v2 (e3b38dc3…), 2508.19748v2 (a0a6a3a4…). Not in that catalogue: hep-th/9601124v1, hep-th/9310167v1, hep-th/0503075v1, 0801.0322v1.","",
"**Producers' replay manifests, as quoted in the reports** (not rerun here): A16 `a0d4c119b599ca0baab5a303c92105051d3901fe943447a21a93eee60f387585` (sources `c54b1e49…`); A17 `762e4ac9c7317bc57b8bc06a17b64d363e4989195f379ee49a741e23334348f3`; A18 `f5dc56ed3a55c6379f0dac6e7e5819821a7f949ab2eb0dfa985591bac92ed0ad`; A19 `e3329aec5398d6683877cd07cd96bfa50a175e8282a9bb8f355f41cfe93aed54`; A20 `6acedf6bf5bcc5a3daac38729de17622c5ee42c129f9d395bc59a031f5124d17`; B10 `4062972f3f5acdc2861021f93c40b9ceef7478f3a044821c623c5d2b47ad9d6d`; B13 `07b9b936acdbed2667c6847ce1e5fe8a9ec7e6544654644bdb7c532507c48237`; B14 `ff2c12d8773f2b79305f499c4932fea4a988a62ab09c19fad89ae24a324550f8` (supplement `a2a8c0e2c1b3c4f9818ed9c14037d24e29ac2da94d0df20263beb7e1a4009a49`); B15 `94a794ace4d10a31b3b7ec1004a548ff9ec6a375156b062fbe0ad9338d2de7a6`; B18 `7bf2ab4a196a82bc87f04f45a3361dcec0da76e0c638512837e05ace2549148c`.",""]
rep=head.replace("<<OLDNEW>>",oldnew).replace("<<HASHES>>","\n".join(H))
open('/mnt/user-data/outputs/g4b/AUDIT-paper3-g4b.md','w').write(rep)
print(len(rep), rep.count('```'))
