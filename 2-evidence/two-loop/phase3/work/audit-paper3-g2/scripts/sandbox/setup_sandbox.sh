#!/usr/bin/env bash
# Rebuild the auditor's read-only replay sandbox in a scratch directory (NOT in the workspace).
# Run inside the Linux VM (or any Linux with python3 >= 3.10, numpy, python-flint 0.9.0, sympy).
# NL = path of the 'nLab materials' folder.  Nothing under $NL is modified.
set -euo pipefail
NL="${NL:-$HOME/mnt/nLab materials}"; S="${S:-$HOME/sbx}"; W="$NL/I8-workspace"; ZIP="$W/I8-all-order-handoff-20261110.zip"
mkdir -p "$S/loop/two-loop-A/work" "$S/loop/two-loop-B/work" "$S/work/two-loop/chi9-seven" "$S/gx"
cp -p "$W"/loop/two-loop-A/work/* "$S/loop/two-loop-A/work/" 2>/dev/null || true
cp -rp "$W/loop/two-loop-A/work/A0008_inputs" "$S/loop/two-loop-A/work/"
cp -p "$W"/loop/two-loop-B/work/*.py "$W"/loop/two-loop-B/work/*.json "$W"/loop/two-loop-B/work/*.ll "$S/loop/two-loop-B/work/"
rm -f "$S"/loop/two-loop-*/work/*.dll
cp -rp "$W/work/audit-two-loop-strategy" "$W/work/two-loop-strategy" "$S/work/"
cp -p "$W/work/two-loop/chi9-seven/SEXTIC-HOMOGENEOUS-KERNEL.json" "$S/work/two-loop/chi9-seven/"
# Private-archive modules: present (hash-identical for the B4 inputs) inside the workspace zip.
( cd "$S/gx" && unzip -q -o "$ZIP" 'research/work/*' -x 'research/work/*/*' \
    'project/work/continuation-until-notice-2026-11-04/agent2/agent1/affine-origin-input/agent-1-unique-fivepoint-amplitude/*' )
mkdir -p "$HOME/Documents/Codex/2026-11-08/continue-the-i8-deformation-proof-project"
ln -sfn "$S/gx/research/work" "$HOME/Documents/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work"
# Two sandbox-only patches (diffs recorded beside this script):
#  - A0010_native.py: fall back to the pure numpy product when the Windows DLL cannot load;
#  - B4_six_spherical.py: ROOT -> the extracted research/work.
( cd "$S/loop/two-loop-A/work" && patch -p0 A0010_native.py < "$(dirname "$0")/A0010_native.sandbox.diff" )
( cd "$S/loop/two-loop-B/work" && sed -i "s#^ROOT=Path(r\"C:.*work\")#ROOT=Path(\"$S/gx/research/work\")#" B4_six_spherical.py )
cp "$(dirname "$0")"/replay_b4_partial.py "$S/b4_partial.py"; cp "$(dirname "$0")"/cold3330.py "$S/cold3330.py"
echo "export PYTHONPATH=$S/gx/research/work:$S/gx/project/work/continuation-until-notice-2026-11-04/agent2/agent1/affine-origin-input/agent-1-unique-fivepoint-amplitude"
