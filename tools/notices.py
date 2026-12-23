"""The licenses of the crates in the released program:  python tools/notices.py > THIRD-PARTY.txt"""
import json, subprocess, sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
meta = json.loads(subprocess.run(["cargo", "metadata", "--format-version", "1", "--locked"], capture_output=True, check=True).stdout)
tree = subprocess.run(["cargo", "tree", "-p", "hesjc_cli", "-e", "normal", "--target", "all", "--prefix", "none", "--locked", "-f", "{p}"], capture_output=True, check=True, text=True).stdout
used = {tuple(x.split()[:2]) for x in tree.splitlines() if x.strip()}
print("hesjc contains the crates below, each under its own license.\n")
for p in sorted((p for p in meta["packages"] if p["source"] and (p["name"], "v" + p["version"]) in used), key=lambda p: p["name"]):
    d = Path(p["manifest_path"]).parent
    texts = [f for f in sorted(d.iterdir()) if f.is_file() and f.name.upper().startswith(("LICENSE", "LICENCE", "COPYING", "NOTICE", "UNLICENSE"))]
    print(f"{'=' * 80}\n{p['name']} {p['version']}   {p['license'] or ''}   {p['repository'] or ''}\n")
    for f in texts: print(f.read_text(encoding="utf-8", errors="replace").strip() + "\n")
    if not texts: print(f"(no license file in the crate; authors: {', '.join(p['authors'])})\n")
