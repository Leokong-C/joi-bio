#!/usr/bin/env python3
"""여러 창(start_line)으로 나눠 읽은 결과를 전역 줄번호로 합쳐 pred/<KEY>.pdb 를 다시 쓴다.

curieus_read_file 은 max_chars 와 무관하게 한 번에 약 2,469 줄(≈202,721자)까지만
돌려준다. 긴 모델은 머리 부분만 와서 끝쪽의 리간드 HETATM 이 통째로 빠진다.
그래서 start_line 을 바꿔 가며 창을 나눠 읽었고, 여기서 전역 줄번호 기준으로
합쳐 extract_preds.py 와 같은 규칙(Cα + HETATM)으로 저장한다.
"""
import json, glob, sys
from pathlib import Path

SRC = Path("/tmp/claude-tool-results")
OUT = Path("/home/claude/joi-bio/exp/TIMESPLIT/pred")

lines_by_key: dict[str, dict[int, str]] = {}
total_by_key: dict[str, int] = {}

for f in sorted(SRC.rglob("*.txt")):
    try:
        d = json.loads(f.read_text(errors="replace"))
    except (json.JSONDecodeError, UnicodeDecodeError):
        continue
    if not isinstance(d, dict) or "content" not in d or "file" not in d:
        continue
    if "Boltz2_model_0_plddt_colored.pdb" not in d["file"]:
        continue
    key = d["file"].split("/")[0]
    start = int(d.get("start_line", 1))
    total_by_key[key] = int(d.get("total_lines", 0))
    bucket = lines_by_key.setdefault(key, {})
    for i, line in enumerate(d["content"].splitlines()):
        bucket[start + i] = line

rewritten, gaps = [], []
for key, bucket in sorted(lines_by_key.items()):
    total = total_by_key[key]
    missing = [n for n in range(1, total + 1) if n not in bucket]
    kept = [l for _, l in sorted(bucket.items())
            if (l.startswith("ATOM") and l[12:16].strip() == "CA")
            or l.startswith("HETATM")]
    het = sum(1 for l in kept if l.startswith("HETATM"))
    path = OUT / f"{key}.pdb"
    old = path.read_text().splitlines() if path.exists() else []
    if len(kept) > len(old):
        path.write_text("\n".join(kept) + "\n")
        rewritten.append((key, len(old), len(kept), het))
    if missing:
        gaps.append((key, len(missing), total))

for key, before, after, het in rewritten:
    print(f"{key}\t{before} -> {after} 줄\t리간드 {het}")
print(f"다시 쓴 키 {len(rewritten)}건", file=sys.stderr)
for g in gaps:
    print(f"줄 누락 {g}", file=sys.stderr)
