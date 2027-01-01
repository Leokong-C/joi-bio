#!/usr/bin/env python3
"""하네스가 /tmp 에 저장해 둔 curieus_read_file 결과에서 예측 PDB 를 꺼낸다.

컨테이너에서 curieus.net 을 직접 받지 못하므로(403) 예측 구조는 MCP 로 읽고,
큰 결과는 하네스가 통째로 파일에 저장해 준다. 그 파일들을 훑어
exp/TIMESPLIT/pred/<KEY>.pdb 로 쓴다. 같은 키를 여러 번 읽었으면 줄 수가 가장
많은(=잘리지 않은) 것을 택한다.
"""
import argparse, json, re, sys
from pathlib import Path

SRC = Path("/tmp/claude-tool-results")


def payloads(p: Path):
    raw = p.read_text(errors="replace")
    # .json 은 [{"type":"text","text":"{...}"}], .txt 는 그 안의 텍스트만 담기도 한다.
    try:
        d = json.loads(raw)
        if isinstance(d, list):
            for it in d:
                if isinstance(it, dict) and "text" in it:
                    yield it["text"]
            return
        if isinstance(d, dict):
            yield raw
            return
    except json.JSONDecodeError:
        pass
    yield raw


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default="exp/TIMESPLIT/pred",
                    help="예측 PDB 를 쓸 폴더 (기본: S1′ 의 exp/TIMESPLIT/pred)")
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    best: dict[str, tuple[int, str]] = {}
    for p in sorted(SRC.rglob("*")):
        if not p.is_file():
            continue
        for text in payloads(p):
            if "Boltz2_model_0_plddt_colored.pdb" not in text:
                continue
            try:
                d = json.loads(text)
            except json.JSONDecodeError:
                continue
            # MCP 응답의 본문 키가 버전에 따라 content 또는 text 다(2026-12-31 에 text 로 바뀐 것을 확인).
            fn = d.get("file", "")
            content = d.get("content") or d.get("text") or ""
            m = re.match(r"([0-9A-Za-z]+_[0-9A-Za-z]+)/Boltz2_model_0", fn)
            if not m or not content:
                continue
            key = m.group(1)
            n = content.count("\n")
            if key not in best or n > best[key][0]:
                best[key] = (n, content)

    for key, (n, content) in sorted(best.items()):
        # 채점기가 예측에서 쓰는 것은 Cα 와 리간드 HETATM 뿐이다(포켓 기준 중첩 +
        # 리간드 RMSD). 곁가지 원자까지 저장소에 넣으면 17 MB 가 되므로 그 두
        # 종류만 남긴다. 원본은 /tmp 의 도구 결과에 그대로 있다.
        kept = [l for l in content.splitlines()
                if (l.startswith("ATOM") and l[12:16].strip() == "CA")
                or l.startswith("HETATM")]
        content = "\n".join(kept)
        n = len(kept)
        if not content.endswith("\n"):
            content += "\n"
        (out / f"{key}.pdb").write_text(content)
        has_lig = any(l.startswith("HETATM") for l in content.splitlines())
        print(f"{key}\t{n} 줄\t리간드 {'있음' if has_lig else '없음'}")
    print(f"총 {len(best)}건", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
