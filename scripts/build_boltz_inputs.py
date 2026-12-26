#!/usr/bin/env python3
"""S1′ 예측 입력 만들기 — 161건의 단백질 서열 + 리간드 SMILES.

평가 집합(`timesplit_kept_*.jsonl`)에는 PDB ID 와 채점 리간드의 comp_id 만
있다. 복합체 구조 예측에 넣으려면 **서열과 SMILES** 가 필요하다. 둘 다 RCSB
에서 받아 한 파일로 모은다(컨테이너에서는 프록시 403 이라 Actions 전용).

정답 좌표는 넣지 않는다 — 넣으면 예측이 아니다.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from core.structure.fetch import _get

DATA_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
DATA_ENTITY = "https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{entity_id}"
DATA_COMP = "https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}"


def smiles_of(comp_id: str) -> str | None:
    r = _get(DATA_COMP.format(comp_id=comp_id))
    if r is None:
        return None
    desc = (r.json().get("rcsb_chem_comp_descriptor") or {})
    # 표준 SMILES 가 여러 프로그램 것으로 들어 있다. OpenEye/CACTVS 중 아무
    # 것이나 쓰되 이성질체 표기가 있는 쪽을 먼저 고른다.
    # 키는 대문자다: SMILES_stereo / SMILES. 소문자로 찾으면 전부 '없음'이
    # 된다(실행 51888475394 에서 161건 전부 그렇게 날아갔다).
    for key in ("SMILES_stereo", "SMILES", "smiles_stereo", "smiles"):
        v = desc.get(key)
        if isinstance(v, str) and v:
            return v
        if isinstance(v, list) and v:
            return v[0]
    return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--eval-set", required=True)
    ap.add_argument("--out", default="out/boltz_inputs.jsonl")
    ap.add_argument("--max-chains", type=int, default=2,
                    help="예측에 넣을 단백질 사슬 수 상한(비용·실패율 관리)")
    ap.add_argument("--max-residues", type=int, default=1200)
    args = ap.parse_args()

    rows = [json.loads(l) for l in Path(args.eval_set).read_text().splitlines() if l.strip()]
    print(f"[*] 평가 집합 {len(rows)}건")
    out, skipped = [], []
    for i, row in enumerate(rows, 1):
        pid, comp = row["pdb_id"].upper(), row.get("scored_ligand")
        smi = smiles_of(comp) if comp else None
        if not smi:
            skipped.append({"pdb_id": pid, "comp_id": comp, "why": "SMILES 없음"})
            continue
        r = _get(DATA_ENTRY.format(pdb_id=pid))
        if r is None:
            skipped.append({"pdb_id": pid, "comp_id": comp, "why": "entry 조회 실패"})
            continue
        ids = ((r.json().get("rcsb_entry_container_identifiers") or {})
               .get("polymer_entity_ids") or [])
        seqs = []
        for eid in ids[:args.max_chains]:
            er = _get(DATA_ENTITY.format(pdb_id=pid, entity_id=eid))
            if er is None:
                continue
            j = er.json()
            poly = j.get("entity_poly") or {}
            seq = "".join(c for c in (poly.get("pdbx_seq_one_letter_code_can") or "").upper()
                          if c.isalpha())
            n_copies = len(((j.get("rcsb_polymer_entity_container_identifiers") or {})
                            .get("auth_asym_ids") or [])) or 1
            if len(seq) >= 25:
                seqs.append({"entity_id": eid, "sequence": seq, "copies": n_copies})
        total = sum(len(s["sequence"]) for s in seqs)
        if not seqs or total > args.max_residues:
            skipped.append({"pdb_id": pid, "comp_id": comp,
                            "why": f"서열 없음 또는 길이 {total} > {args.max_residues}"})
            continue
        out.append({"pdb_id": pid, "comp_id": comp, "smiles": smi,
                    "identity_band": row.get("identity_band"),
                    "max_identity_to_earlier": row.get("max_identity_to_earlier"),
                    "resolution": row.get("resolution"),
                    "chains": seqs, "total_residues": total})
        if i % 25 == 0:
            print(f"    {i}/{len(rows)} — 준비 {len(out)} · 제외 {len(skipped)}", flush=True)

    p = Path(args.out)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w") as fh:
        for r in out:
            fh.write(json.dumps(r, ensure_ascii=False) + "\n")
    p.with_suffix(".skipped.json").write_text(
        json.dumps(skipped, ensure_ascii=False, indent=2) + "\n")
    bands: dict[str, int] = {}
    for r in out:
        bands[r["identity_band"] or "미상"] = bands.get(r["identity_band"] or "미상", 0) + 1
    print(f"[=] 입력 {len(out)}건 · 제외 {len(skipped)}건 · 구간별 {bands} · "
          f"총 잔기 중앙 {sorted(r['total_residues'] for r in out)[len(out)//2] if out else 0}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
