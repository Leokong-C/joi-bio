#!/usr/bin/env python3
"""널 베이스라인 — '가장 가까운 컷오프 이전 구조에서 리간드를 그대로 복사'.

새 S1(`docs/s1-revision.md`)의 통과 조건은 구조 예측이 **이 베이스라인을**
이기는 것이다. 예측 모델을 돌리기 전에 이것부터 있어야 한다. 비용 0.

절차 (평가 집합의 한 구조마다)
  1. 그 단백질과 서열 동일성 ≥ 30% 이고 **같은 리간드(comp_id)** 를 가진
     **컷오프 이전** entry 를 찾는다. 동일성이 가장 높은 것을 템플릿으로 쓴다.
  2. 템플릿 단백질을 대상 단백질에 중첩한다(사슬 서열 정렬 → Cα Kabsch).
  3. 그 변환을 템플릿의 리간드에 적용한다. **그게 예측이다.**
  4. 대상의 실제 리간드와 RMSD 를 재고 ≤ 2.0 Å 이면 성공으로 센다.

템플릿이 없으면 실패로 센다. 널 베이스라인이 "아무것도 못 내놓는" 경우도
능력의 일부이기 때문이다 — 예측 모델은 언제나 무언가를 내놓는다.

**한계(지금 판):** 원자 대응을 원자 이름으로 잡는다. 같은 comp_id 면 PDB
원자 이름이 같아 대개 맞지만, 대칭(페닐 고리 뒤집힘 등)은 보정하지 않는다.
대칭 보정은 과대평가가 아니라 **과소평가** 쪽으로 작용하므로, 이 베이스라인
점수는 보수적인 하한이다. 널이 과소평가되면 예측이 유리해지니, 통과 판정에
쓸 때는 반드시 이 한계를 함께 적을 것.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from core.structure.fetch import RCSB_SEARCH, _get, _post

RCSB_FILE = "https://files.rcsb.org/download/{pdb_id}.pdb"
DATA_ENTITY = "https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{entity_id}"
DATA_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}


def entry_sequences(pdb_id: str) -> list[str]:
    r = _get(DATA_ENTRY.format(pdb_id=pdb_id))
    if r is None:
        return []
    ids = ((r.json().get("rcsb_entry_container_identifiers") or {})
           .get("polymer_entity_ids") or [])
    seqs = []
    for eid in ids[:4]:
        er = _get(DATA_ENTITY.format(pdb_id=pdb_id, entity_id=eid))
        if er is None:
            continue
        poly = er.json().get("entity_poly") or {}
        seq = (poly.get("pdbx_seq_one_letter_code_can")
               or poly.get("pdbx_seq_one_letter_code") or "")
        seq = "".join(c for c in seq.upper() if c.isalpha())
        if len(seq) >= 25:
            seqs.append(seq)
    return seqs


def find_template(seq: str, comp_id: str, cutoff: str,
                  exclude: str) -> tuple[str, float] | None:
    """같은 리간드를 가진, 컷오프 이전의 가장 닮은 구조."""
    payload = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "sequence", "parameters": {
                "sequence_type": "protein", "value": seq,
                "identity_cutoff": 0.30, "evalue_cutoff": 1}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_accession_info.initial_release_date",
                "operator": "less", "value": cutoff}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_nonpolymer_instance_annotation.comp_id",
                "operator": "exact_match", "value": comp_id}},
        ]},
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 10},
                            "results_content_type": ["experimental"],
                            "results_verbosity": "verbose"},
    }
    out = _post(RCSB_SEARCH, payload)
    if not out or not int(out.get("total_count", 0)):
        return None
    best = None
    for row in out.get("result_set", []):
        pid = str(row.get("identifier", "")).split("_")[0].upper()
        if not pid or pid == exclude.upper():
            continue
        ident = 0.0
        for svc in row.get("services", []):
            for node in svc.get("nodes", []):
                for mc in node.get("match_context", []):
                    v = mc.get("sequence_identity")
                    if isinstance(v, (int, float)):
                        ident = max(ident, float(v))
        if best is None or ident > best[1]:
            best = (pid, ident)
    return best


def read_pdb(pdb_id: str, cache: Path) -> list[str] | None:
    f = cache / f"{pdb_id}.pdb"
    if not f.exists():
        r = _get(RCSB_FILE.format(pdb_id=pdb_id))
        if r is None:
            return None
        f.write_text(r.text)
    return f.read_text().splitlines()


def chains_ca(lines: list[str]) -> dict[str, list[tuple[int, str, np.ndarray]]]:
    """사슬마다 (잔기번호, 1문자, Cα 좌표). 첫 모델만, altloc 은 A/공백만."""
    out: dict[str, list[tuple[int, str, np.ndarray]]] = {}
    for ln in lines:
        if ln.startswith("ENDMDL"):
            break
        if not ln.startswith(("ATOM", "HETATM")) or ln[12:16].strip() != "CA":
            continue
        res = ln[17:20].strip().upper()
        if res not in AA3 or ln[16] not in (" ", "A"):
            continue
        try:
            num = int(ln[22:26])
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        except ValueError:
            continue
        out.setdefault(ln[21], []).append((num, AA3[res], xyz))
    return out


def ligand_atoms(lines: list[str], comp_id: str) -> dict[str, np.ndarray]:
    """리간드 원자 이름 → 좌표. 같은 comp_id 가 여럿이면 첫 인스턴스."""
    picked: dict[str, np.ndarray] = {}
    key = None
    for ln in lines:
        if ln.startswith("ENDMDL"):
            break
        if not ln.startswith("HETATM") or ln[17:20].strip().upper() != comp_id.upper():
            continue
        if ln[16] not in (" ", "A"):
            continue
        here = (ln[21], ln[22:27])
        if key is None:
            key = here
        if here != key:
            continue
        try:
            picked[ln[12:16].strip()] = np.array(
                [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        except ValueError:
            continue
    return picked


def align_pairs(a: list[tuple[int, str, np.ndarray]],
                b: list[tuple[int, str, np.ndarray]]) -> tuple[np.ndarray, np.ndarray]:
    """두 사슬의 Cα 대응. 같은 잔기번호 + 같은 잔기이면 짝으로 본다.

    서열 정렬 대신 번호를 쓰는 이유: PDB 잔기 번호는 같은 단백질 패밀리에서
    대개 UniProt 기준으로 맞춰져 있고, 번호가 어긋난 경우는 짝이 적게 잡혀
    아래 최소 개수 조건에서 걸러진다. 잘못 중첩하는 것보다 버리는 쪽이 낫다.
    """
    bmap = {(n, c): x for n, c, x in b}
    pa, pb = [], []
    for n, c, x in a:
        y = bmap.get((n, c))
        if y is not None:
            pa.append(x)
            pb.append(y)
    return np.array(pa), np.array(pb)


def kabsch(mob: np.ndarray, ref: np.ndarray):
    cm, cr = mob.mean(0), ref.mean(0)
    h = (mob - cm).T @ (ref - cr)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    rmsd = math.sqrt((((mob - cm) @ rot.T + cr - ref) ** 2).sum() / len(ref))
    return rot, cm, cr, rmsd


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--eval-set", required=True,
                    help="timesplit_kept_*.jsonl (pdb_id·scored_ligand 필요)")
    ap.add_argument("--cutoff", default="2023-06-01")
    ap.add_argument("--rmsd-pass", type=float, default=2.0)
    ap.add_argument("--min-pairs", type=int, default=50, help="중첩 최소 Cα 짝")
    ap.add_argument("--max-ca-rmsd", type=float, default=5.0,
                    help="단백질 중첩이 이보다 나쁘면 템플릿으로 못 쓴다")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out", default="out/null_template_baseline.json")
    ap.add_argument("--cache", default=".cache/pdb")
    args = ap.parse_args()

    cache = Path(args.cache)
    cache.mkdir(parents=True, exist_ok=True)
    rows = [json.loads(l) for l in Path(args.eval_set).read_text().splitlines() if l.strip()]
    if args.limit:
        rows = rows[:args.limit]
    print(f"[*] 평가 집합 {len(rows)}건 · 컷오프 {args.cutoff} · 성공 문턱 {args.rmsd_pass} Å")

    results = []
    for i, row in enumerate(rows, 1):
        pid = row["pdb_id"].upper()
        comp = row.get("scored_ligand") or (row.get("ligands") or [{}])[0].get("comp_id")
        rec = {"pdb_id": pid, "comp_id": comp, "identity_band": row.get("identity_band"),
               "template": None, "template_identity": None, "ca_pairs": None,
               "ca_rmsd": None, "ligand_rmsd": None, "success": False,
               "reason": None}
        seqs = entry_sequences(pid)
        if not seqs or not comp:
            rec["reason"] = "서열 또는 리간드 없음"
            results.append(rec); continue

        tmpl = None
        for seq in seqs:
            got = find_template(seq, comp, args.cutoff, exclude=pid)
            if got and (tmpl is None or got[1] > tmpl[1]):
                tmpl = got
        if tmpl is None:
            rec["reason"] = "같은 리간드를 가진 컷오프 이전 구조 없음"
            results.append(rec); continue
        rec["template"], rec["template_identity"] = tmpl[0], round(tmpl[1], 3)

        tgt_lines = read_pdb(pid, cache)
        tpl_lines = read_pdb(tmpl[0], cache)
        if not tgt_lines or not tpl_lines:
            rec["reason"] = "좌표 파일을 못 받음(대형 구조는 PDB 형식이 없다)"
            results.append(rec); continue

        tgt_ch, tpl_ch = chains_ca(tgt_lines), chains_ca(tpl_lines)
        best = None
        for ca in tgt_ch.values():
            for cb in tpl_ch.values():
                pa, pb = align_pairs(cb, ca)  # 템플릿 → 대상
                if len(pa) < args.min_pairs:
                    continue
                rot, cm, cr, r = kabsch(pa, pb)
                if best is None or r < best[0]:
                    best = (r, rot, cm, cr, len(pa))
        if best is None:
            rec["reason"] = f"Cα 짝이 {args.min_pairs} 미만 — 중첩 불가"
            results.append(rec); continue
        rec["ca_rmsd"], rec["ca_pairs"] = round(best[0], 3), best[4]
        if best[0] > args.max_ca_rmsd:
            rec["reason"] = "단백질 중첩이 나쁨"
            results.append(rec); continue

        tgt_lig = ligand_atoms(tgt_lines, comp)
        tpl_lig = ligand_atoms(tpl_lines, comp)
        common = sorted(set(tgt_lig) & set(tpl_lig))
        if len(common) < 5:
            rec["reason"] = "리간드 원자 대응이 5개 미만"
            results.append(rec); continue
        _, rot, cm, cr, _ = best
        moved = np.array([(tpl_lig[a] - cm) @ rot.T + cr for a in common])
        true = np.array([tgt_lig[a] for a in common])
        rmsd = float(np.sqrt(((moved - true) ** 2).sum() / len(common)))
        rec["ligand_rmsd"] = round(rmsd, 3)
        rec["n_ligand_atoms"] = len(common)
        rec["success"] = rmsd <= args.rmsd_pass
        results.append(rec)
        if i % 5 == 0 or i == len(rows):
            ok = sum(1 for r in results if r["success"])
            print(f"    {i}/{len(rows)} — 성공 {ok} · 템플릿 없음 "
                  f"{sum(1 for r in results if r['reason'] and '없음' in r['reason'])}",
                  flush=True)

    n = len(results)
    ok = sum(1 for r in results if r["success"])
    scored = [r for r in results if r["ligand_rmsd"] is not None]
    summary = {
        "eval_set": args.eval_set, "cutoff": args.cutoff,
        "rmsd_pass_angstrom": args.rmsd_pass,
        "n": n, "n_success": ok,
        "success_rate": round(ok / n, 4) if n else None,
        "n_with_template_pose": len(scored),
        "median_ligand_rmsd": (round(float(np.median([r["ligand_rmsd"] for r in scored])), 3)
                               if scored else None),
        "by_band": {},
        "limits": "원자 대응을 원자 이름으로 잡아 대칭을 보정하지 않는다 — 널의 "
                  "RMSD 는 보수적인(나쁜 쪽) 값이고, 그만큼 예측에 유리하다. "
                  "템플릿이 없는 경우는 실패로 센다.",
        "results": results,
    }
    for r in results:
        b = r.get("identity_band") or "미상"
        d = summary["by_band"].setdefault(b, {"n": 0, "success": 0})
        d["n"] += 1
        d["success"] += int(r["success"])
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")
    print(f"[=] 널 베이스라인 성공률 {ok}/{n}"
          f"{f' ({ok/n:.1%})' if n else ''} · 중앙 RMSD "
          f"{summary['median_ligand_rmsd']} Å · 구간별 {summary['by_band']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
