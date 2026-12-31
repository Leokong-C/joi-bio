#!/usr/bin/env python3
"""S1′ 시간 분할 평가 집합 — 성립하는지부터 센다.

새 S1(`docs/s1-revision.md`): "학습 컷오프 이후 공개된 복합체에서 구조 예측이
최근접 템플릿 좌표 복사(널)를 이기는가". 그 집합이 **n ≥ 50 으로 성립하는지**가
통과 여부보다 먼저다. 이 스크립트는 세 가지를 센다.

  1. 컷오프 이후 공개된 단백질–리간드 X선 구조가 몇 개인가
  2. 그중 리간드가 실제 결합 리간드인 것(용매·이온·당 제외)이 몇 개인가
  3. 그중 컷오프 이전 구조와 서열 동일성 95% 이상인 것을 빼면 몇 개 남는가

왜 3번이 핵심인가
  기억 베이스라인과 같은 문제다. 컷오프 이전에 거의 같은 구조가 있으면 예측
  모델도 템플릿 복사도 둘 다 맞히고, 그 집합으로는 능력을 가를 수 없다.
  RCSB 의 95% 동일성 클러스터로 "이 클러스터에 컷오프 이전 entry 가 있는가"를
  물어 제외한다. 남은 것을 동일성 구간별로 보고하는 것은 다음 단계다.

RCSB 는 Claude 컨테이너에서 프록시 403 이라 GitHub Actions 에서만 돈다.
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from core.structure.fetch import COFACTOR_KEEP, RCSB_SEARCH, SOLVENT, _get, _post

DATA_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
DATA_ENTITY = "https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{entity_id}"
DATA_NONPOLY = "https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb_id}/{entity_id}"
_SHOWN_ROW = False
DATA_COMP = "https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}"

# 모델별 학습 컷오프. 측정 대상 모델을 바꾸면 여기만 바꾼다.
# 출처: Boltz-2 논문 및 cofolding 벤치마크 문헌(2025). 인용은 docs 에 적는다.
CUTOFFS = {
    "boltz-2": "2023-06-01",
    "boltz-1": "2021-09-30",
    "af3": "2021-09-30",
    "chai-1": "2021-09-30",
    "protenix": "2021-09-30",
}


def _nodes(cutoff: str, until: str, max_res: float) -> list[dict]:
    return [
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_accession_info.initial_release_date",
            "operator": "range",
            "value": {"from": cutoff, "to": until,
                      "include_lower": True, "include_upper": True}}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "exptl.method", "operator": "exact_match",
            "value": "X-RAY DIFFRACTION"}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined",
            "operator": "less_or_equal", "value": max_res}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.nonpolymer_entity_count",
            "operator": "greater_or_equal", "value": 1}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.polymer_composition",
            # 값 표기 주의: 단백질만인 entry 는 'homomeric protein' 과
            # 'heteromeric protein' 두 값으로 갈린다. "protein" 도
            # "protein (only)" 도 아니며, 틀리면 검색 API 가 오류 없이
            # 0 건을 돌려준다(실행 51796428629 에서 실제 값을 받아 확인).
            "operator": "in",
            "value": ["homomeric protein", "heteromeric protein"]}},
    ]


def search_entries(cutoff: str, until: str, max_res: float, rows: int,
                   nodes: list[dict] | None = None, start: int = 0) -> dict:
    """컷오프 이후 공개된 단백질 X선 복합체 entry 를 센다."""
    nodes = nodes if nodes is not None else _nodes(cutoff, until, max_res)
    payload = {
        "query": {"type": "group", "logical_operator": "and", "nodes": nodes},
        "return_type": "entry",
        "request_options": {"paginate": {"start": start, "rows": rows},
                            "results_content_type": ["experimental"]},
    }
    out = _post(RCSB_SEARCH, payload)
    if out is None:
        raise SystemExit("[!] RCSB 검색 실패 — 로그의 상태 코드를 볼 것")
    return out or {"total_count": 0, "result_set": []}


def earlier_homolog_identity(seq: str, cutoff: str,
                             identity_cutoff: float = 0.95) -> float | None | bool:
    """컷오프 **이전** entry 중 가장 닮은 단백질의 서열 동일성.

    0.95 이상이면 '거의 같은 것을 이미 본' 경우라 평가 집합에서 뺀다. 그 아래는
    남기되 동일성 구간(30~50/50~70/70~95%)으로 나눠 보고한다 — 구간이 낮을수록
    템플릿 복사가 불리하므로, 예측이 이기는 구간이 어디인지가 S1′ 의 핵심이다.
    False 는 30% 이상 닮은 이전 구조가 아예 없는 경우.
    None 은 조회 실패나 서열이 너무 짧은 경우(판정 불가) — 센 수에 섞지 않는다.

    왜 클러스터가 아니라 서열 검색인가: `rcsb_cluster_membership` 은 중첩
    필드라 cluster_id 와 identity 를 평범한 AND 로 묶으면 서로 다른 멤버에
    각각 걸려도 통과한다. 서열 서비스는 "동일성 95% 이상"을 그대로 묻는다.
    """
    seq = "".join(ch for ch in (seq or "").upper() if ch.isalpha())
    if len(seq) < 25:  # 서열 서비스의 하한
        return None
    payload = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "sequence", "parameters": {
                "sequence_type": "protein", "value": seq,
                "identity_cutoff": identity_cutoff, "evalue_cutoff": 1}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_accession_info.initial_release_date",
                "operator": "less", "value": cutoff}},
        ]},
        # 동일성 값(match_context)은 return_type 이 polymer_entity 일 때만
        # 실린다 — entry 로 물으면 verbose 를 줘도 services 에 점수만 온다
        # (실행 51799552167 의 응답 예시).
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 5},
                            "results_content_type": ["experimental"],
                            # verbose 가 없으면 result_set 에 services·nodes 가
                            # 실리지 않아 동일성을 읽을 수 없다 — 실행
                            # 51797981852 에서 전부 '동일성 미상'이 되어
                            # 1.0 으로 취급되는 바람에 250 중 211 이 탈락했다.
                            "results_verbosity": "verbose"},
    }
    out = _post(RCSB_SEARCH, payload)
    if out is None:
        return None
    if not int(out.get("total_count", 0)):
        return False  # 이 문턱 이상 닮은 이전 구조가 없음
    # 가장 닮은 이전 구조의 동일성. 구간 보고(30~50/50~70/70~95%)에 쓴다.
    global _SHOWN_ROW
    if identity_cutoff < 0.9 and not _SHOWN_ROW and out.get("result_set"):
        _SHOWN_ROW = True
        print("    [응답 예시] "
              + json.dumps(out["result_set"][0], ensure_ascii=False)[:700],
              flush=True)
    best = 0.0
    for row in out.get("result_set", [])[:5]:
        for svc in row.get("services", []):
            for node in svc.get("nodes", []):
                for mc in node.get("match_context", []):
                    v = mc.get("sequence_identity")
                    if isinstance(v, (int, float)):
                        best = max(best, float(v))
    return best if best else True  # True = 닮은 건 있는데 동일성을 못 읽음


# 보조인자·기질·당·펩타이드 등 "결합을 재는 리간드"가 아닌 흔한 성분.
# 약물 유사 집합으로 좁힐 때 뺀다(S1′ 는 리간드 포즈 예측을 재는 것이므로
# 이들이 남으면 "약물 같은 분자" 능력이 아니라 보조인자 재현을 재게 된다).
COFACTOR_LIKE = {
    "ATP", "ADP", "AMP", "ANP", "AGS", "ACP", "GTP", "GDP", "GNP", "GSP",
    "NAD", "NAI", "NAP", "NDP", "NAX", "FAD", "FMN", "SAM", "SAH", "COA",
    "ACO", "HEM", "HEC", "HEA", "SF4", "FES", "F3S", "PLP", "TPP", "THF",
    "B12", "BTN", "MTE", "MGD", "UDP", "UTP", "UMP", "CMP", "CTP", "TTP",
    "APR", "AR6", "NMN", "PPS", "FPS", "GSH", "GDS", "RET", "CLA", "BCL",
    "NAG", "NDG", "BMA", "MAN", "GAL", "GLC", "BGC", "FUC", "SIA", "XYS",
    "SUC", "TRE", "MLT", "LMT", "DMU", "C8E", "OLC", "PLM", "STE", "CHD",
    "CLR", "Y01", "PC1", "PEE", "PGT", "POV", "D10", "HEZ", "SPM", "SPD",
}


def is_drug_like(lig: dict, min_heavy: int, max_heavy: int) -> bool:
    """약물 유사 리간드인가 — 중원자 수와 흔한 보조인자 목록만으로 거른다."""
    if lig["comp_id"] in COFACTOR_LIKE:
        return False
    return min_heavy <= lig["heavy"] <= max_heavy


def real_ligands(pdb_id: str, nonpoly_ids: list[str], min_heavy: int) -> list[dict]:
    """용매·이온·보조인자를 뺀 실제 결합 리간드만 남긴다."""
    keep = []
    for eid in nonpoly_ids:
        r = _get(DATA_NONPOLY.format(pdb_id=pdb_id, entity_id=eid))
        if r is None:
            continue
        ident = (r.json().get("pdbx_entity_nonpoly") or {})
        comp = ident.get("comp_id")
        if not comp or comp in SOLVENT or comp in COFACTOR_KEEP:
            continue
        c = _get(DATA_COMP.format(comp_id=comp))
        if c is None:
            continue
        cj = c.json()
        info = cj.get("chem_comp") or {}
        formula = (info.get("formula") or "").replace(" ", "")
        heavy = (cj.get("rcsb_chem_comp_info") or {}).get("atom_count_heavy")
        if heavy is None or heavy < min_heavy:
            continue
        keep.append({"comp_id": comp, "heavy": heavy, "formula": formula,
                     "name": info.get("name"),
                     "smiles": next((d.get("descriptor") for d in
                                     (cj.get("rcsb_chem_comp_descriptor") or {}).get("SMILES", [])
                                     if isinstance(d, dict)), None)})
    return keep


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default="boltz-2", choices=sorted(CUTOFFS))
    ap.add_argument("--until", default=date.today().isoformat())
    ap.add_argument("--max-res", type=float, default=2.5)
    ap.add_argument("--min-heavy", type=int, default=10, help="리간드 최소 중원자 수")
    ap.add_argument("--max-heavy", type=int, default=60, help="리간드 최대 중원자 수")
    ap.add_argument("--drug-like", action="store_true",
                    help="흔한 보조인자·당·지질을 빼고 중원자 상한도 건다")
    ap.add_argument("--sample", type=int, default=150,
                    help="리간드·동일성 필터를 실제로 적용해 볼 표본 크기 (0=전수)")
    ap.add_argument("--rows", type=int, default=5000, help="검색에서 받아올 entry 수")
    ap.add_argument("--start", type=int, default=0,
                    help="검색 결과에서 건너뛸 개수 (앞선 측정이 안 건드린 구간에서 뽑을 때)")
    ap.add_argument("--seed", type=int, default=1023)
    ap.add_argument("--band", action="append", default=[],
                    help="이 동일성 구간만 남긴다(예: 70-95%). 여러 번 줄 수 있다. "
                         "고신뢰(pLDDT) 비율이 높은 구간만 모아 비용을 아끼려는 용도.")
    ap.add_argument("--exclude", action="append", default=[],
                    help="이미 쓴 평가 집합 jsonl (pdb_id 를 후보에서 뺀다). 여러 번 줄 수 있다")
    ap.add_argument("--out-dir", default="exp/TIMESPLIT")
    ap.add_argument("--tag", default="",
                    help="출력 파일 이름에 붙일 꼬리표 (예: v2 → timesplit_kept_boltz-2_v2.jsonl)")
    ap.add_argument("--diagnose", action="store_true",
                    help="조건을 하나씩 더해 가며 건수만 센다(0 의 원인 찾기)")
    args = ap.parse_args()

    cutoff = CUTOFFS[args.model]
    random.seed(args.seed)
    print(f"[*] {args.model} 컷오프 {cutoff} · ~{args.until} · 해상도 ≤ {args.max_res} Å")

    if args.diagnose:
        # 조건을 하나씩 더해 가며 어느 절이 0 을 만드는지 본다.
        # 0 이 나온 뒤 "RCSB 에 그런 구조가 없다"로 읽으면 안 된다 — 속성
        # 이름이나 값 표기가 틀려도 조용히 0 이 된다(204).
        nodes = _nodes(cutoff, args.until, args.max_res)
        labels = ["공개일 ≥ 컷오프", "+X선", "+해상도", "+비고분자 ≥1", "+단백질만"]
        # 마지막 절의 값 표기를 추측하지 말고 RCSB 가 쓰는 값을 직접 받는다.
        facet = {
            "query": {"type": "group", "logical_operator": "and",
                      "nodes": nodes[:4]},
            "return_type": "entry",
            "request_options": {
                "paginate": {"start": 0, "rows": 1},
                "results_content_type": ["experimental"],
                "facets": [{"name": "comp", "aggregation_type": "terms",
                            "attribute": "rcsb_entry_info.polymer_composition",
                            "max_num_intervals": 20}],
            },
        }
        got = _post(RCSB_SEARCH, facet) or {}
        for f in got.get("facets", []):
            for b in f.get("buckets", []):
                print(f"    [값] polymer_composition={b.get('label')!r}: {b.get('population')}")
        for i, label in enumerate(labels, 1):
            try:
                n = int(search_entries(cutoff, args.until, args.max_res, 1,
                                       nodes=nodes[:i]).get("total_count", 0))
            except SystemExit as e:
                n = f"실패({e})"
            print(f"    [진단] {label}: {n}")
        return 0

    # start 를 옮기면 앞선 측정이 건드리지 않은 구간에서 뽑을 수 있다. 같은
    # 구간을 다시 뽑으면 이미 유지된 건이 빠져 유지율이 떨어진다(실측 6.5% → 2.6%).
    hits = search_entries(cutoff, args.until, args.max_res, args.rows,
                          start=args.start)
    total = int(hits.get("total_count", 0))
    ids = [r["identifier"] for r in hits.get("result_set", [])]
    print(f"[1] 컷오프 이후 단백질 X선 복합체 entry {total:,}개 (받아온 ID {len(ids):,})")

    # 이미 쓴 평가 집합을 빼고 뽑는다. 같은 집합에서 고른 문턱을 같은 집합에서
    # 다시 재면 그건 재측정이 아니다 — 겹치지 않는 집합이어야 검증이 된다.
    if args.exclude:
        used = set()
        for path in args.exclude:
            with open(path, encoding="utf-8") as fh:
                for line in fh:
                    line = line.strip()
                    if not line:
                        continue
                    used.add(json.loads(line)["pdb_id"].upper())
        before = len(ids)
        ids = [i for i in ids if i.upper() not in used]
        print(f"[1b] 기존 평가 집합 {len(used)}건 제외 → 후보 {before:,} → {len(ids):,}")

    pool = ids if args.sample in (0, None) or args.sample >= len(ids) else random.sample(ids, args.sample)
    print(f"[2] 표본 {len(pool)}개에 리간드·동일성 필터 적용")

    kept, dropped_ligand, dropped_identity, unknown = [], 0, 0, 0
    dropped_band = 0
    bands: dict[str, int] = {}
    for i, pid in enumerate(pool, 1):
        r = _get(DATA_ENTRY.format(pdb_id=pid))
        if r is None:
            unknown += 1
            continue
        ej = r.json()
        ident = ej.get("rcsb_entry_container_identifiers") or {}
        info = ej.get("rcsb_entry_info") or {}
        ligs = real_ligands(pid, ident.get("non_polymer_entity_ids") or [], args.min_heavy)
        if args.drug_like:
            ligs = [l for l in ligs if is_drug_like(l, args.min_heavy, args.max_heavy)]
        if not ligs:
            dropped_ligand += 1
            continue
        # 채점 대상은 중원자가 가장 많은 리간드 하나로 고정한다(entry 당 1계).
        ligs.sort(key=lambda l: -l["heavy"])

        # 컷오프 이전에 95% 이상 같은 단백질이 있으면 뺀다.
        earlier = None
        best_identity = 0.0
        seqs: list[str] = []
        for eid in (ident.get("polymer_entity_ids") or [])[:4]:
            er = _get(DATA_ENTITY.format(pdb_id=pid, entity_id=eid))
            if er is None:
                continue
            poly = (er.json().get("entity_poly") or {})
            seq = (poly.get("pdbx_seq_one_letter_code_can")
                   or poly.get("pdbx_seq_one_letter_code") or "")
            # 제외 판정은 문턱 0.95 질의로 한다(동일성 값을 못 읽어도 참/거짓은
            # 확실하다). 구간은 남은 것에 대해서만 따로 묻는다.
            res = earlier_homolog_identity(seq, cutoff, identity_cutoff=0.95)
            if res is None:
                continue
            earlier = max(earlier or 0.0, 0.0)
            if res is not False:
                earlier = 1.0
                break
            seqs.append(seq)
        if earlier is None:
            unknown += 1
            continue
        if earlier >= 0.95:
            dropped_identity += 1
            continue

        # 남은 구조에 대해서만 "가장 닮은 이전 구조의 동일성"을 묻는다.
        for seq in seqs[:2]:
            got = earlier_homolog_identity(seq, cutoff, identity_cutoff=0.30)
            if isinstance(got, float):
                best_identity = max(best_identity, got)
            elif got is True:
                best_identity = max(best_identity, 0.94)  # 값 미상(0.30~0.95)
        band = ("미상" if not seqs else
                "<30%" if best_identity < 0.30 else
                "30-50%" if best_identity < 0.50 else
                "50-70%" if best_identity < 0.70 else "70-95%")
        bands[band] = bands.get(band, 0) + 1
        # 구간 지정이 있으면 그 구간만 남긴다. 구간은 동일성 조회를 다 한 뒤에야
        # 정해지므로 비용은 줄지 않고, 줄어드는 것은 뒤따르는 예측 비용(CU)이다.
        if args.band and band not in args.band:
            dropped_band += 1
            continue
        kept.append({"pdb_id": pid, "release": (ej.get("rcsb_accession_info") or {}).get("initial_release_date"),
                     "resolution": (info.get("resolution_combined") or [None])[0],
                     "max_identity_to_earlier": round(best_identity, 3),
                     "identity_band": band,
                     "scored_ligand": ligs[0]["comp_id"],
                     "ligands": ligs})
        if i % 25 == 0:
            print(f"    {i}/{len(pool)} — 유지 {len(kept)} · 리간드 탈락 {dropped_ligand} "
                  f"· 동일성 탈락 {dropped_identity} · 구간 밖 {dropped_band} "
                  f"· 판정불가 {unknown}", flush=True)

    checked = len(pool) - unknown
    rate = len(kept) / checked if checked else 0.0
    est = round(total * rate)
    stats = {
        "model": args.model, "cutoff": cutoff, "until": args.until,
        "max_resolution": args.max_res, "min_heavy_atoms": args.min_heavy,
        "max_heavy_atoms": args.max_heavy if args.drug_like else None,
        "drug_like_filter": bool(args.drug_like),
        "n_entries_after_cutoff": total,
        "sample": {"n": len(pool), "checked": checked, "kept": len(kept),
                   "dropped_no_real_ligand": dropped_ligand,
                   "dropped_identity_95_to_earlier": dropped_identity,
                   "dropped_outside_band": dropped_band,
                   "band_filter": args.band or None,
                   "undetermined": unknown},
        "identity_bands": bands,
        "keep_rate": round(rate, 4),
        "estimated_eligible_entries": est,
        "s1_feasible_n50": est >= 50,
        "note": "동일성 탈락 = 컷오프 이전에 서열 동일성 95% 이상인 entry 가 있는 "
                "경우. identity_bands 는 남은 것들의 '이전 구조와의 최대 동일성' "
                "구간이며, 낮을수록 템플릿 복사에 불리하다.",
    }
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    suffix = f"_{args.tag}" if args.tag else ""
    (out_dir / f"timesplit_stats_{args.model}{suffix}.json").write_text(
        json.dumps(stats, ensure_ascii=False, indent=2) + "\n")
    with (out_dir / f"timesplit_kept_{args.model}{suffix}.jsonl").open("w") as fh:
        for row in kept:
            fh.write(json.dumps(row, ensure_ascii=False) + "\n")

    print(f"[3] 표본 유지율 {rate:.1%} → 전체 추정 {est:,}개 "
          f"({'n≥50 성립' if est >= 50 else 'n<50 — S1′ 보류'})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
