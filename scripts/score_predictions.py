#!/usr/bin/env python3
"""S1′ 채점 — 예측 복합체의 리간드 RMSD 를 실제 구조와 비교한다.

새 S1 의 성공 기준은 하나다: **대칭 보정 리간드 RMSD ≤ 2.0 Å.**
문턱은 측정 전에 `docs/s1-revision.md` 에 박아 두었다(두 겹).

절차 (예측 한 건마다)
  1. 예측 CIF 에서 단백질 Cα 와 리간드 좌표를 읽는다.
  2. 실제 구조(RCSB)를 받아 같은 것을 읽는다. 채점 리간드는 평가 집합이
     정한 comp_id, 사본이 여럿이면 중첩된 사슬에 가장 가까운 사본
     (널 베이스라인과 같은 규칙 — '접촉 최대화'로 고르면 안 된다).
  3. 예측 단백질을 실제 단백질에 중첩한다(서열 정렬 → 이상치 제외 Kabsch).
  4. 그 변환을 예측 리간드에 적용하고 실제 리간드와 대칭 보정 RMSD.

예측 리간드는 SMILES 에서 나오고 실제 리간드는 성분 사전에서 나오므로
둘 다 같은 ideal SDF 로 결합차수를 맞춘 뒤에야 RMSD 를 잴 수 있다.
맞출 수 없으면 '채점 불가'로 따로 세고 성공으로도 실패로도 쓰지 않는다
(널 B 의 구현 한계를 성적으로 인용하지 말라고 적어 둔 것과 같은 이유).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.null_template_baseline import (  # noqa: E402
    aligned_ca, chains_ca, cif_to_pdb_lines, kabsch_trimmed, ligand_block,
    ligand_instances, ligand_mol, pick_instance, read_pdb, symm_rmsd, _apply,
)

SUCCESS_A = 2.0

# 결정화 첨가제(완충액·침전제)는 결합 리간드가 아니다 — 그 자리를 맞히는 일에
# 생물학적 의미가 없어 머릿수 성적에서 따로 센다. 시범 3건 중 1건(11EJ/MPO =
# MOPS 완충액)이 이것이라 드러났다. 161건 중 2건뿐이라 결론은 바뀌지 않는다.
BUFFER_LIKE = {
    "MPO", "MES", "EPE", "TRS", "B3P", "BTB", "TAM", "NHE", "CXS",
    "PGE", "PG4", "1PE", "P6G", "PEG", "2PE", "XPE", "7PE", "12P", "15P",
    "EDO", "GOL", "PGO", "DMS", "IMD", "CIT", "FLC", "ACT", "ACY", "FMT",
    "MRD", "MPD", "BU1", "BU3", "BME", "DTT", "DTU", "SIN", "IPA", "TAR",
    "MLA", "MLI", "SPM", "SPD", "HEZ", "PDO", "PGR", "SBT", "EOH", "MOH",
}


def rmsd_with_fallback(pmol, tmol) -> tuple[float | None, str]:
    """대칭 보정 RMSD. CalcRMS 가 실패하면 부분구조 대응으로 직접 센다.

    예측 리간드는 SMILES 에서, 정답은 성분 사전에서 오므로 결합 인식이 조금만
    달라도 CalcRMS 가 '같은 분자가 아니다'로 떨어진다(시범 3건 중 1건).
    그런 건을 전부 '채점 불가'로 버리면 쉬운 건만 남아 성적이 부풀 수 있다.
    """
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign
    r = symm_rmsd(pmol, tmol)
    if r is not None:
        return r, "CalcRMS"
    pc = pmol.GetConformer().GetPositions()
    tc = tmol.GetConformer().GetPositions()
    for a, b, swap in ((pmol, tmol, False), (tmol, pmol, True)):
        try:
            matches = a.GetSubstructMatches(b, uniquify=False, useChirality=False,
                                           maxMatches=2000)
        except (ValueError, RuntimeError):
            matches = ()
        best = None
        for m in matches:
            if len(m) < min(pmol.GetNumAtoms(), tmol.GetNumAtoms()):
                continue
            x = (pc[list(m)], tc) if not swap else (pc, tc[list(m)])
            if len(x[0]) != len(x[1]):
                continue
            d = float(np.sqrt(((x[0] - x[1]) ** 2).sum(1).mean()))
            if best is None or d < best:
                best = d
        if best is not None:
            return best, "부분구조 대응"
    # 마지막 수단: 원소별로 가장 가까운 원자끼리(하한값이라 성공 쪽으로 치우친다)
    return None, "실패"


def pred_lines(path: Path) -> list[str]:
    text = path.read_text()
    if path.suffix.lower() in (".cif", ".mmcif"):
        return cif_to_pdb_lines(text)
    return text.splitlines()


def pred_ligand_block(lines: list[str]) -> tuple[str | None, np.ndarray | None]:
    """예측 파일의 리간드는 comp_id 가 아니라 LIG/UNK 류로 적힌다 —
    표준 아미노산·물이 아닌 HETATM 을 통째로 리간드로 본다."""
    keep = [l for l in lines if l.startswith("HETATM")]
    keep = [l for l in keep if l[17:20].strip() not in ("HOH", "WAT")]
    if not keep:
        return None, None
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in keep])
    return "\n".join(keep) + "\nEND\n", xyz


def score_one(entry: dict, pred: Path, cache: Path, self_check: bool = False) -> dict:
    pdb_id, comp_id = entry["pdb_id"], entry["comp_id"]
    out = {"pdb_id": pdb_id, "comp_id": comp_id,
           "identity_band": entry.get("identity_band")}
    if comp_id.upper() in BUFFER_LIKE:
        out["buffer_like"] = True

    plines = pred_lines(pred)
    pblock, pxyz = pred_ligand_block(plines)
    if pblock is None:
        return {**out, "status": "예측에 리간드 없음"}

    tlines = read_pdb(pdb_id, cache)
    if tlines is None:
        return {**out, "status": "실제 좌표 없음"}

    tca, pca = chains_ca(tlines), chains_ca(plines)

    # 채점 리간드 사본을 먼저 고른다 — 포켓 기준 중첩에 필요하다.
    insts0 = ligand_instances(tlines, comp_id)
    if not insts0:
        return {**out, "status": "실제 구조에 채점 리간드 없음"}

    best = None
    for tk, tv in tca.items():
        tarr = np.array([x[2] for x in tv])
        # 이 사슬이 채점 리간드를 감싸고 있는가 — 가장 가까운 사본까지의 거리.
        dmin = min(np.linalg.norm(np.array(list(at.values()))[:, None, :]
                                  - tarr[None, :, :], axis=2).min()
                   for _, at in insts0)
        for pk, pv in pca.items():
            a, b = aligned_ca(pv, tv)
            if len(a) < 30:
                continue
            fit = kabsch_trimmed(a, b)
            if fit is None or fit[0] is None:
                continue
            rot, cm, cr, rms, n = fit
            score = (dmin, rms)
            if best is None or score < best[0]:
                best = (score, rms, n, rot, cm, cr, tk, pk, a, b)
    if best is None:
        return {**out, "status": "중첩 실패"}
    _, ca_rmsd, n_pairs, rot, cm, cr, tchain, pchain, pa, pb = best

    # 전체 중첩은 도메인 운동·사슬 길이 차이로 수십 Å 까지 벌어진다.
    # 포즈 정확도는 **포켓 기준 중첩**으로 재는 것이 표준이다(리간드 12 Å 이내 Cα).
    chain_ca = np.array([x[2] for x in tca[tchain]])
    chosen = pick_instance(insts0, chain_ca)
    if chosen is None:
        return {**out, "status": "채점 리간드 사본 선택 실패"}
    lig_xyz = np.array(list(chosen[2].values()))
    near = np.linalg.norm(pb[:, None, :] - lig_xyz[None, :, :], axis=2).min(1) <= 12.0
    pocket_rmsd = None
    if near.sum() >= 15:
        fit = kabsch_trimmed(pa[near], pb[near], keep_min=12)
        if fit is not None and fit[0] is not None:
            rot, cm, cr, pocket_rmsd, n_pairs = fit
    if pocket_rmsd is None:
        pocket_rmsd = ca_rmsd

    tblock = ligand_block(tlines, comp_id, chosen[1])

    if self_check:
        # 채점기 자체 검증 — 정답 리간드를 예측 자리에 넣는다. 0 Å 이 나와야 한다.
        pblock, pxyz = tblock, np.array(list(chosen[2].values()))
        rot = np.eye(3); cm = cr = np.zeros(3)

    tmol = ligand_mol(tblock, comp_id, cache)
    pmol = ligand_mol(pblock, comp_id, cache)
    if tmol is None or pmol is None:
        return {**out, "status": "분자 해석 실패(채점 불가)", "ca_rmsd": round(ca_rmsd, 3)}

    moved = _apply(pxyz, rot, cm, cr)
    conf = pmol.GetConformer()
    if conf.GetNumAtoms() != len(moved):
        # 수소 제거 등으로 원자 수가 어긋나면 좌표를 믿을 수 없다.
        return {**out, "status": "원자 수 불일치(채점 불가)", "ca_rmsd": round(ca_rmsd, 3),
                "n_pred": int(len(moved)), "n_mol": int(conf.GetNumAtoms())}
    for i, p in enumerate(moved):
        conf.SetAtomPosition(i, (float(p[0]), float(p[1]), float(p[2])))

    rmsd, how = rmsd_with_fallback(pmol, tmol)
    if rmsd is None:
        from rdkit import Chem
        return {**out, "status": "RMSD 계산 실패(채점 불가)",
                "ca_rmsd": round(ca_rmsd, 3),
                "pred_atoms": pmol.GetNumAtoms(), "truth_atoms": tmol.GetNumAtoms(),
                "pred_smiles": Chem.MolToSmiles(Chem.RemoveHs(pmol, sanitize=False)),
                "truth_smiles": Chem.MolToSmiles(Chem.RemoveHs(tmol, sanitize=False))}
    return {**out, "status": "채점됨", "ca_rmsd": round(ca_rmsd, 3),
            "pocket_ca_rmsd": round(pocket_rmsd, 3), "n_ca_pairs": int(n_pairs),
            "rmsd": round(rmsd, 3), "rmsd_method": how,
            "success": bool(rmsd <= SUCCESS_A)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--eval-set", default="exp/TIMESPLIT/boltz_inputs.jsonl")
    ap.add_argument("--pred-dir", required=True,
                    help="예측 구조 디렉터리. 파일 이름이 <PDBID>_<COMPID> 로 시작해야 한다.")
    ap.add_argument("--out", default="exp/TIMESPLIT/scores.json")
    ap.add_argument("--cache", default=".cache/score")
    ap.add_argument("--self-check", action="store_true",
                    help="정답 리간드를 예측 자리에 넣어 채점기를 검증한다(0 Å 이어야 한다).")
    a = ap.parse_args()

    cache = Path(a.cache)
    cache.mkdir(parents=True, exist_ok=True)
    entries = {}
    for line in Path(a.eval_set).read_text().splitlines():
        if not line.strip():
            continue
        e = json.loads(line)
        # 평가 집합 파일은 `scored_ligand`, 예측 입력 파일은 `comp_id` 로 적는다.
        e["comp_id"] = e.get("comp_id") or e.get("scored_ligand")
        entries[f"{e['pdb_id']}_{e['comp_id']}"] = e

    preds: dict[str, Path] = {}
    for p in sorted(Path(a.pred_dir).rglob("*")):
        if p.suffix.lower() not in (".cif", ".mmcif", ".pdb"):
            continue
        for key in entries:
            if p.name.startswith(key) or key in p.parts[-2:]:
                preds.setdefault(key, p)

    rows = []
    for key, p in preds.items():
        r = score_one(entries[key], p, cache, self_check=a.self_check)
        rows.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)

    scored_all = [r for r in rows if r["status"] == "채점됨"]
    scored = [r for r in scored_all if not r.get("buffer_like")]
    ok = [r for r in scored if r["success"]]
    bands: dict[str, list] = {}
    for r in scored:
        bands.setdefault(r["identity_band"] or "미상", []).append(r)
    summary = {
        "n_pred": len(preds), "n_scored": len(scored), "n_success": len(ok),
        "success_rate": (len(ok) / len(scored)) if scored else None,
        "median_rmsd": float(np.median([r["rmsd"] for r in scored])) if scored else None,
        "by_band": {k: {"n": len(v), "success": sum(1 for x in v if x["success"])}
                    for k, v in sorted(bands.items())},
        "n_buffer_like_excluded": len(scored_all) - len(scored),
        "not_scored": {},
        "rows": rows,
    }
    for r in rows:
        if r["status"] != "채점됨":
            summary["not_scored"][r["status"]] = summary["not_scored"].get(r["status"], 0) + 1
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(summary, ensure_ascii=False, indent=2))
    print(json.dumps({k: v for k, v in summary.items() if k != "rows"},
                     ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
