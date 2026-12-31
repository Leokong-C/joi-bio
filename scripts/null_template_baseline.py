#!/usr/bin/env python3
"""널 베이스라인 — '가장 가까운 컷오프 이전 구조에서 리간드를 그대로 복사'.

새 S1(`docs/s1-revision.md`)의 통과 조건은 구조 예측이 **이 베이스라인을**
이기는 것이다. 예측 모델을 돌리기 전에 이것부터 있어야 한다. 비용 0.

두 가지 널을 함께 잰다. 첫 판(`same`)만 돌려 보고 널이 사실상 비는 것을
확인해 두 번째(`mcs`)를 더했다 — 약한 널을 이기는 것은 능력의 증거가 아니다.

  **널 A (same)** — 같은 리간드(comp_id)를 가진 컷오프 이전 구조를 찾아
  단백질을 중첩하고 그 리간드 좌표를 그대로 복사한다. 가장 소박한 널이지만
  **평가 집합 17건 중 14건에서 그런 구조가 아예 없었다**(실행 51801117624).
  새로 푼 구조는 대개 새 리간드를 담기 때문이다. 이 널만 쓰면 성공률 0% 라
  문턱이 사실상 사라진다.

  **널 B (mcs)** — 같은 리간드를 요구하지 않는다. 닮은 단백질의 **아무
  리간드가 든** 컷오프 이전 구조를 찾아 중첩하고, 대상 리간드의 3D 형태를
  만들어 **최대 공통 부분구조로 템플릿 리간드 위에 얹는다.** 실제 구조 예측
  도구가 템플릿으로 하는 일과 같고, 이쪽이 진짜 비교 상대다.

절차 (평가 집합의 한 구조마다)
  1. 서열 동일성 ≥ 30% 인 컷오프 이전 entry 중 가장 닮은 것을 템플릿으로.
  2. 템플릿 단백질을 대상에 중첩한다(서열 정렬로 Cα 짝 → Kabsch).
  3. 그 변환으로 리간드를 대상 좌표계에 옮기고 **예측 포즈**를 만든다.
  4. 대상의 실제 리간드와 대칭 보정 RMSD 를 재고 ≤ 2.0 Å 이면 성공.

템플릿이 없으면 실패로 센다. 널이 "아무것도 못 내놓는" 경우도 능력의
일부이기 때문이다 — 예측 모델은 언제나 무언가를 내놓는다.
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
RCSB_CIF = "https://files.rcsb.org/download/{pdb_id}.cif"
RCSB_LIGAND_SDF = "https://files.rcsb.org/ligands/download/{comp_id}_ideal.sdf"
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


def find_template(seq: str, comp_id: str | None, cutoff: str,
                  exclude: str) -> tuple[str, float] | None:
    """컷오프 이전의 가장 닮은 구조. comp_id 를 주면 그 리간드를 가진 것만."""
    payload = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "sequence", "parameters": {
                "sequence_type": "protein", "value": seq,
                "identity_cutoff": 0.30, "evalue_cutoff": 1}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_accession_info.initial_release_date",
                "operator": "less", "value": cutoff}},
        ] + ([{"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_nonpolymer_instance_annotation.comp_id",
                "operator": "exact_match", "value": comp_id}}] if comp_id else
             [{"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.nonpolymer_entity_count",
                "operator": "greater_or_equal", "value": 1}}])},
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
    """PDB 형식 좌표. 없으면 mmCIF 를 받아 PDB 줄로 바꾼다.

    2023 이후 entry 와 큰 구조는 PDB 형식이 없다 — 1·2판에서 그 때문에
    4건이 '좌표 없음'으로 버려졌다(실행 51801545776).
    """
    f = cache / f"{pdb_id}.pdb"
    if f.exists():
        return f.read_text().splitlines()
    r = _get(RCSB_FILE.format(pdb_id=pdb_id))
    if r is not None and "ATOM" in r.text[:200000]:
        f.write_text(r.text)
        return r.text.splitlines()
    c = _get(RCSB_CIF.format(pdb_id=pdb_id))
    if c is None:
        return None
    lines = cif_to_pdb_lines(c.text)
    if not lines:
        return None
    f.write_text("\n".join(lines) + "\n")
    return lines


def cif_to_pdb_lines(text: str) -> list[str]:
    """mmCIF 의 atom_site 루프만 PDB 줄 모양으로 옮긴다(우리가 읽는 칸만)."""
    out: list[str] = []
    cols: dict[str, int] = {}
    in_loop = False
    for ln in text.splitlines():
        t = ln.strip()
        if t.startswith("_atom_site."):
            cols[t.split(".", 1)[1].split()[0]] = len(cols)
            in_loop = True
            continue
        if not in_loop:
            continue
        if not t or t.startswith(("#", "loop_", "_")):
            if out:
                break
            in_loop = bool(cols)
            continue
        p = t.split()
        if len(p) < len(cols):
            continue
        def g(name, default=""):
            i = cols.get(name)
            return p[i] if i is not None and i < len(p) else default
        if g("pdbx_PDB_model_num", "1") not in ("1", "."):
            continue
        rec = "HETATM" if g("group_PDB") == "HETATM" else "ATOM  "
        name = g("label_atom_id").strip('"')
        res = (g("auth_comp_id") or g("label_comp_id"))[:3]
        chain = (g("auth_asym_id") or g("label_asym_id"))[:1]
        num = (g("auth_seq_id") or g("label_seq_id"))
        alt = g("label_alt_id")
        alt = " " if alt in (".", "?") else alt[:1]
        el = (g("type_symbol") or "")[:2]
        try:
            x, y, z = float(g("Cartn_x")), float(g("Cartn_y")), float(g("Cartn_z"))
            n = int(num)
        except ValueError:
            continue
        out.append(f"{rec}{len(out)+1:5d} {name:<4s}{alt}{res:>3s} {chain}"
                   f"{n:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00"
                   f"          {el:>2s}")
    return out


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
        if not ln.startswith("HETATM") or not _comp_match(ln[17:20].strip(), comp_id):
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


def _comp_match(res: str, comp_id: str) -> bool:
    """성분 ID 비교. CIF 유래 줄은 PDB 칸 폭 때문에 3글자로 잘려 있다
    (A1IMH 같은 5글자 ID 가 2026년 entry 에 흔하다)."""
    res, comp_id = res.upper(), comp_id.upper()
    return res == comp_id or (len(comp_id) > 3 and res == comp_id[:3])


def ligand_instances(lines: list[str], comp_id: str) -> list[tuple[tuple, dict[str, np.ndarray]]]:
    """이 성분의 모든 인스턴스. 사본이 여럿인 구조에서 어느 것을 쓸지는
    중첩에 쓴 사슬과의 접촉으로 정한다 — 정답과 가까운 것을 고르면 베끼는 것이다."""
    by_key: dict[tuple, dict[str, np.ndarray]] = {}
    for ln in lines:
        if ln.startswith("ENDMDL"):
            break
        if not ln.startswith("HETATM") or not _comp_match(ln[17:20].strip(), comp_id):
            continue
        if ln[16] not in (" ", "A"):
            continue
        try:
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        except ValueError:
            continue
        by_key.setdefault((ln[21], ln[22:27]), {})[ln[12:16].strip()] = xyz
    return [(k, d) for k, d in by_key.items() if len(d) >= 5]


def ligand_block(lines: list[str], comp_id: str, pick: tuple | None = None) -> str | None:
    """리간드 한 인스턴스의 PDB 블록(원자 줄만). pick 으로 인스턴스를 지정한다."""
    out, key = [], None
    for ln in lines:
        if ln.startswith("ENDMDL"):
            break
        if not ln.startswith("HETATM") or not _comp_match(ln[17:20].strip(), comp_id):
            continue
        if ln[16] not in (" ", "A"):
            continue
        here = (ln[21], ln[22:27])
        if key is None and (pick is None or here == pick):
            key = here
        if key is not None and here == key:
            out.append(ln)
    return "\n".join(out) + "\nEND\n" if out else None


def nonpolymer_comp_ids(lines: list[str]) -> list[str]:
    """구조에 든 비고분자 성분 중 중원자 10개 이상인 것(흔한 용매 제외)."""
    from core.structure.fetch import COFACTOR_KEEP, SOLVENT
    counts: dict[str, int] = {}
    for ln in lines:
        if ln.startswith("ENDMDL"):
            break
        if not ln.startswith("HETATM"):
            continue
        res = ln[17:20].strip().upper()
        if res in SOLVENT or res in COFACTOR_KEEP:
            continue
        if (ln[76:78].strip().upper() or "C") == "H":
            continue
        counts[res] = counts.get(res, 0) + 1
    return [c for c, n in sorted(counts.items(), key=lambda kv: -kv[1]) if n >= 10]


def protein_atoms(lines: list[str]) -> np.ndarray:
    xyz = []
    for ln in lines:
        if ln.startswith("ENDMDL"):
            break
        if not ln.startswith("ATOM") or ln[16] not in (" ", "A"):
            continue
        if (ln[76:78].strip().upper() or "C") == "H":
            continue
        try:
            xyz.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        except ValueError:
            continue
    return np.array(xyz) if xyz else np.zeros((0, 3))


def contact_count(xyz: np.ndarray, prot: np.ndarray, cut: float = 4.5) -> int:
    if len(prot) == 0 or len(xyz) == 0:
        return 0
    d = np.linalg.norm(xyz[:, None, :] - prot[None, :, :], axis=2)
    return int((d <= cut).sum())


def chain_seq(ca: list[tuple[int, str, np.ndarray]]) -> str:
    return "".join(c for _, c, _ in ca)


def aligned_ca(a: list[tuple[int, str, np.ndarray]],
               b: list[tuple[int, str, np.ndarray]]) -> tuple[np.ndarray, np.ndarray]:
    """두 사슬의 Cα 짝을 **서열 정렬**로 잡는다.

    잔기 번호 맞추기는 쓰지 않는다 — 패밀리가 달라지면 번호가 어긋나고,
    첫 판(실행 51801117624)에서 템플릿이 있던 3건이 전부 그 때문에 버려졌다.
    """
    from Bio import Align
    al = Align.PairwiseAligner(mode="global", open_gap_score=-11,
                               extend_gap_score=-1, substitution_matrix=None,
                               match_score=2, mismatch_score=-1)
    try:
        aln = al.align(chain_seq(a), chain_seq(b))[0]
    except (ValueError, IndexError):
        return np.array([]), np.array([])
    pa, pb = [], []
    for (s1, e1), (s2, e2) in zip(aln.aligned[0], aln.aligned[1]):
        for k in range(e1 - s1):
            pa.append(a[s1 + k][2])
            pb.append(b[s2 + k][2])
    return np.array(pa), np.array(pb)


def kabsch(mob: np.ndarray, ref: np.ndarray):
    cm, cr = mob.mean(0), ref.mean(0)
    h = (mob - cm).T @ (ref - cr)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    rmsd = math.sqrt((((mob - cm) @ rot.T + cr - ref) ** 2).sum() / len(ref))
    return rot, cm, cr, rmsd


def superpose_all(tgt_lines, tpl_lines, min_pairs: int, top: int = 6):
    """사슬 짝마다의 중첩 변환을 좋은 순으로 돌려준다.

    한 짝만 보면 안 된다 — 동형 다량체에서 '가장 잘 맞는 사슬'이 리간드가
    든 사슬과 다를 수 있고, 그러면 포즈가 수십 Å 떨어진 곳에 놓인다
    (실행 51802444437 에서 22~55 Å). 여러 짝을 만들어 두고, 옮긴 리간드가
    **대상 단백질과 가장 많이 접촉하는** 조합을 고른다. 정답을 쓰지 않는
    기준이므로 예측 시점에 할 수 있는 선택이다.
    """
    tgt_ch, tpl_ch = chains_ca(tgt_lines), chains_ca(tpl_lines)
    fits: list[tuple] = []
    for ca in tgt_ch.values():
        if len(ca) < min_pairs:
            continue
        for tpl_cid, cb in tpl_ch.items():
            if len(cb) < min_pairs:
                continue
            pa, pb = aligned_ca(cb, ca)  # 템플릿 → 대상
            if len(pa) < min_pairs:
                continue
            fit = kabsch_trimmed(pa, pb)
            if fit is None:
                continue
            rot, cm, cr, r, used = fit
            fits.append((r, rot, cm, cr, used, tpl_cid,
                         np.array([x for _, _, x in cb]),
                         np.array([x for _, _, x in ca])))
    fits.sort(key=lambda f: f[0])
    return fits[:top]


def kabsch_trimmed(mob: np.ndarray, ref: np.ndarray, cycles: int = 5,
                   cut: float = 3.0, keep_min: int = 30):
    """이상치를 빼 가며 다시 맞춘다.

    여러 도메인이 움직인 단백질을 전체로 맞추면 RMSD 가 10 Å 을 넘고(실행
    51801545776 에서 13~15 Å) 포켓 중첩이 망가진다. 멀리 떨어진 짝을 빼고
    다시 맞추는 것이 구조 생물학에서 쓰는 보통 방법이다.
    """
    idx = np.arange(len(mob))
    rot = cm = cr = None
    r = float("inf")
    for _ in range(cycles):
        if len(idx) < keep_min:
            return None
        rot, cm, cr, r = kabsch(mob[idx], ref[idx])
        d = np.linalg.norm((mob[idx] - cm) @ rot.T + cr - ref[idx], axis=1)
        keep = d <= cut
        if keep.all() or keep.sum() < keep_min:
            break
        idx = idx[keep]
    return rot, cm, cr, r, int(len(idx))


def _apply(xyz: np.ndarray, rot, cm, cr) -> np.ndarray:
    return (xyz - cm) @ rot.T + cr


def pick_instance(insts, chain_ca: np.ndarray) -> tuple | None:
    """중첩에 쓴 사슬에 가장 가까이 붙은 리간드 인스턴스를 고른다.

    사본이 여럿인 구조에서 아무거나 집으면 40~70 Å 떨어진 사본을 옮겨 놓게
    된다(실행 51802004008). 정답이 아니라 **템플릿 쪽 사슬과의 접촉**으로
    고르므로 예측 시점에 할 수 있는 선택이다.
    """
    best = None
    for key, atoms in insts:
        xyz = np.array(list(atoms.values()))
        d = np.linalg.norm(xyz[:, None, :] - chain_ca[None, :, :], axis=2).min()
        if best is None or d < best[0]:
            best = (d, key, atoms)
    return best


def ligand_mol(block: str, comp_id: str, cache: Path):
    """PDB 블록 + 성분 사전(ideal SDF)으로 결합차수까지 맞춘 분자."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    ref = ideal_mol(comp_id, cache)
    mol = Chem.MolFromPDBBlock(block, removeHs=True, sanitize=False)
    if mol is None or ref is None:
        return None
    # **수소를 먼저 떼어낸다.** MolFromPDBBlock 의 removeHs 는 sanitize=False 면
    # 동작하지 않고, 수소가 남아 있으면 AssignBondOrdersFromTemplate 가 실패해
    # 방향족 고리가 포화 고리로 읽힌다 — 그러면 같은 분자인데도 RMSD 가
    # 계산되지 않는다(7FYM: 정답이 CC1CCC(...)로 읽혔다).
    if any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
        rw = Chem.RWMol(mol)
        for idx in sorted((a.GetIdx() for a in mol.GetAtoms()
                           if a.GetAtomicNum() == 1), reverse=True):
            rw.RemoveAtom(idx)
        mol = rw.GetMol()
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(ref, mol)
    except (ValueError, RuntimeError):
        try:
            Chem.SanitizeMol(mol)
        except Exception:  # noqa: BLE001 — 구조 파일 품질은 우리 손 밖이다
            return None
    return mol


def ideal_mol(comp_id: str, cache: Path):
    """성분 사전의 3D 이상 구조(ideal SDF). 예측 포즈의 출발점."""
    from rdkit import Chem
    f = cache / f"{comp_id}_ideal.sdf"
    if not f.exists():
        r = _get(RCSB_LIGAND_SDF.format(comp_id=comp_id))
        if r is None:
            return None
        f.write_text(r.text)
    supp = Chem.SDMolSupplier(str(f), removeHs=True, sanitize=True)
    for m in supp:
        if m is not None:
            return m
    return None


def mcs_transplant(query_comp: str, tpl_mol, cache: Path, min_mcs: int = 6):
    """대상 리간드의 3D 형태를 템플릿 리간드 위에 최대 공통 부분구조로 얹는다.

    실제 템플릿 기반 예측이 하는 일이다. 대상 리간드의 좌표는 쓰지 않는다 —
    쓰면 정답을 베끼는 것이 된다. 성분 사전의 이상 구조에서 출발한다.
    """
    from rdkit import Chem
    from rdkit.Chem import rdFMCS, rdMolAlign
    q = ideal_mol(query_comp, cache)
    if q is None or tpl_mol is None:
        return None, 0
    res = rdFMCS.FindMCS([q, tpl_mol], timeout=20,
                         ringMatchesRingOnly=True, completeRingsOnly=False)
    if res.canceled or res.numAtoms < min_mcs:
        return None, int(res.numAtoms or 0)
    patt = Chem.MolFromSmarts(res.smartsString)
    if patt is None:
        return None, int(res.numAtoms)
    # 템플릿 분자가 sanitize 되지 않은 채로 오면 RDKit 이 부분구조 탐색에서
    # RuntimeError("Pre-condition Violation") 를 던지고 실행 전체가 죽는다.
    # 한 건의 이상 구조 때문에 150건 집계를 날릴 이유가 없으므로 그 건만 버린다.
    try:
        mq, mt = q.GetSubstructMatch(patt), tpl_mol.GetSubstructMatch(patt)
    except (RuntimeError, ValueError):
        return None, int(res.numAtoms)
    if not mq or not mt or len(mq) != len(mt):
        return None, int(res.numAtoms)
    pred = Chem.Mol(q)
    try:
        rdMolAlign.AlignMol(pred, tpl_mol, atomMap=list(zip(mq, mt)))
    except (ValueError, RuntimeError):
        return None, int(res.numAtoms)
    return pred, int(res.numAtoms)


def symm_rmsd(pred, truth) -> float | None:
    """대칭 보정 RMSD. 같은 분자여야 한다(정렬은 하지 않는다)."""
    from rdkit.Chem import rdMolAlign
    try:
        return float(rdMolAlign.CalcRMS(pred, truth))
    except (ValueError, RuntimeError):
        return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--eval-set", required=True,
                    help="timesplit_kept_*.jsonl (pdb_id·scored_ligand 필요)")
    ap.add_argument("--cutoff", default="2023-06-01")
    ap.add_argument("--rmsd-pass", type=float, default=2.0)
    ap.add_argument("--min-pairs", type=int, default=40, help="중첩 최소 Cα 짝")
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
        comp = (row.get("scored_ligand")
                or (row.get("ligands") or [{}])[0].get("comp_id"))
        rec = {"pdb_id": pid, "comp_id": comp,
               "identity_band": row.get("identity_band"),
               "same": {"template": None, "identity": None, "rmsd": None,
                        "success": False, "reason": None},
               "mcs": {"template": None, "identity": None, "rmsd": None,
                       "mcs_atoms": None, "success": False, "reason": None}}
        seqs = entry_sequences(pid)
        tgt_lines = read_pdb(pid, cache)
        if not seqs or not comp or not tgt_lines:
            for k in ("same", "mcs"):
                rec[k]["reason"] = "서열·리간드·좌표 중 빠진 것이 있음"
            results.append(rec)
            continue
        truth_block = ligand_block(tgt_lines, comp)
        truth = ligand_mol(truth_block, comp, cache) if truth_block else None
        truth_named = ligand_atoms(tgt_lines, comp)
        if truth is None and len(truth_named) < 5:
            for k in ("same", "mcs"):
                rec[k]["reason"] = "정답 리간드를 못 읽음"
            results.append(rec)
            continue

        for mode in ("same", "mcs"):
            slot = rec[mode]
            tmpl = None
            for seq in seqs:
                got = find_template(seq, comp if mode == "same" else None,
                                    args.cutoff, exclude=pid)
                if got and (tmpl is None or got[1] > tmpl[1]):
                    tmpl = got
            if tmpl is None:
                slot["reason"] = ("같은 리간드를 가진 컷오프 이전 구조 없음"
                                  if mode == "same" else
                                  "닮은 컷오프 이전 구조 없음")
                continue
            slot["template"], slot["identity"] = tmpl[0], round(tmpl[1], 3)
            tpl_lines = read_pdb(tmpl[0], cache)
            if not tpl_lines:
                slot["reason"] = "템플릿 좌표 파일을 못 받음"
                continue
            fits = superpose_all(tgt_lines, tpl_lines, args.min_pairs)
            fits = [f for f in fits if f[0] <= args.max_ca_rmsd]
            if not fits:
                slot["reason"] = "쓸 만한 중첩 없음(Cα 짝 부족 또는 RMSD 과다)"
                continue
            tgt_prot = protein_atoms(tgt_lines)

            # 선택 규칙: **중첩이 가장 좋은 사슬 짝부터** 보고, 그 템플릿
            # 사슬에 가장 가까이 붙은 리간드 사본을 옮긴다. 옮긴 포즈가
            # 단백질에 닿지 않으면 다음 짝으로 넘어간다.
            # (접촉 수 최대화로 고르면 엉뚱한 자리에 깊이 묻힌 포즈를 집는다 —
            # 실행 51802956960 에서 0.883 Å 이던 사례가 52.8 Å 으로 망가졌다.)
            cand_best = None  # (접촉 수, pred, truth_mol, truth_named, 메타)
            for r_ca, rot, cm, cr, used, tpl_cid, tpl_chain_ca, tgt_chain_ca in fits:
                tgt_pick = pick_instance(ligand_instances(tgt_lines, comp), tgt_chain_ca)
                if tgt_pick is not None:
                    tb_t = ligand_block(tgt_lines, comp, pick=tgt_pick[1])
                    m = ligand_mol(tb_t, comp, cache) if tb_t else None
                    truth_here = m if m is not None else truth
                    truth_named_here = tgt_pick[2]
                else:
                    truth_here, truth_named_here = truth, truth_named

                comps = [comp] if mode == "same" else nonpolymer_comp_ids(tpl_lines)[:3]
                for tcomp in comps:
                    tpick = pick_instance(ligand_instances(tpl_lines, tcomp),
                                          tpl_chain_ca)
                    for key, atoms_xyz in ([(tpick[1], tpick[2])] if tpick else []):
                        tb = ligand_block(tpl_lines, tcomp, pick=key)
                        tmol = ligand_mol(tb, tcomp, cache) if tb else None
                        if tmol is None:
                            continue
                        tconf = tmol.GetConformer()
                        for a in range(tmol.GetNumAtoms()):
                            pos = tconf.GetAtomPosition(a)
                            x, y, z = _apply(np.array([pos.x, pos.y, pos.z]), rot, cm, cr)
                            tconf.SetAtomPosition(a, (float(x), float(y), float(z)))
                        if mode == "same":
                            pred, n_mcs = tmol, tmol.GetNumAtoms()
                        else:
                            pred, n_mcs = mcs_transplant(comp, tmol, cache)
                            if pred is None:
                                continue
                        xyz = pred.GetConformer().GetPositions()
                        cn = contact_count(np.asarray(xyz), tgt_prot)
                        meta = {"ca_rmsd": round(r_ca, 3), "ca_pairs": used,
                                "template_chain": tpl_cid, "mcs_atoms": n_mcs,
                                "contacts": cn, "template_ligand": tcomp,
                                "moved_named": {k: _apply(v, rot, cm, cr)
                                                for k, v in atoms_xyz.items()}}
                        if cn > 0 and (cand_best is None
                                       or n_mcs > cand_best[4]["mcs_atoms"]):
                            cand_best = (cn, pred, truth_here, truth_named_here, meta)
                if cand_best is not None:
                    break  # 중첩이 가장 좋은 짝에서 포즈를 얻었으면 끝
            if cand_best is None:
                slot["reason"] = ("템플릿 리간드를 못 읽음" if mode == "same"
                                  else "공통 부분구조가 6원자 미만")
                continue
            _, pred, truth_here, truth_named_here, meta = cand_best
            slot.update({k: v for k, v in meta.items() if k != "moved_named"})
            if meta["contacts"] == 0:
                slot["reason"] = "옮긴 포즈가 단백질에 닿지 않음"
                continue

            r = symm_rmsd(pred, truth_here) if truth_here is not None else None
            if r is None and mode == "same":
                # 폴백: 같은 comp_id 면 PDB 원자 이름이 같다. 대칭은 보정되지
                # 않으므로 널에 불리한(=예측에 유리한) 값이다.
                common = sorted(set(meta["moved_named"]) & set(truth_named_here))
                if len(common) >= 5:
                    moved = np.array([meta["moved_named"][a] for a in common])
                    true_xyz = np.array([truth_named_here[a] for a in common])
                    r = float(np.sqrt(((moved - true_xyz) ** 2).sum() / len(common)))
                    slot["rmsd_method"] = "원자 이름 대응(대칭 미보정)"
            if r is None:
                slot["reason"] = "RMSD 계산 실패(원자 대응 불일치)"
                continue
            slot["rmsd"] = round(r, 3)
            slot["success"] = r <= args.rmsd_pass

        results.append(rec)
        if i % 5 == 0 or i == len(rows):
            print(f"    {i}/{len(rows)} — same 성공 "
                  f"{sum(1 for r in results if r['same']['success'])} · mcs 성공 "
                  f"{sum(1 for r in results if r['mcs']['success'])}", flush=True)

    n = len(results)
    summary = {
        "eval_set": args.eval_set, "cutoff": args.cutoff,
        "rmsd_pass_angstrom": args.rmsd_pass, "n": n,
        "nulls": {}, "by_band": {}, "results": results,
        "limits": "템플릿이 없거나 포즈를 못 만든 경우는 실패로 센다(예측 모델은 "
                  "언제나 무언가를 내놓기 때문). RMSD 는 RDKit 대칭 보정값이며 "
                  "정렬 없이 좌표 그대로 비교한다.",
    }
    for mode in ("same", "mcs"):
        ok = sum(1 for r in results if r[mode]["success"])
        got = [r[mode]["rmsd"] for r in results if r[mode]["rmsd"] is not None]
        summary["nulls"][mode] = {
            "n_success": ok, "success_rate": round(ok / n, 4) if n else None,
            "n_with_pose": len(got),
            "median_rmsd": round(float(np.median(got)), 3) if got else None,
        }
    for r in results:
        b = r.get("identity_band") or "미상"
        d = summary["by_band"].setdefault(b, {"n": 0, "same": 0, "mcs": 0})
        d["n"] += 1
        d["same"] += int(r["same"]["success"])
        d["mcs"] += int(r["mcs"]["success"])
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")
    print(f"[=] 널 A(같은 리간드 복사) {summary['nulls']['same']['n_success']}/{n} · "
          f"널 B(부분구조 이식) {summary['nulls']['mcs']['n_success']}/{n} · "
          f"구간별 {summary['by_band']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
