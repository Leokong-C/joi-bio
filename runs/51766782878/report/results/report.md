# Joi_bio — 신장 타깃 가상 스크리닝 보고서

생성 2026-12-25 10:20 UTC · 타깃 14개

## 요약

| 타깃 | 질환 | 구조 | 포켓 신뢰도 | 검증 | 후보 |
| --- | --- | --- | --- | --- | --- |
| EPAS1 | ccRCC | — | — | — | — |
| EGLN1 | CKD_anemia | RCSB | high | — | — |
| HCRTR1 | none_benchmark_only | — | — | — | — |
| MET | papillary_RCC | — | — | — | — |
| REN | hypertension_renal_protection | — | — | — | — |
| VHL | ccRCC | — | — | — | — |
| CFD | C3G_IgAN | — | — | — | — |
| SLC5A2 | CKD_DKD | — | — | — | — |
| CA9 | ccRCC | — | — | — | — |
| AXL | RCC_TKI_resistance | — | — | — | — |
| NLRP3 | kidney_fibrosis | — | — | — | — |
| KEAP1 | oxidative_stress_CKD | — | — | — | — |
| APOL1 | FSGS_CKD | — | — | — | — |
| KCNJ1 | hypertension_diuresis | — | — | — | — |

**실행 1/14, 검증 통과 0.** 검증을 통과한 타깃의 후보만 실험 검증 대상으로 제안합니다.

### 방법의 한계

- 리지드 수용체 도킹입니다. 측쇄 유연성과 유도 적합을 반영하지 않습니다.
- Vina 스코어링 함수는 금속 배위(CA9)와 단백질-단백질 계면(KEAP1, VHL)을 과소평가하는 경향이 있습니다. 이들 타깃의 낮은 농축도는 파이프라인 결함이 아니라 방법의 알려진 한계일 수 있습니다.
- 리간드 프로토네이션 상태는 ChEMBL 표기를 그대로 사용했으며 pH 7.4 기준으로 재계산하지 않았습니다.
- ADMET 값은 경험적 rule 기반이며 학습된 예측 모델이 아닙니다.

## EPAS1 (HIF-2a)

- 질환: ccRCC · 분류: transcription_factor
- 선정 근거: VHL 결손 ccRCC의 핵심 구동자. belzutifan 승인 → 최상의 양성 대조군.
- **상태: 미실행**

## EGLN1 (PHD2)

- 질환: CKD_anemia · 분류: dioxygenase
- 선정 근거: CKD 빈혈 치료제(록사두스타트 등)의 표적. ChEMBL 강 889 / 약 862 로 양쪽이 두텁다. 2-OG 포켓.
- 구조: RCSB 2HBT, 1.6 Å · 체인 A · 원자 1772
- 포켓: cocrystal_ligand (신뢰도 high) — UN9 (19 heavy atoms) 기준
- 보조인자 유지: FE2
- 사전 식별 리스크: 활성이 Fe2+ 를 킬레이트한다. Vina 계열은 금속 배위 채점이 약하다.

**검증: ABSTAIN** — 대조군이 없다. 절대 문턱은 0/3 통과이나, 이 문턱은 벤치마크와 유사도 0.07 인 구조도 통과시킨 전력이 있다(EPAS1 대조군 3H82: EF1% 8.17, AUC 0.716, BEDROC 0.300 — 당시 절대 EF1% 5.0 문턱을 넘었다. nEF1% 0.40 으로 바꾼 뒤 이 사례는 0.200 으로 미달하지만, 문턱 하나로 구조 선택 편향을 분리할 수 없다는 점은 그대로다). 닮지 않은 구조에 같은 라이브러리를 도킹해 비교하기 전에는 이 수치가 도킹 실력인지 구조 선택 덕인지 말할 수 없다.

| 지표 | 값 | 임계값 |
| --- | --- | --- |
| EF1% | 0.0 | — |
| nEF1% | 0.0 | ≥ 0.4 |
| EF5% | 0.774 | — |
| AUC | 0.4529 | ≥ 0.7 |
| BEDROC | 0.1289 | ≥ 0.3 |
| 화합물 수 | 362 (활성 52) | 활성 ≥ 10 |

라이브러리에 없는 벤치마크: daprodustat, molidustat, roxadustat, vadadustat

후보를 보고하지 않습니다. 검증을 통과하지 못한 예측은 근거가 없습니다.

## HCRTR1 (OX1R)

- 질환: none_benchmark_only · 분류: gpcr
- 선정 근거: Butkiewicz HTS 실측 비활성 216,927개. 기억 베이스라인 0/3, 사소한 기술자 최대 AUC 0.550. X선 홀로 구조 14개로 양팔 비교가 가능하다.
- **상태: 미실행**

## MET

- 질환: papillary_RCC · 분류: kinase
- 선정 근거: 유두상 신세포암 주요 구동 키나제. ATP 포켓 → 도킹 난이도 낮음.
- **상태: 미실행**

## REN (renin)

- 질환: hypertension_renal_protection · 분류: aspartic_protease
- 선정 근거: 깊은 아스파트산 단백질분해효소 포켓 — 리지드 도킹에 가장 유리. ChEMBL 강 2,083 / 약 615.
- **상태: 미실행**

## VHL

- 질환: ccRCC · 분류: e3_ligase
- 선정 근거: PROTAC 리크루터로 결합 데이터 풍부. PPI 계면이라 난이도 상한 측정용.
- **상태: 미실행**

## CFD (complement_factor_D)

- 질환: C3G_IgAN · 분류: serine_protease
- 선정 근거: 보체 대체경로 신장질환 표적. 약한 화합물 풀이 2,082종으로 가장 두텁다.
- **상태: 미실행**

## SLC5A2 (SGLT2)

- 질환: CKD_DKD · 분류: transporter
- 선정 근거: 신보호 효과 입증된 최대 성공 사례. 막단백질 벤치마크.
- **상태: 미실행**

## CA9 (CAIX)

- 질환: ccRCC · 분류: enzyme
- 선정 근거: ccRCC 특이 표면 마커. 아연 활성부위 → 금속 배위 도킹 검증.
- **상태: 미실행**

## AXL

- 질환: RCC_TKI_resistance · 분류: kinase
- 선정 근거: RCC의 TKI 내성·전이 관여. 차세대 병용 타깃.
- **상태: 미실행**

## NLRP3

- 질환: kidney_fibrosis · 분류: inflammasome
- 선정 근거: 신장 염증·섬유화 핵심. NACHT 도메인 알로스테릭 포켓.
- **상태: 미실행**

## KEAP1

- 질환: oxidative_stress_CKD · 분류: ppi
- 선정 근거: Nrf2 경로. PPI 타깃이라 리지드 도킹의 한계 측정용.
- **상태: 미실행**

## APOL1

- 질환: FSGS_CKD · 분류: pore_forming
- 선정 근거: G1/G2 위험 변이 기반 CKD. inaxaplin 등 신규 영역 → 화이트스페이스.
- **상태: 미실행**

## KCNJ1 (ROMK)

- 질환: hypertension_diuresis · 분류: ion_channel
- 선정 근거: 신규 이뇨 타깃. 심혈관 부작용 적음.
- **상태: 미실행**
