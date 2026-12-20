# AI 신약 유기합성 기말 프로젝트 — 보티옥세틴

물질 하나를 정해 AI 모델에게 **합성 경로 · 합성 조건 · 산출율**을 예측하게 하고,
그 결과를 한국어 보고서로 정리한 작업이다.

표적은 **보티옥세틴**(vortioxetine, `Cc1ccc(Sc2ccccc2N2CCNCC2)c(C)c1`)이다.

## 이 저장소를 쓰는 법

에이전트에게 한 줄만 보내면 된다.

```
스킬을 사용해서 보고서를 작성해 줘
```

물질을 따로 알려 줄 필요가 없다. 나머지는 두 파일이 들고 있다.

| 파일 | 하는 일 |
|---|---|
| `AGENTS.md` | 저장소 루트. 에이전트가 묻지 않아도 읽는 자리다. 모델·설정·끝내는 방법을 적어 두고 `SKILL.md` 로 보낸다 |
| `skill/synthesis-report/SKILL.md` | 보고서를 어떻게 쓰는지. 읽을 파일, 절 구성, 문체, 분량, 금지 사항 |

보고서를 쓰는 모델과 설정은 `SKILL.md` 머리말에 적혀 있다.

| 항목 | 값 |
|---|---|
| 보고서 작성 모델 | `solar-pro-4` (AIMy 경로에서는 `solar-pro4`) |
| `reasoning_effort` | `medium` |
| context | 최대 (512K) |

`reasoning_effort`는 지정하지 않으면 꺼진 상태가 기본값이다. OpenCode를
쓴다면 `skill/synthesis-report/opencode-solar.example.json` 의 provider 항목을
기존 설정에 합치면 된다. API 키는 그 파일에 없고 환경변수로 받는다.

보고서를 쓴 다음에는 두 줄이 더 남는다. 에이전트가 스스로 돌리게 되어 있고,
돌릴 수 없는 환경이면 사람이 돌린다.

```
python skill/synthesis-report/scripts/check_numbers.py --report report/report.md --results results/vortioxetine
python skill/synthesis-report/scripts/md_to_docx.py --md report/report.md --out report/report.docx
```

첫 줄이 수치·문체·분량과 변환에서 깨지는 자리를 본다. 둘째 줄이 `report.docx`
와 `report.pdf` 를 만든다. **제출물은 PDF다.**

검사에서 지적이 나오면 **보고서 글을 직접 고치지 않는다.** `SKILL.md` 의 지시를
다듬고 다시 생성한다.

## 폴더 구성

```
AGENTS.md                       에이전트가 먼저 읽는 안내
skill/synthesis-report/
  SKILL.md                      보고서 작성 지침
  opencode-solar.example.json   OpenCode에서 Solar를 부르는 설정 예시
  scripts/                      모델 실행과 후처리 코드
  scripts/RUNNING_MODELS.md     모델을 처음부터 다시 돌리는 방법
results/vortioxetine/
  summary.json          보고서가 읽는 주 파일
  input.json            표적과 선정 근거
  names.json            구조식과 한글 이름
  review_flags.json     모델 출력에 대한 사람의 화학적 검토
  raw/                  각 모델의 원시 출력
  raw/route_candidates.json   경로 후보 25개와 선택 근거
  raw/extra/            가산점 분석 세 가지의 출력
  tables/               표로 옮기기 쉽게 정리한 것 (6개)
report/
  report.md / .docx / .pdf
  figures/              보고서에 넣은 그림 네 장
```

## 모델을 다시 실행하지 않는다

`results/vortioxetine/raw/` 에 있는 것은 **한 번 실행해서 얻은 출력 그대로**다.
보고서를 다시 만들 때 모델을 다시 돌리지 않는다.

까닭은 두 가지다. 첫째, 여섯 모델이 서로 충돌하는 다섯 개의 파이썬 환경과
3 GB가 넘는 가중치를 요구한다. 둘째, 재현해야 하는 것은 **보고서를 만드는
절차와 그 근거**이지 모델 실행 자체가 아니다.

모델을 직접 다시 돌리려면 `SKILL.md` 4절에 환경과 차례가 적혀 있다.

## 사용한 모델

| 역할 | 모델 | 저장소 | 실행 |
|---|---|---|---|
| 합성 경로 | AiZynthFinder 4.4.1 | https://github.com/MolecularAI/aizynthfinder | 완료 |
| 합성 경로 | SynthEx (submission) | https://github.com/schwallergroup/synthex/tree/submission | 미완료 |
| 합성 조건 | ASKCOS v2 context_recommender | https://gitlab.com/mlpds_mit/askcosv2/context_recommender | 완료 |
| 합성 조건 | Parrot | https://github.com/wangxr0526/Parrot | 완료 |
| 산출율 | Yield-BERT (rxn_yields) | https://github.com/rxn4chemistry/rxn_yields | 완료, 표적에는 적용 불가 |
| 산출율 | DRFP + 랜덤 포레스트 | https://github.com/reymond-group/drfp | 완료 |

SynthEx를 실행하지 못한 까닭은 `results/vortioxetine/raw/synthex_attempt.json`
에 세 가지로 나누어 적었다. 보고서 7절에서도 다룬다.

## 결과 요약

경로는 두 단계다. 2-브로모벤젠싸이올과 1-아이오도-2,4-다이메틸벤젠을 이어
중간체를 만들고, 거기에 피페라진을 붙여 보티옥세틴을 얻는다. 출발물질 셋은
모두 시판 재고에 있다.

조건은 두 모델 다 1순위에 화학적으로 성립하지 않는 조합을 올렸다. 갖추어진
조건은 3순위에서야 나왔고, 거기서 두 모델이 톨루엔과 BINAP으로 겹쳤다. 다만
ASKCOS는 2단계 세 후보 전부에 BINAP을 넣었으므로 이 겹침을 독립된 확인으로
읽을 수는 없다.

경로는 모델이 내놓은 25개 가운데 7번을 사람이 골랐다. 모델의 순위가 아니다.
상위 네 개는 1단계 경로였고, 거기에는 산출율 모델을 적용할 단계가 없다.
고르지 않은 경로까지 `results/vortioxetine/tables/route_candidates.csv` 에
모두 적어 두었다.

산출율은 2단계에만 값이 나왔다. DRFP 기반 모델이 **28.43 %**를 예측했고,
숲을 이루는 나무 1000그루의 표준편차는 **26.09 %포인트**였다. 1단계는 두 모델
모두 학습 범위를 벗어나 값을 내지 않았다.

## 조건을 따져본 결과

조건 모델이 낸 값을 그대로 쓰지 않고, 물리·화학으로 따져보았다.

| 무엇을 | 도구 | 결과 |
|---|---|---|
| 추천 온도에서 반응물의 상태 | EPI Suite MPBPWIN v1.44 | 피페라진은 녹는점이 106 °C(실험값)라 2단계 추천 온도 47~65 °C에서 고체다 |
| 염기가 산성 수소를 뗄 수 있는가 | MOPAC v23.2.6, PM6 + COSMO | 1단계는 가능하다. 2단계는 자유 분자만으로 판정할 수 없다 |
| 금속이 반응 자리에 다가갈 수 있는가 | RDKit ETKDG + MMFF94 | 중간체의 C–Br 자리만 가려져 있다 (브로모벤젠 0개 대 2.80개) |

세 결과가 모두 같은 쪽을 가리킨다. 2단계는 조건 모델이 제시한 것보다 까다로운
반응이다.

## 검증

각 모델을 돌리기 전에, 수업 교안과 예시에 수치가 적힌 반응을 같은 설정으로
먼저 돌려 우리 실행이 맞는지 확인했다. 결과는
`results/vortioxetine/tables/model_checks.csv` 와
`results/vortioxetine/tables/extra_analyses.csv` 에 있다.
