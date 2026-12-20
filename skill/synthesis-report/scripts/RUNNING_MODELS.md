# 모델을 처음부터 다시 돌리는 방법

`results/<이름>/summary.json` 이 **없을 때만** 이 문서를 따른다.
있으면 보고서는 저장된 출력만 읽어서 쓴다. `SKILL.md` 1절에 적힌 대로다.

## 환경

여섯 모델은 서로 맞지 않는 패키지를 요구한다. 한 환경에 모두 담을 수 없어
모델마다 따로 만든다.

| 환경 | 파이썬 | 주요 패키지 | 쓰는 스크립트 |
|---|---|---|---|
| `aizynth` | 3.12 | aizynthfinder 4.4.1, rdkit 2023.9.6, numpy 1.26, pyarrow 20, python-docx | `search_route.py`, `build_route_files.py`, `route_candidates.py`, `accessibility_3d.py`, `mopac_pka.py`, `epi_suite_state.py`, `collect_results.py`, `make_figures.py`, `check_numbers.py`, `md_to_docx.py` |
| `askcos` | 3.8.17 | tensorflow-cpu 2.7.4, fastapi 0.95.1, pydantic 1.10.12, rdkit 2020.09.5 | `askcos_client.py` |
| `parrot` | 3.7.15 | torch 1.13.1, transformers 4.18.0, simpletransformers 0.63.6, rxnfp 0.1.0 | `parrot_run.py`, `yieldbert_predict.py` |
| `drfp` | 3.11 | drfp 0.3.7, scikit-learn | `drfp_yield.py` |

## 차례

### 1. 경로 탐색

`search_route.py` 로 AiZynthFinder를 돌린다. 기본 설정(USPTO 정책, ZINC 재고)을
쓰고 `--seed 42` 를 준다.

씨앗을 반드시 고정한다. 이 프로그램은 설정 파일에 난수 씨앗 항목이 없고 전역
난수를 쓴다. 고정하지 않으면 같은 입력에도 경로 순서가 달라진다.

### 2. 경로 후보 정리와 선택

`route_candidates.py` 가 내보낸 경로 전체를 훑어, 경로마다 단계 수와 출발물질,
그리고 C–N 결합을 만드는 단계가 팔라듐을 정말 필요로 하는지를 적는다.

마지막 항목이 중요하다. 산출율 모델 두 종은 팔라듐 촉매 C–N 커플링으로만
학습되었다. 아릴 플루오라이드는 팔라듐 없이도 치환되므로(SNAr) 겉보기에
비슷해도 학습 범위 밖이다.

**경로는 사람이 고른다. 모델의 순위로 고르지 않는다.** 고른 뒤 왜 그것을
골랐는지 `route_candidates.json` 의 `selection` 에 적는다. 이 기록이 없으면
보고서가 "모델이 이 경로를 냈다"고만 쓰게 되어 사실과 달라진다.

`build_route_files.py` 가 원자 보존과 단계 연결을 검사한 뒤
`raw/route_reactions.json` 을 쓴다. 검사에 걸리면 파일을 쓰지 않는다.

### 3. 합성 조건

`askcos_client.py` 로 ASKCOS 서비스에 묻고, `parrot_run.py` 로 Parrot을 돌린다.

두 스크립트 모두 교안에 수치가 적힌 대조 반응을 함께 돌려 우리 실행이 맞는지
먼저 확인한다.

ASKCOS는 Docker 없이도 돈다. 저장소의 Dockerfile이 `uvicorn app.main:app`
한 줄을 실행할 뿐이므로, `askcos` 환경에서 같은 명령을 직접 띄우면 된다.
모델 경로는 환경변수 `app_V2_DIR` 로 지정한다.

### 4. 산출율

`drfp_yield.py` 와 `yieldbert_predict.py` 를 돌린다.

둘 다 적용 판정을 먼저 기록한다. 판정은 두 가지를 본다. 반응 유형이 학습 범위
안인가, 그리고 입력 구성이 학습 입력과 같은가. 둘 중 하나라도 어긋나면 수치를
내지 않는다.

### 5. 조건을 물리·화학으로 따져보기

세 스크립트 모두 `aizynth` 환경에서 돈다. 결과는 `raw/extra/` 에 쓴다.
셋 다 건너뛰어도 보고서는 만들어진다.

- `epi_suite_state.py` — 녹는점·끓는점을 조회해 추천 온도에서의 상태를 본다.
  인터넷이 필요하다 (episuite.dev 공개 API).
- `mopac_pka.py` — 염기가 산성 수소를 뗄 수 있는지 본다. MOPAC이 필요하다.
  `--mopac` 으로 실행 파일 경로를 준다.
- `accessibility_3d.py` — 반응 중심에 금속이 다가갈 수 있는지 본다.
  RDKit만 있으면 된다.

### 6. 취합

`collect_results.py` 가 `summary.json` 과 표 여섯 개를 만든다.
`raw/extra/` 와 `raw/route_candidates.json` 이 있으면 함께 넣는다.

### 7. 그림

`make_figures.py` 가 그림 네 장을 만든다. 가산점 분석 결과가 없으면 그림 4는
건너뛴다.

## 막혔을 때

멈추지 말고 `results/<이름>/raw/<모델>_attempt.json` 에 무엇을 어디까지 했고
무엇에 막혔는지 적는다. 그 기록이 보고서 7절의 재료가 된다.

실패도 결과다. 숨기지 않는다.
