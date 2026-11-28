# 단일 아미노산 치환이 펩타이드 물리화학적 특성에 미치는 영향

12 aa 교육용 인공 펩타이드의 한 잔기를 바꾸었을 때 pH 7 추정 순전하와 평균 소수성 지표가 어떻게 달라지는지 비교한다. 실제 단백질이나 환자에서 추출한 데이터가 아니다. 기준 서열 한 개와 네 변이를 사용했다.

## 입력과 가정

| ID | 서열 | 치환 |
|---|---|---|
| reference | AKLEVGSFDAKL | 없음 |
| variant_K2E | AELEVGSFDAKL | 2번 K → E |
| variant_E4K | AKLKVGSFDAKL | 4번 E → K |
| variant_L3D | AKDEVGSFDAKL | 3번 L → D |
| variant_S7L | AKLEVGLFDAKL | 7번 S → L |

위치는 1부터 센다. pH는 7.0으로 고정한다. 자유 N·C 말단을 가진 선형 펩타이드이며 말단 보호·고리화·번역 후 변형은 가정하지 않는다. GRAVY는 Kyte–Doolittle 잔기 점수의 산술평균이고 무차원이다. 전하는 기본전하 e 단위의 모형 추정값이며 개별 분자의 정수 전하 실측치가 아니다.

## 실제 실행 환경

2026-11-19 이 작업에서 확인: Python 3.9.6, Biopython 1.85, Matplotlib 3.9.4, NumPy 2.0.2, macOS 26.6 arm64.
`requirements.txt`는 해당 환경의 패키지 버전을 기록한다.

## 실행 방법

터미널에서 이 README가 있는 `analysis` 폴더로 이동한 뒤 실행한다. 이미 구성된 환경에서는 설치 단계를 생략할 수 있다.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python test_step1.py
.venv/bin/python run_analysis.py
.venv/bin/python plot_results.py
.venv/bin/python test_peptide.py
.venv/bin/python verify_reproducibility.py
```

Windows에서는 `.venv/bin/python` 대신 `.venv\Scripts\python.exe`를 사용한다. Windows 실행 자체는 미검증이다. 스크립트의 기본 입력·출력 경로는 현재 작업 폴더 기준이다. 분석과 그래프 스크립트는 `--input`, `--output`으로 다른 경로도 받을 수 있다. 같은 출력 이름은 재실행하면 덮어쓴다.

## 파일과 처리 흐름

`peptides.fasta` → `peptide_tools.py`의 한 서열 분석과 설계 검사 → `run_analysis.py`가 `summary.csv` 저장 → `plot_results.py`가 CSV를 다시 읽어 `peptide_comparison.png` 저장.

CSV 열 순서: `record_no,sequence_id,sequence,aa_length,status,K_count,E_count,charge_pH7,gravy`.
레코드 번호는 1부터, 길이는 aa 단위다. K/E 개수는 정수, 순전하/GRAVY는 실수다. CSV에서는 문자열로 읽히므로 그래프 단계에서 float로 변환한다. 분석 함수는 표준 아미노산 20종의 비어 있지 않은 서열을 다룬다. 기본 실행은 입력에서 `reference`라는 ID를 찾고, 없으면 첫 레코드를 기준으로 정한다. 다른 레코드는 같은 길이이고 한 자리 이상 다르면 비교할 수 있다. 원래 다섯 예제의 고정 ID와 치환 위치까지 검사하려면 `--example-design`을 추가한다.

## 입력 오류

FASTA의 ID는 헤더의 첫 단어다. 빈 ID·빈 서열·비표준 문자·중복 ID는 결과표에서 오류가 된다. 일반 비교는 한 자리 이상 다른 모든 같은 길이 서열을 처리한다. 기준과 같은 서열이나 길이가 다른 서열은 오류로 표시한다. 기준 자체에 오류가 있으면 해당 기준으로 변화를 계산할 수 없다. 오류 행은 입력 순서대로 남기고 계산값은 비운다. 빈 파일과 첫 헤더 앞의 잘못된 텍스트는 예외로 중단한다. 그래프는 오류행을 제외하고 해당 번호를 출력하며, 정상 행이 없으면 `No valid rows` 그림을 저장해 오래된 결과의 혼동을 막는다. 열 이름 불일치, 빈 숫자, NaN/무한대는 거부한다.

## 검증과 결과

`test_step1.py`는 첫 함수의 기본 동작을 검사한다. `test_peptide.py`는 12개 검사 묶음으로 조성·GRAVY 독립 기준, 순전하 독립 산술, 변화량, 정규화, 최소 입력, 오류 문자, 변이 설계, 실제 FASTA/CSV, 중복·빈 레코드, 빈·잘못된 파일, 그래프 전달값, CSV 오류를 검사한다. 결과 로그는 `test_results.txt`에 있다. 부동소수점 비교 허용오차는 1e-10이다.

`verify_reproducibility.py`는 파일을 빈 임시 폴더에 복사하고 실제 명령으로 예제와 새 FASTA를 실행한다. 예제 CSV의 레코드 정보는 일치해야 하며, 두 실수 열의 절대 허용오차는 1e-10이다. 같은 환경에서 두 번 그린 예제 PNG의 픽셀도 비교한다. 새 FASTA의 치환 두 개는 별도로 계산한 전하·GRAVY 변화량과 비교하고 PNG를 디코딩할 수 있는지 검사한다. [검증 기록](reproducibility_results.txt)에 실행 환경과 결과를 적었다.

[결과 해석](RESULTS.md)과 [계산 근거](LEARNING_LOG.md)에서 치환별 변화량을 확인할 수 있다.

## 자료 출처

- [Biopython 1.85 ProteinAnalysis](https://biopython.org/docs/1.85/api/Bio.SeqUtils.ProtParam.html): 조성, charge_at_pH, gravy. API의 척도 인수 철자는 `KyteDoolitle`이다.
- [Biopython pKa 모형 소스](https://github.com/biopython/biopython/blob/biopython-185/Bio/SeqUtils/IsoelectricPoint.py): 설치된 1.85의 상수도 직접 대조했다.
- [Kyte–Doolittle 점수](https://github.com/biopython/biopython/blob/biopython-185/Bio/SeqUtils/ProtParamData.py).
- [OpenStax Biology 2e 3.4 Proteins](https://openstax.org/books/biology-2e/pages/3-4-proteins): 측쇄의 성질, 단백질 구조와 기능. 공개 자료는 원문 링크로 참조하며 내용을 재배포하지 않는다.

## 두 자리의 순서가 바뀐 접힘 사례

`python run_analysis.py --input trpzip.fasta --output trpzip.csv`로 전체 지표를 재계산한다. 차이는 6번 G→N, 7번 N→G다. 웹에서 두 실험 구조를 열고 중앙 회전을 비교할 수 있다. [실험 조건과 출처](AFFINITY_DATA.md)
