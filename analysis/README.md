# 단일 아미노산 치환이 펩타이드 물리화학적 특성에 미치는 영향

12 aa 교육용 인공 펩타이드의 한 잔기를 바꾸었을 때 pH 7 추정 순전하와 평균 소수성 지표가 어떻게 달라지는지 비교한다. 실제 단백질이나 환자에서 추출한 데이터가 아니다. 기존 대화에서 정한 기준 서열과 네 변이를 사용했다.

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
안내서의 목표 환경은 Python 3.12.14 / Biopython 1.88 / Matplotlib 3.10.8이다. 1.88 설치 시 현재 설치 경로에서 배포판을 찾지 못했다. 기존 수업 환경은 변경하지 않고 별도 `.venv`에 사용 가능한 버전을 설치했다. 목표 환경에서의 실행은 미검증이며, 제출 환경의 버전 요건은 별도 확인해야 한다. `requirements.txt`는 실제 실행 환경의 pip freeze 기록이다.

## 실행 방법

터미널에서 이 README가 있는 `peptide_project` 폴더로 이동한 뒤 실행한다. 이미 구성된 환경에서는 설치 단계를 생략할 수 있다.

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
레코드 번호는 1부터, 길이는 aa 단위다. K/E 개수는 정수, 순전하/GRAVY는 실수다. CSV에서는 문자열로 읽히므로 그래프 단계에서 float로 변환한다. 분석 함수는 표준 아미노산 20종의 비어 있지 않은 서열을 다루며, 파일 분석 단계는 이 프로젝트의 고정 ID와 단일 치환 설계를 추가 검사한다. 전체 5종이 갖추어졌는지는 기본 데이터 연결 테스트에서 검사한다. 분석기는 일부 레코드만 있는 파일도 검사할 수 있다.

## 오류 정책

앞뒤 공백 제거·대문자화 → 빈 서열 → 비표준 문자 → 중복 ID → 설계 검사 순서로 첫 실패만 기록한다. 설계 검사는 알 수 없는 ID, 길이 불일치, 기준 불일치, 치환 수가 1이 아닌 경우, ID와 실제 치환 불일치를 구분한다. 오류행도 원래 순서와 `record_no`, 정규화한 서열 및 길이를 남기되 K/E 개수와 계산값은 빈 값으로 둔다. 중복 ID는 두 번째 등장부터 오류로 처리한다. 첫 레코드가 잘못되어도 ID를 사용한 것으로 본다.

SeqIO는 FASTA 내부 공백을 제거할 수 있으므로 원문 전체의 엄격한 서식 검사기는 아니다. 빈 파일과 첫 헤더 앞 쓰레기 문자는 예외로 중단한다. 알 수 없는 ID는 생물학적으로 잘못되었다는 뜻이 아니라 이 과제 설계 밖이라는 뜻이다. 그래프는 오류행을 제외하고 해당 번호를 출력하며, 정상 행이 없으면 `No valid rows` 그림을 저장해 오래된 결과의 혼동을 막는다. 열 이름 불일치, 빈 숫자, NaN/무한대는 거부한다.

## 검증과 결과

`test_step1.py`는 첫 함수의 기본 동작을 검사한다. `test_peptide.py`는 12개 검사 묶음으로 조성·GRAVY 독립 기준, 순전하 독립 산술, 변화량, 정규화, 최소 입력, 오류 문자, 변이 설계, 실제 FASTA/CSV, 중복·빈 레코드, 빈·잘못된 파일, 그래프 전달값, CSV 오류를 검사한다. 결과 로그는 `test_results.txt`에 있다. 부동소수점 비교 허용오차는 1e-10이다.

`verify_reproducibility.py`는 출력 없는 임시 작업 사본에 입력과 코드만 복사하고 README 순서대로 재실행한다. CSV 모든 행·열·값과 PNG 픽셀을 비교한다. 같은 설치 환경을 재사용하는 검사이며, 새 환경 설치나 다른 운영체제 재현성을 보증하지 않는다. 구체적 결과는 `reproducibility_results.txt`에 남는다. 그래프의 라벨·부호·수치·잘림은 별도로 직접 시각 확인했다.

해석은 `RESULTS.md`, 계산 기준 및 학습 참여 항목은 `LEARNING_LOG.md`, AI 작업 범위는 `AI_USAGE.md`를 참조한다. 학생 본인의 설명·수정·직접 실행은 AI 실행과 구분하며 완료했다고 대신 기록하지 않았다.

## 자료 출처

- 교수자 안내서: Biology_Vibe_Coding_Self_Study_Guide.docx, 2026-11-03. 현재 Downloads의 동일 파일명 문서를 읽음. 원본은 수정하지 않았다. 안내서 9절 최소 5개 테스트, 13절 기록·재현성, 14절 완료 기준을 반영했다. 원본은 이 배포 폴더에 재배포하지 않는다.
- [Biopython 1.85 ProteinAnalysis](https://biopython.org/docs/1.85/api/Bio.SeqUtils.ProtParam.html): 조성, charge_at_pH, gravy. API의 척도 인수 철자는 `KyteDoolitle`이다.
- [Biopython pKa 모형 소스](https://github.com/biopython/biopython/blob/biopython-185/Bio/SeqUtils/IsoelectricPoint.py): 설치된 1.85의 상수도 직접 대조했다.
- [Kyte–Doolittle 점수](https://github.com/biopython/biopython/blob/biopython-185/Bio/SeqUtils/ProtParamData.py).
- [OpenStax Biology 2e 3.4 Proteins](https://openstax.org/books/biology-2e/pages/3-4-proteins): 측쇄의 성질, 단백질 구조와 기능. 공개 자료는 원문 링크로 참조하며 내용을 재배포하지 않는다.

기본 DNA 번역 실습의 학생 수행 여부, 별도 제출 기한·형식·평가 기준은 이번 작업에서 확인하지 않았다.
