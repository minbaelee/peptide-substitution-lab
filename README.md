# 펩타이드 치환 실험실

12개 아미노산으로 이루어진 인공 펩타이드에서 한 잔기를 바꾸면 pH 7 순전하와 평균 소수성이 얼마나 달라질까? 이 프로젝트는 기준 서열 `AKLEVGSFDAKL`과 네 가지 단일 치환(K2E, E4K, L3D, S7L)을 Biopython으로 분석한다. 같은 계산을 웹 브라우저 또는 Python에서 실행할 수 있다.

## 웹 실험실 실행

Python 3가 설치된 환경에서 저장소의 최상위 폴더를 열고 다음 명령을 실행한다.

```sh
python3 web/launch.py
```

Mac에서는 `web/실험실 열기.command`를 더블 클릭해도 된다. 브라우저가 열리면 다섯 서열을 자동 계산한다. 기준 서열의 **2번 K**를 선택하고 **순전하**와 **GRAVY**를 차례로 눌러 비교한다. FASTA를 수정해 다시 분석하거나 결과를 CSV와 PNG로 저장할 수 있다. 필요한 웹 실행 파일은 `web/dist/runtime/`에 포함되어 있다. [웹 실행 안내](web/README.md)

## Python 분석과 검증

```sh
cd analysis
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run_analysis.py
.venv/bin/python plot_results.py
.venv/bin/python test_peptide.py
.venv/bin/python verify_reproducibility.py
```

환경과 입력 조건은 [분석 실행 설명서](analysis/README.md)에 적혀 있다. [결과 CSV](analysis/summary.csv), [결과 해석](analysis/RESULTS.md), [검증 기록](analysis/test_results.txt), [AI 사용 기록](analysis/AI_USAGE.md)을 함께 볼 수 있다.

## 계산 결과

K2E에서 기준 대비 추정 순전하는 약 1.9962 e 감소하고 GRAVY는 약 0.0333 증가했다. pH 7에서 양전하성인 라이신이 음전하성인 글루탐산으로 바뀌고, Kyte–Doolittle 소수성 점수는 −3.9에서 −3.5로 높아지기 때문이다. 이 계산은 서열 기반 지표를 비교한다. 실제 구조나 생물학적 활성은 측정하지 않았다.

![다섯 펩타이드의 순전하와 평균 소수성 비교](analysis/peptide_comparison.png)
