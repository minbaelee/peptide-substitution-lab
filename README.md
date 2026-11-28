# 펩타이드 치환 실험실

아미노산의 종류나 순서가 바뀌면 펩타이드의 어느 부분이 달라질까? 같은 길이의 두 서열을 정렬해 바뀐 자리를 표시하고, 곁사슬의 성질을 해석한다.

**발표 시연**은 [접힘 실험 예제](https://peptide-substitution-lab-minbya.vrbc8hbspd.chatgpt.site/?example=trpzip#interpretation)에서 시작한다. trpzip1과 trpzip2는 글리신과 아스파라긴의 순서만 다르다. 두 서열의 평균 소수성은 같다. 연구진이 NMR로 확인한 두 구조는 모두 β-헤어핀이며, 사슬 가운데가 꺾이는 형태와 열변성 실험에서 관찰한 안정성이 달랐다. 그림의 주황색은 6·7번, 붉은 점은 6번 주사슬 카보닐 산소다. 화면에서 각 실험 구조를 열어 회전시킬 수 있다. 임의 입력에는 서열로 확인한 결과만 표시한다. [원 논문 그림 3B·표 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC33255/) · [공개 FASTA 예제](analysis/trpzip.fasta)

## 만든 펩타이드를 3D로 보기

웹에서 **선택한 변이 3D 보기**를 누르면 실험실에서 만든 서열의 원자 모형이 열린다. PDB 파일 없이 직접 서열을 입력해도 된다. 기준과 같은 길이이면 바뀐 잔기를 주황색으로 표시한다. 마우스로 돌리고, 사슬과 잔기를 골라 확대할 수 있다. [3D 화면 열기](https://peptide-substitution-lab-minbya.vrbc8hbspd.chatgpt.site/structure.html)

**서열 모형**은 1~200개의 표준 아미노산에 이상화된 펼친 사슬 또는 α나선 골격과 기본 곁사슬 배치를 적용한다. 실제 접힘, 잔기 노출도 및 결합 자유에너지는 이 모형으로 추정하지 않는다. **PDB 파일 열기**에서는 사용자가 선택한 파일의 원자 좌표를 사용한다. 다른 출처에서 계산한 구조 파일도 PDB 좌표로 표시한다. 여러 모델 중 첫 번째를 표시하며, 입력 한도는 10 MiB와 모델당 60,000개 원자 좌표다. 유비퀴틴 예제와 뷰어 라이브러리는 오프라인 ZIP에 포함돼 있다. [1UBQ 구조 출처](https://www.rcsb.org/structure/1UBQ) · [3Dmol.js](https://3dmol.org/)

## 실험값으로 비교하는 결합 친화도

공개 웹 실험실의 [결합 분석 화면](https://peptide-substitution-lab-minbya.vrbc8hbspd.chatgpt.site/affinity.html)을 열거나, 아래의 로컬 실행 방법으로 시작한다.

웹의 **결합 분석**에서 공개된 6잔기 펩타이드 290종의 측정 해리상수(Kd)를 비교한다. 같은 단백질에 대한 Kd가 작을수록 친화도가 높다. 기본 기준 `HFFTRF`에서 `HFFTRL`을 선택하면 한 자리가 다르고 Kd 비는 3.05배다. `AFDTYL`은 네 자리가 다르지만 비는 1.09배다. 산점도, 순위상관과 41,905개 쌍의 거리별 중앙 배율을 재계산한다. 별도 문헌 사례에서는 12잔기 펩타이드의 아미노산 순서와 열변성 온도의 관계를 살펴본다.

**내 CSV 입력**에서 같은 결합 상대와 조건의 데이터를 넣을 수 있다. 필수 열은 `sequence_id,sequence,kd_uM`이다. Python에서는 아래 명령으로 같은 분석을 재현한다. [데이터 출처와 계산 원리](analysis/AFFINITY_DATA.md)

```sh
cd analysis
python affinity_analysis.py --input affinity_example.csv --reference HFFTRF --output affinity_results.csv
python test_affinity.py
```

위 명령은 아래에서 설명하는 패키지를 설치한 Python 환경에서 실행한다.

## 웹 실험실 실행

GitHub의 **Code → Download ZIP**으로 받은 파일을 모두 풀고, Python 3와 최신 브라우저가 있는 컴퓨터에서 압축을 푼 폴더를 연다. Mac·Linux에서는 다음 명령을, Windows에서는 `py -3 web/launch.py`를 실행한다. 웹 방식은 분석 패키지를 따로 설치할 필요가 없다.

```sh
python3 web/launch.py
```

Mac에서는 `web/실험실 열기.command`를 더블 클릭해도 된다. 브라우저가 열리면 다섯 서열을 자동 계산한다. 기준 서열의 **2번 K**를 선택하고 **순전하**와 **GRAVY**를 차례로 눌러 비교한다. **내 서열로 실험**에서 기준과 치환을 지정하거나 **파일 열기**로 새 FASTA를 골라 **분석 실행**을 누른다. 결과를 CSV와 PNG로 저장할 수 있다. 필요한 웹 실행 파일은 `web/dist/runtime/`에 포함되어 있다. [웹 실행 안내](web/README.md)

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

Python 분석은 3.12로 검증했다. Windows에서는 `py -3.12 -m venv .venv`로 환경을 만들고 위 명령의 `.venv/bin/python`을 `.venv\Scripts\python.exe`로 바꾼다.

### 다른 데이터로 확인하기

웹에서 [새 FASTA](analysis/new_peptides.fasta)를 열거나, 위와 같은 `analysis` 폴더에서 다음 명령을 실행한다. 마지막 두 명령의 파일명으로 자신의 FASTA와 출력 위치를 지정할 수 있다.

```sh
.venv/bin/python run_analysis.py --input new_peptides.fasta --output new.csv
.venv/bin/python plot_results.py --input new.csv --output new.png
```

기준 `GASGKT`와 두 변이가 모두 정상으로 표시된다. S3L의 순전하 변화량은 0, GRAVY 변화량은 +0.7667이다. K5E에서는 순전하가 약 1.9962 e 감소한다. FASTA에서 `reference`라는 ID가 있으면 그 서열, 없으면 첫 레코드가 기준이다. 나머지 레코드에는 원하는 이름을 쓰고, 각각 기준과 길이가 같고 한 자리 이상 다르게 입력한다. 길이가 다른 레코드는 치환 위치를 정하지 않고 오류로 표시한다.

환경과 입력 조건은 [분석 실행 설명서](analysis/README.md)에 적혀 있다. [결과 CSV](analysis/summary.csv), [결과 해석](analysis/RESULTS.md), [검증 기록](analysis/test_results.txt)을 함께 볼 수 있다.

## 계산 결과

K2E에서 기준 대비 추정 순전하는 약 1.9962 e 감소하고 GRAVY는 약 0.0333 증가했다. pH 7에서 양전하성인 라이신이 음전하성인 글루탐산으로 바뀌고, Kyte–Doolittle 소수성 점수는 −3.9에서 −3.5로 높아지기 때문이다. 이 계산은 서열 기반 지표를 비교한다. 실제 구조나 생물학적 활성은 측정하지 않았다.

![다섯 펩타이드의 순전하와 평균 소수성 비교](analysis/peptide_comparison.png)
