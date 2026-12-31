<h1 align="center">XPS AutoFit Studio</h1>

<p align="center"><a href="README.md">English</a> · <b>한국어</b></p>

<p align="center">
<b>X선 광전자 분광(XPS) 스펙트럼의 자동 피크 피팅, 재현 가능한 결과.</b><br>
물리 조건을 거는 모델 선택 · 능동 Shirley/Tougaard 배경 · 서베이 원소 식별 ·
일괄 처리 · 데스크톱 프로그램 · 모든 수치를 다시 만들어 내는 프로젝트 파일 하나.
</p>

<p align="center">
<a href="https://github.com/jongsu-king/xps-autofit-studio/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/jongsu-king/xps-autofit-studio/actions/workflows/ci.yml/badge.svg"></a>
<a href="https://github.com/jongsu-king/xps-autofit-studio/actions/workflows/installers.yml"><img alt="설치 파일 빌드" src="https://github.com/jongsu-king/xps-autofit-studio/actions/workflows/installers.yml/badge.svg"></a>
<a href="https://github.com/jongsu-king/xps-autofit-studio/releases/latest"><img alt="최신 릴리스" src="https://img.shields.io/github/v/release/jongsu-king/xps-autofit-studio?display_name=tag&sort=semver"></a>
<a href="https://github.com/jongsu-king/xps-autofit-studio/releases"><img alt="다운로드" src="https://img.shields.io/github/downloads/jongsu-king/xps-autofit-studio/total"></a>
<img alt="Python 3.11 이상" src="https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13-3776AB">
<img alt="지원 운영체제" src="https://img.shields.io/badge/platforms-Windows%20%7C%20macOS%20%7C%20Linux-555">
<a href="LICENSE"><img alt="MIT 라이선스" src="https://img.shields.io/badge/license-MIT-green"></a>
<a href="https://doi.org/10.5281/zenodo.24071088"><img alt="DOI" src="https://zenodo.org/badge/DOI/10.5281/zenodo.24071088.svg"></a>
</p>

<p align="center">
<a href="https://github.com/jongsu-king/xps-autofit-studio/releases/latest"><b>설치 파일 받기</b></a> ·
<a href="docs/algorithm.md">피팅 판단 과정</a> ·
<a href="docs/gui.md">데스크톱 프로그램</a> ·
<a href="docs/recipes.md">레시피</a> ·
<a href="docs/installers.md">설치 안내</a> ·
<a href="CHANGELOG.md">변경 기록</a>
</p>

![메인 창: 성분 네 개로 피팅한 Cu 2p3/2 영역, 아래쪽 잔차, 오른쪽 성분 표](docs/images/gui_main_cu2p.png)

*셰이크업 위성 피크 두 개가 있는 합성 Cu 2p3/2 영역을 자동 피팅한 뒤의 데스크톱 프로그램 화면입니다.*

이 페이지의 그림은 모두 프로그램에 들어 있는 생성기(`xps-autofit synth`와 `xps_autofit.synthetic`)로
만든 합성 스펙트럼이며, 실제로 측정한 시료가 아닙니다. 프로그램 화면과 링크된 문서는 영어입니다.

## 왜 만들었나

XPS 결과에서 논란이 생기는 지점은 대개 피크 피팅입니다. 같은 스펙트럼을 두 사람이 피팅하면
성분 수도, 선폭도, 조성도 다르게 나오고, 그렇게 고른 이유는 논문에 거의 남지 않습니다.
XPS AutoFit Studio는 그 선택을 겉으로 드러내고, 물리적 근거를 두고, 반복할 수 있게 만듭니다.

- **성분 수는 통계와 물리가 함께 정합니다.** 후보 모델은 물리 검사(유의한 면적, 잡음보다 높은
  피크, 영역 안쪽의 중심, 최소 간격, 스핀-궤도 갈라짐과 면적비)를 통과해야 AICc/BIC 비교에
  들어갑니다. 판정이 비슷하면 잔차에 구조가 남았는지(Durbin-Watson 통계량)로 가릅니다.
  결론이 애매하거나 물리적으로 맞지 않는 결과는 답으로 내놓지 않고 그렇다고 표시합니다.
- **배경도 추측하지 않고 피팅할 수 있습니다.** 양 끝점으로 정하는 기존 Shirley, Tougaard 배경 외에,
  피팅한 피크에서 배경을 만들어 피팅 안에서 함께 구하는 능동(*active*) 방식이 있습니다. 끝점과
  피크 꼬리 때문에 생기는 치우침이 없어집니다.
- **모든 피팅에 등급(A–E)과 그 이유가 붙습니다.** 두 성분이 정말 독립적으로 정해졌는지 알려 주는
  파라미터 상관, 원자 백분율까지 전파되는 부트스트랩(bootstrap) 불확도도 함께 나옵니다.
- **이상점이 결과를 끌고 가지 않습니다.** 우주선 신호와 검출기 이상은 강건 손실(robust loss)과
  스파이크 마스크(spike mask)로 다룹니다.
- **피팅하기 전에 서베이로 시료에 무엇이 있는지 확인합니다.** 주 피크와 오제(Auger) 선으로 원소를
  찾고, 신뢰도와 겹치는 선을 함께 알려 줍니다.
- **모든 결과가 재현됩니다.** 프로젝트 파일에 데이터, 설정, 초기값, 버전이 저장되고,
  `xps-autofit verify`가 다시 피팅해 상대 오차 1e-6으로 비교합니다. 같은 레시피를 파일 백 개에
  적용하면 제각각인 판단 백 개가 아니라 서로 비교할 수 있는 결과 백 개가 나옵니다.

이 프로그램으로 시간을 아꼈다면 저장소에 별을 남겨 주세요. 다른 XPS 사용자가 찾는 데 도움이 됩니다.

## 릴리스 버전과 main

최신 릴리스는 **v0.6.0**(2026-11-10)입니다. `main` 브랜치는 그보다 앞서 있으며 v0.7.0으로 계획된
작업이 들어 있습니다. **`main`에만 있는** 기능은 이 문서에 **(main)** 표시를 붙였습니다.

| `main`에만 있는 기능 | 위치 |
|---|---|
| 서베이로 추정하는 조성 | `identify --quantify`, 프로그램의 IDENTIFY |
| 여러 시료의 조성 시리즈 | `batch`의 `summary_series.csv`와 `composition_series.png`, *Analysis > Composition series…* |
| 장비 감도 인자 라이브러리 | `--rsf-library`, 레시피의 `rsf_library:`, *Analysis > RSF library…* |
| 화학 상태 제안 | Components 탭의 *Assignment* 열 |
| 고분자용 3-매개변수 Tougaard 단면적 | `--tougaard-cross-section polymer`, `tougaard_cross_section:` |
| 파일별 PDF 보고서 | `--formats report`, *File > Export report (PDF)…* |
| 성분 사이 연결 | 레시피의 `links:`, Components 탭에서 오른쪽 클릭 |
| 가전자대 최대(VBM) | `xps-autofit vbm`, `report: vbm`, *Analysis > Valence-band edge* |
| UPS 일함수와 이온화 에너지 | `xps-autofit ups`, `report: ups`, *Analysis > UPS* |
| REELS 띠틈 | `xps-autofit reels`, `report: reels`, *Analysis > REELS* |
| Kraut 방법의 띠 어긋남 | `xps-autofit band-offset`, *Analysis > Band offset (Kraut)…* |

`main`의 버전 번호는 아직 올리지 않았으므로 `xps-autofit --version`은 둘 다 `0.6.0`을 출력합니다.
구별하려면 `xps-autofit --help`를 보십시오. `vbm`, `ups`, `reels`, `band-offset`은 `main` 빌드에만
나옵니다. 전체 변경 목록은 [CHANGELOG.md](CHANGELOG.md)의 *Unreleased* 항목에 있습니다.

## 기능

| | |
|---|---|
| **입력** | CSV / TXT / TSV / DAT / XY 내보내기 파일(구분자 자동 판별, 머리글로 열 선택, 소수점 쉼표, 내림차순 축, 운동 에너지 열), 엑셀 통합 문서 `.xlsx` / `.xlsm`(영역마다 시트 하나, 시료마다 열 하나, 나란히 놓인 열 쌍, 배경·포락선·피크 열이 들어 있는 제조사 내보내기), ISO 14976 VAMAS `.vms` |
| **배경** | 직선, Shirley, Tougaard(universal 또는 고분자용 3-매개변수 단면적 **(main)**). *static*은 끝점으로 정하고 원하면 자유 직선항으로 다듬습니다. *active*는 피팅한 포락선에서 배경을 만들며, 오프셋은 자유롭고 산란 인자는 끝점 추정값 근처로 제한합니다. `auto`는 모두 시도합니다 |
| **피크 모양** | Gaussian, Lorentzian, Voigt, pseudo-Voigt(합, SGL), GL 곱(CasaXPS `GL(p)`), 비대칭 Doniach-Šunjić(금속). 모두 면적으로 정규화합니다. `auto`는 Voigt와 pseudo-Voigt 중에서 고릅니다 |
| **제약 조건** | 스핀-궤도 이중선을 성분 하나로 처리(갈라짐, 면적비, 공통 선폭), 선폭 범위, 선폭 공유, 화학 상태별 후보 구간, 최소 간격, 성분 사이 연결(중심 간격, 면적비, 같은 선폭을 고정하거나 허용 오차 안에서, CasaXPS 방식) **(main)** |
| **모델 선택** | 물리 검사를 통과한 모델끼리 AICc / BIC 비교, 단순한 모델을 우선하는 여유 폭, 잔차 진단(Durbin-Watson, 런 검정, 시차 1 자기상관), 다중 시작점, 선택 사항인 차분 진화(differential evolution) 탐색 |
| **이상점 대응** | 강건 손실(`soft_l1`, `huber`, `cauchy`, `arctan`), 스파이크 마스크, 파라미터 상관과 상대 오차 경고 |
| **품질 등급** | 후보마다 A–E 등급과 감점 내역을 보고서, 표, 프로그램에 표시 |
| **불확도** | 공분산 오차, 면적·중심·선폭·분율의 Poisson 또는 잔차 부트스트랩, 원자 백분율까지 전파 |
| **서베이 원소 식별** | 원소 62종, 선 164개(광전자와 오제). 신뢰도, 찾은 선과 빠진 선, 겹침, 대전 이동 보정. `suggest`는 결과를 레시피로 바꿉니다(측정한 선 주변의 영역, 데이터베이스의 이중선, Scofield RSF, C 1s 전하 기준). 서베이만으로 구하는 대략적 조성(`identify --quantify`) **(main)** |
| **정량** | 상대 감도 인자(RSF: Scofield 표 또는 레시피 값)로 구하는 상대 조성, 선택 사항인 탈출 깊이·투과 함수 지수, 인자가 없으면 `NOT_CALCULABLE`, Cu의 수정 오제 파라미터. **(main)** 여러 시료의 조성 시리즈(깊이 프로파일, 노화 시리즈)를 표·그림·Origin 파일로 저장, 장비 RSF 라이브러리(CSV / YAML, `--rsf-library`)와 인자별 출처 기록 |
| **가전자대 (main)** | 앞쪽 가장자리를 기준선까지 선형 외삽해 구하는 가전자대 최대. 자동 또는 직접 지정한 구간, 표준 오차와 구간 민감도, Origin 풍 그림(`xps-autofit vbm`, 프로그램의 *Analysis > Valence-band edge*, 레시피와 일괄 처리의 `report: vbm` 영역) |
| **UPS와 띠 정렬 (main)** | 2차 전자 차단 끝(cutoff)에서 읽는 일함수(work function)와 가전자대 끝에서 읽는 이온화 에너지(He I / He II 또는 임의의 광자 에너지, 바이어스를 건 시료는 페르미 끝 기준, 변곡점 병기). REELS 손실 스펙트럼의 시작점에서 읽는 띠틈(탄성 피크의 거울상을 빼고, 선형 외삽과 분해능을 반영한 문턱 피팅을 함께 제시). Kraut 방법으로 구하는 이종접합의 가전자대·전도대 어긋남(오차 전파, 정렬 유형, 띠 그림; 직접 입력한 값, 피팅 성분, VBM, REELS 띠틈 사용) |
| **출력** | CSV, XLSX, JSON 프로젝트, Origin 풍 출판용 PNG/SVG/PDF 그림(또는 classic 모양), OriginLab Origin에서 이름이 붙은 워크북으로 열리는 CSV(`--formats origin`, 프로그램의 *Export for Origin*; Origin이 설치되어 있으면 바로 엽니다), 실행별 요약 표, 파일별 PDF 보고서(요약, 조성, 영역마다 한 쪽; `--formats report`) **(main)**. `verify`는 프로젝트를 재현합니다 |
| **데스크톱 프로그램** | 장비 소프트웨어 형태의 PySide6/PyQtGraph 창, 어두운 테마와 밝은 테마. 시료 목록, 중심선을 끌 수 있는 실시간 그래프(Origin 풍 출판용 모양 또는 테마를 따르는 장비 모양), 설정 패널, Components / Models / Diagnostics / Composition 탭, FIT ALL, 전하 보정, 실행 취소·다시 실행, 제목과 이름 편집, 비교 보기(겹치기, 정규화, 쌓기), 성분별 중심·선폭 고정, 그래프 옵션(제목, 축 이름, 글꼴, 범위), 설정을 레시피로 저장, 부트스트랩, 일괄 처리, 내보내기, 원소 식별과 레시피 제안, 세션 파일, 업데이트 알림과 설치. **(main)** 성분 사이 연결(오른쪽 클릭), 성분별 화학 상태 제안, PDF 보고서, VBM, UPS, REELS, Kraut 띠 어긋남 |
| **설치 파일** | Windows 설치 프로그램과 zip, macOS DMG(Apple Silicon과 Intel), Debian/Ubuntu `.deb`와 tar.gz. 릴리스마다 빌드하고 실행 확인을 거칩니다 |

### 자동 피팅과 모델 표

AUTO FIT은 최소 성분 수부터 최대 성분 수까지 모두 피팅합니다. Models 탭에는 각 모델의 통계량,
등급, 탈락시킨 검사 이름이 모두 남습니다.

![성분 1~5개 모델을 나열한 Models 탭. 4성분 모델이 선택되었고 5성분 모델은 물리 검사에서 탈락](docs/images/gui_models.png)

*위의 Cu 2p3/2 영역에 대한 Models 탭입니다. 행을 클릭하면 그 모델이 그래프에 표시됩니다.*

![통계량, 잔차 진단, 배경 파라미터, 메모를 글로 보여 주는 Diagnostics 탭](docs/images/gui_diagnostics.png)

*Diagnostics 탭: 통계량, 잔차 검정, 감점 내역이 모두 적힌 품질 줄, 경고와 메모입니다.*

### 서베이 원소 식별

IDENTIFY(또는 `xps-autofit identify`)는 서베이의 피크를 설명하는 원소를 신뢰도, 찾은 선과 빠진 선,
겹침과 함께 나열합니다.

![C, Cu, O, N의 선이 표시된 서베이 스펙트럼](docs/images/gui_survey_identify.png)

*Cu/O/C/N 표면의 합성 서베이(0–1200 eV)와 식별한 선입니다.*

### 수동 조정

중심선을 끌거나, 값을 입력하거나, 성분을 더하고 빼면 다시 피팅하고 결과에 MANUAL FIT 표시가
붙습니다. 표준오차가 없으면 WITHHELD로 나옵니다. 자동 피팅의 후보 모델은 비교할 수 있도록 그대로 남습니다.

![손으로 조정해 다시 피팅한, 이중선 두 개가 있는 S 2p 영역](docs/images/gui_s2p_manual.png)

*산화된 P3HT의 합성 S 2p 영역에서 스핀-궤도 이중선 두 개를 손으로 조정해 다시 피팅한 화면입니다.*

![성분 표에서 연결된 칸이 기울임꼴로 표시된 C 1s 영역](docs/images/gui_links.png)

*성분 사이 연결 **(main)**: C-S/C-N과 C-O의 선폭이 C-C/C-H를 따르며 기울임꼴로 표시됩니다.*

### 조성과 비교

![영역별 원자 백분율, 표준 편차, 95 % 구간을 보여 주는 Composition 탭](docs/images/gui_composition.png)

*Composition 탭: 피팅한 영역의 원자 백분율과 부트스트랩 표준 편차, 95 % 구간입니다. 표를 오른쪽으로 넘기면 면적, RSF, 출처가 나옵니다.*

![비교 보기에서 정규화해 쌓은 S 2p 스펙트럼 두 개](docs/images/gui_compare.png)

*비교 보기: S 2p 스펙트럼 두 개를 정규화해 쌓았습니다.*

![시료 네 개의 원자 백분율을 이어 그린 그래프](docs/images/gui_series.png)

*조성 시리즈 **(main)**: 산화된 황이 점점 늘어나도록 만든 합성 "노화" 시료 네 개입니다.*

### 가전자대, 일함수, 띠틈 (main)

![가장자리 직선, 기준선, 두 직선의 교점이 표시된 가전자대 스펙트럼](docs/images/gui_vbm.png)

*합성 산화물 가전자대의 가전자대 최대입니다. 참값 1.50 eV, 읽은 값 1.495 ± 0.019 eV입니다.*

![2차 전자 차단 끝과 가전자대 끝이 표시된 UPS 스펙트럼](docs/images/gui_ups.png)

*UPS: 일함수 4.4 eV, 이온화 에너지 5.2 eV로 만든 합성 He I 스펙트럼에서 4.380 eV와 5.185 eV를 읽었습니다.*

![시작점 직선과 문턱 피팅이 표시된 REELS 손실 스펙트럼](docs/images/gui_reels.png)

*REELS: 띠틈 2.1 eV로 만든 합성 손실 스펙트럼입니다. 선형 외삽은 1.987 eV, 문턱 피팅은 2.278 eV입니다. 이 예에서는 두 값 사이에 참값이 있으며, 읽는 방법에 따라 결과가 얼마나 달라지는지 보여 줍니다.*

![Cu2O와 ZnO의 가전자대·전도대 어긋남을 나타낸 띠 그림](docs/images/figure_band_offset.png)

*`xps-autofit band-offset`이 그린 띠 그림입니다. 입력값은 직접 써 넣은 예시 숫자이며([빠른 시작](#빠른-시작) 참고) 측정값이 아닙니다.*

## 설치

**설치 파일**(Python 불필요)은 모든
[릴리스](https://github.com/jongsu-king/xps-autofit-studio/releases/latest)에 첨부되어 있습니다.
v0.6.0의 파일은 다음과 같습니다.

| 운영체제 | 파일 | 크기 |
|---|---|---|
| Windows 10/11 x64, 설치 프로그램 | `XPS-AutoFit-Studio-0.6.0-Windows-x64-Setup.exe` | 약 105 MB |
| Windows 10/11 x64, 무설치 | `XPS-AutoFit-Studio-0.6.0-Windows-x64.zip` | 약 145 MB |
| macOS 12 이상 Apple Silicon | `XPS-AutoFit-Studio-0.6.0-macOS-arm64.dmg` | 약 120 MB |
| macOS 12 이상 Intel | `XPS-AutoFit-Studio-0.6.0-macOS-x86_64.dmg` | 약 130 MB |
| Debian / Ubuntu x64 | `xps-autofit-studio_0.6.0_amd64.deb` | 약 145 MB |
| Linux x64, 무설치 | `XPS-AutoFit-Studio-0.6.0-Linux-x86_64.tar.gz` | 약 180 MB |
| 공통, Python 3.11 이상 | `xps_autofit-0.6.0-py3-none-any.whl` | 1 MB 미만 |

설치 파일마다 데스크톱 프로그램과 명령줄 도구 `xps-autofit`이 함께 들어 있습니다. 체크섬은 릴리스
페이지의 `SHA256SUMS.txt`에 있습니다.

**코드 서명이 없는** 빌드이므로 처음 실행할 때 운영체제가 경고를 띄웁니다.

- **Windows** SmartScreen: *추가 정보*(More info)를 누른 뒤 *실행*(Run anyway)을 누릅니다.
- **macOS** Gatekeeper: 앱을 오른쪽 클릭해 *열기*를 고르고 다시 *열기*를 누르거나, 터미널에서 한 번
  `xattr -dr com.apple.quarantine "/Applications/XPS AutoFit Studio.app"`을 실행합니다.
- **Debian / Ubuntu**: `sudo apt install ./xps-autofit-studio_0.6.0_amd64.deb`로 설치하면 필요한 Qt
  실행 라이브러리도 함께 설치됩니다.

프로그램은 하루에 한 번 새 릴리스를 확인합니다. 위 파일로 설치한 경우에는 새 릴리스를 내려받아
SHA-256을 `SHA256SUMS.txt`와 비교하고 프로그램을 닫을 때 설치할 수 있습니다(*Help > Install updates
automatically*, 기본값 켜짐). 둘 다 끌 수 있으며 자세한 내용은
[docs/installers.md](docs/installers.md)에 있습니다.

**Python 패키지**(3.11 이상). 이 패키지는 **PyPI에 없으므로** `pip install xps-autofit`은 동작하지
않습니다. 릴리스의 wheel이나 GitHub의 `main` 브랜치를 설치하십시오.

```bash
# 릴리스 v0.6.0: 계산 엔진 + 명령줄
pip install https://github.com/jongsu-king/xps-autofit-studio/releases/download/v0.6.0/xps_autofit-0.6.0-py3-none-any.whl

# 릴리스 v0.6.0과 데스크톱 프로그램(PySide6, PyQtGraph)
pip install "xps-autofit[gui] @ https://github.com/jongsu-king/xps-autofit-studio/releases/download/v0.6.0/xps_autofit-0.6.0-py3-none-any.whl"

# 현재 main: 이 문서에서 (main)으로 표시한 기능 포함
pip install "xps-autofit[gui] @ git+https://github.com/jongsu-king/xps-autofit-studio"
```

Linux에서 Python 3.11을 쓰면 `gui` 추가 설치가 PySide6 6.11을 고릅니다. PySide6 6.12.0의 Linux 빌드는
`None`의 참조 횟수를 망가뜨려 화면을 수백 번 다시 그리면 Python 3.11이 중단되기 때문입니다(Python 3.12
이상과 macOS / Windows에는 해당하지 않습니다).

**저장소 복제본에서 설치**(개발용):

```bash
git clone https://github.com/jongsu-king/xps-autofit-studio
cd xps-autofit-studio
pip install -e ".[dev,gui]"
pytest
```

## 빠른 시작

아래 명령은 그대로 실행됩니다. `synth`는 참값을 아는 예제 스펙트럼을 서베이를 포함해 여러 형식으로
만들어 줍니다.

```bash
xps-autofit synth --out examples/data
xps-autofit info examples/data/p3ht_aged_multi.vms
xps-autofit fit examples/data/p3ht_aged_S2p.csv --recipe p3ht --output results
xps-autofit verify results/p3ht_aged_S2p__S_2p.json
```

피팅과 재현 확인의 출력입니다.

```text
examples/data/p3ht_aged_S2p.csv  (1 spectrum/spectra)
  ! charge reference region 'C 1s' not present; no correction applied
  [          ok] S 2p  n=2
      reduced chi-sq 1.11  AICc 278.4  DW 2.02  grade A (99)  weighted=True  model shirley/voigt
      grade: reduced chi-square 1.11 (-1)
      thiophene C-S-C               164.000 ± 0.001   eV  FWHM  0.93  area     19946.4   87.0 %
      thiophene C-S-C (minor)       165.179 ± 0.001   eV  FWHM  0.93  area      9973.2
      sulfonate/sulfate             168.404 ± 0.005   eV  FWHM  1.46  area      2971.2   13.0 %
      sulfonate/sulfate (minor)     169.583 ± 0.010   eV  FWHM  1.46  area      1485.6
  quantification: OK
      S 2p         area      34376.4  RSF   1.677  100.00 at.%

results/p3ht_aged_S2p__S_2p.json: OK (max param rel diff 0.00e+00, envelope diff 0.00e+00)
```

시료에 무엇이 들어 있는지 알아보려면 서베이에서 원소를 식별하고, 조성을 추정하고 **(main)**, 원소마다
영역이 하나씩 있는 레시피로 바꿉니다.

```bash
xps-autofit identify examples/data/cu2o_survey.csv
xps-autofit identify examples/data/cu2o_survey.csv --quantify        # (main)
xps-autofit suggest examples/data/cu2o_survey.csv -o cu_survey_recipe.yaml
```

조성 추정과 제안된 레시피는 다음과 같이 나옵니다.

```text
  survey composition (OK):
    C    49.8 % +/-  0.2  from 1s      280.3- 289.7 eV
    Cu   19.8 % +/-  0.1  from 2p3/2   928.4- 937.6 eV
    O    27.5 % +/-  0.1  from 1s      526.9- 536.1 eV
    N     2.9 % +/-  0.1  from 1s      394.6- 404.4 eV
  note: survey estimate: Shirley-subtracted areas of one line per element divided by Scofield-like relative intensities; typically 10-20 % relative - fit high-resolution regions for numbers to report

  C 1s         277.0- 293.0 eV  single             RSF 1.0
  Cu 2p3/2     925.0- 941.0 eV  single             RSF 16.73
  O 1s         523.5- 539.5 eV  single             RSF 2.93
  N 1s         391.5- 407.5 eV  single             RSF 1.8
  charge reference: C 1s at 284.8 eV
recipe written to cu_survey_recipe.yaml
```

자신의 파일에 쓰는 예입니다(파일 이름은 예시입니다).

```bash
# 레시피 없이 영역 지정: Shirley 배경, Voigt 이중선(S 2p), 성분 최대 3개
xps-autofit fit s2p.csv --range 160 172 --doublet 1.18 0.5 --max-components 3

# 금속 Au 4f: 능동 Shirley 배경과 비대칭 Doniach-Šunjić 피크
xps-autofit fit au4f.csv --range 80 92 --doublet 3.67 0.75 \
    --background shirley --background-mode active --shape doniach_sunjic

# 스파이크가 섞인 데이터: 강건 손실과 스파이크 마스크
xps-autofit fit c1s.csv --range 280 294 --loss soft_l1 --mask-spikes 6

# CasaXPS의 GL(30)과 같은 곱 모양, 능동 Shirley 배경
xps-autofit fit c1s.csv --range 280 294 --shape gl_product --background shirley --background-mode active

# 불확도: 부트스트랩 200회, 원자 백분율까지 전파
xps-autofit fit sample.vms --recipe cbo --bootstrap 200 --output results

# 폴더 전체에 같은 레시피 적용, 요약 표로 시료 비교
xps-autofit batch ./spectra --recipe cu2o --output results --formats csv,xlsx,json,png

# 새 릴리스가 있는지 확인
xps-autofit update-check
```

가전자대, UPS, REELS, 띠 어긋남 **(main)**:

```bash
# 앞쪽 가장자리의 선형 외삽으로 가전자대 최대, 그림 포함
xps-autofit vbm vb.csv --plot results

# UPS: 일함수(2차 전자 차단 끝)와 이온화 에너지, He I
xps-autofit ups film_ups.csv --plot results

# REELS: 손실 시작점에서 띠틈(band-offset --a-gap에 쓸 JSON 저장)
xps-autofit reels cu2o_reels.csv --plot results --json > cu2o_gap.json

# Kraut 방법으로 Cu2O/ZnO의 띠 어긋남(숫자, 피팅 파일, vbm/ups/reels JSON 사용 가능)
xps-autofit band-offset --a-core cu2o_thick.json:"Cu(I)" --a-vbm 0.30+-0.03 \
    --b-core 1021.90+-0.02 --b-vbm 2.90+-0.03 \
    --interface-a-core 932.60+-0.02 --interface-b-core 1021.70+-0.02 \
    --a-gap cu2o_gap.json --b-gap 3.3 --a-name Cu2O --b-name ZnO --plot band.png
```

`band-offset`에는 숫자만 넣어도 됩니다. 위의 띠 그림은 다음 명령으로 그렸습니다.

```console
$ xps-autofit band-offset --a-name Cu2O --a-core 932.40+-0.02 --a-vbm 0.35+-0.05 --a-gap 2.1 \
    --b-name ZnO --b-core 1021.60+-0.02 --b-vbm 2.95+-0.05 --b-gap 3.3 \
    --interface-a-core 932.35+-0.03 --interface-b-core 1021.15+-0.03 --plot band.png
Cu2O: core - VBM = 932.400 ± 0.020 - 0.350 ± 0.050 = 932.050 eV
ZnO: core - VBM = 1021.600 ± 0.020 - 2.950 ± 0.050 = 1018.650 eV
interface: Cu2O core 932.350 ± 0.030, ZnO core 1021.150 ± 0.030, difference -88.800 eV
valence-band offset E_VBM(Cu2O) - E_VBM(ZnO) = +2.200 ± 0.087 eV (the VBM of Cu2O lies 2.200 eV above that of ZnO)
conduction-band offset E_CBM(Cu2O) - E_CBM(ZnO) = +1.000 ± 0.087 eV (the CBM of Cu2O lies 1.000 eV above that of ZnO); staggered (type II)
VBMs at the interface (binding energy): Cu2O 0.300, ZnO 2.500 eV
figure: band.png
```

Python에서 쓰는 예입니다. `synth`로 만든 예제 데이터를 읽습니다.

```python
from xps_autofit import read_spectra
from xps_autofit.automation.identify import identify_elements
from xps_autofit.automation.model_selection import select_model
from xps_autofit.recipes import load_recipe

survey = read_spectra("examples/data/cu2o_survey.csv")[0]
for cand in identify_elements(survey).candidates:
    print(cand.element, round(cand.confidence, 2), [m.label for m in cand.matched])

spectrum = read_spectra("examples/data/p3ht_aged_S2p.csv")[0]
region = load_recipe("p3ht").region("S 2p")
selection = select_model(spectrum, region)
best = selection.best
print(selection.status, best.grade.letter, best.grade.reasons)
# ok A ['reduced chi-square 1.11 (-1)']
for c in best.result.components:
    print(c.label, round(c.center, 2), round(c.area), c.fraction)
```

다른 예제 파일과, 생성할 때 쓴 값과의 비교 방법은 [examples/README.md](examples/README.md)에 있습니다.

## 데스크톱 프로그램

```bash
xps-autofit gui
```

창 구성은 장비 소프트웨어를 따릅니다. 왼쪽에 시료 목록, 가운데에 실시간 스펙트럼(원본 데이터, 배경,
끌 수 있는 중심선이 달린 성분, 포락선, ±1σ 띠가 있는 잔차, 커서 위치의 값), 오른쪽에 피팅 설정과
Components / Models / Diagnostics / Composition 탭, 아래쪽에 기록 창과 상태 램프(IDLE, FITTING,
CONVERGED, AMBIGUOUS, WITHHELD, NEEDS REVIEW, FAILED, MANUAL FIT)가 있습니다. AUTO FIT은 명령줄과 같은 모델
선택을 백그라운드 스레드에서 실행합니다. 중심선을 끌거나 칸을 고치거나 성분을 더하고 빼면 다시
피팅합니다. UNCERTAINTY는 표시된 피팅을 부트스트랩하고, IDENTIFY는 서베이의 원소를 나열하고 선을
표시하며, EXPORT와 BATCH는 명령줄과 똑같은 파일을 저장합니다. 파일과 폴더를 창에 끌어다 놓을 수 있고,
표는 클립보드로 복사할 수 있으며, 새 릴리스가 나오면 상태 표시줄에 나타납니다.

| 동작 | 단축키 | 하는 일 |
|---|---|---|
| AUTO FIT | F5 | 선택한 스펙트럼의 전체 모델 선택 |
| FIT ALL | Shift+F5 | 불러온 모든 스펙트럼의 자동 피팅을 차례로 실행 |
| UNCERTAINTY | F7 | 표시된 피팅의 부트스트랩 |
| IDENTIFY | F8 | 선택한 서베이의 원소 식별 |
| ALIGN | Ctrl+Shift+A | 기준 영역으로 파일의 모든 스펙트럼을 전하 보정 |
| BATCH | Ctrl+B | 파일이나 폴더에 레시피 적용 |
| EXPORT | Ctrl+E | 명령줄과 같은 파일 저장 |
| 실행 취소 / 다시 실행 | Ctrl+Z / Ctrl+Shift+Z | 표시된 스펙트럼의 수동 편집 |
| 세션 저장 / 열기 | Ctrl+S / Ctrl+Shift+O | 파일, 제목, 이동량, 레시피, 피팅을 담은 `.xpsession` 파일 |

![밝은 테마와 Origin 풍 그래프](docs/images/gui_light_theme.png)

*밝은 테마와 Origin 풍 그래프입니다. 테마와 그래프 모양은 View 메뉴에서 따로 고릅니다.*

![어두운 테마와 장비 모양 그래프](docs/images/gui_plot_instrument.png)

*어두운 테마와 장비 모양 그래프입니다.*

모든 메뉴의 설명은 [docs/gui.md](docs/gui.md)에 있습니다.

## 레시피

레시피는 영역마다 항목이 하나씩 있는 YAML 파일입니다. 에너지 범위, 배경, 피크 모양, 선폭 범위, 이중선
정의, 화학 상태 후보와 구간, 허용하는 성분 수, 이상점 대응 옵션, RSF를 적습니다. 내장 레시피는 다음과
같습니다.

| 레시피      | 영역                                    | 용도                                                 |
|-------------|-----------------------------------------|------------------------------------------------------|
| `p3ht`      | C 1s, S 2p                              | 싸이오펜(thiophene) S 2p 이중선과 황의 산화          |
| `cu2o`      | Cu 2p3/2, Cu LMM, O 1s, C 1s            | Cu 상태, 위성 피크, 오제 파라미터(Cu(0)/Cu(I))       |
| `cbo`       | Cu 2p3/2, Bi 4f, O 1s, C 1s             | CuBi2O4의 Cu/Bi 상태, RSF를 주면 조성                |
| `sam_2pacz` | P 2p, N 1s, C 1s, O 1s                  | 포스폰산 자기조립단분자막(SAM) 형성                  |

`xps-autofit recipes --show p3ht`는 레시피를 출력합니다. 복사해 고친 뒤 `--recipe my_recipe.yaml`로
경로를 넘기면 됩니다. 자주 쓰는 키는 다음과 같습니다.

| 영역의 키 | 값 | 기본값 |
|---|---|---|
| `range` | 결합 에너지 구간(eV) | 스펙트럼 전체 |
| `background: type` | `none`, `linear`, `shirley`, `tougaard`, `auto` | `shirley` |
| `background: mode` | `static`, `active`, `auto` | `static` |
| `background: scatter_window` | 능동 배경 산란 인자의 상대 허용 폭, `null`이면 자유 | `0.3` |
| `shape` | `gaussian`, `lorentzian`, `voigt`, `pseudo_voigt`, `gl_product`, `doniach_sunjic`, `auto` | `voigt` |
| `doublet` | 갈라짐, 면적비, 허용 오차, 또는 `auto`(데이터베이스) | 없음 |
| `candidates` | 화학 상태별 이름, 중심, 구간. `links` **(main)** | 없음 |
| `min_components`, `max_components` | 성분 수 탐색 범위 | `1`, `3` |
| `criterion` | `aicc`, `bic`, `aic` | `aicc` |
| `min_improvement` | 더 복잡한 모델이 줄여야 하는 기준값 | `2.0` |
| `optimizer` | `leastsq`, `global`(차분 진화를 먼저 실행) | `leastsq` |
| `rsf`, `rsf_applies_to` | 감도 인자. `total` 이중선 전체 또는 `major` 주 피크 | 없음, `total` |

모든 키와 설명은 [docs/recipes.md](docs/recipes.md)에 있습니다.

후보 위치와 스핀-궤도 자료는 `xps_autofit.database`에 모은 대표적인 문헌값입니다. 피팅을 제한하고 화학
상태를 제안하는 데 쓰이며, 직접 확인한 참고 문헌을 대신하지 않습니다.

## 자동 피팅의 판단 과정

```mermaid
flowchart TD
    A["스펙트럼 파일<br/>CSV, 엑셀, VAMAS"] --> B["읽기<br/>결합 에너지 축, counts 또는 cps"]
    B --> C["레시피의 영역<br/>전하 보정, 스파이크 마스크"]
    C --> D["배경<br/>static 또는 active"]
    D --> E["피크와 어깨 검출<br/>성분 n개의 초기값"]
    E --> F["모든 초기값에서 최소제곱 피팅<br/>n = 최소에서 최대까지"]
    F --> G["물리 검사"]
    G -->|통과| H["AICc 또는 BIC<br/>단순한 모델 우선"]
    G -->|탈락| I["제외, 이유 기록"]
    H --> J["ok, ambiguous, withheld, needs_review<br/>등급 A–E"]
    I --> J
    J --> K["부트스트랩, 조성"]
    K --> L["표, 그림, 프로젝트 JSON"]
    L --> M["verify로 다시 피팅"]
```

`min_components`부터 `max_components`까지 성분 수 *n*마다 여러 초기값(검출한 피크와 어깨, 잔차를 보고
더한 성분, 조금씩 흔든 복사본)에서 피팅하고 가장 좋은 결과를 남깁니다. 그다음 모델마다 검사합니다.

| 검사                                | 결과                        |
|-------------------------------------|-----------------------------|
| 면적이 0에서 3시그마 미만           | 모델 탈락                   |
| 높이가 국소 잡음의 3배 미만         | 모델 탈락                   |
| 중심이 영역 가장자리에 있음         | 모델 탈락                   |
| 주 피크 두 개의 간격이 `min_separation`보다 좁음 | 모델 탈락      |
| 선폭이 범위 끝에 걸림               | 경고                        |
| 중심이 모든 후보 구간 밖            | 경고(`require_assignment: true`이면 탈락) |
| 잔차에 자기상관(Durbin-Watson < 1)  | 경고. 비슷하면 잔차가 백색 잡음인 모델을 선택 |
| 두 성분의 파라미터 상관이 98 % 초과 | 경고: 독립적으로 정해지지 않음 |
| 면적 불확도가 50 % 초과             | 경고                        |

통과한 모델 중 AICc(기본값) 또는 BIC가 가장 낮은 모델을 고릅니다. 다음 모델이 2 이내이면 결과는
`ambiguous`이고 더 단순한 모델을 보고합니다. 다만 단순한 모델의 잔차에 구조가 남고 복잡한 모델은 그렇지
않으면 복잡한 모델을 고릅니다. 통과한 모델이 없으면 통계적으로 가장 좋은 모델을 `needs_review` 상태로
돌려줍니다. 고른 모델의 면적에 표준 오차가 없으면 `ok`나 `ambiguous` 대신 `withheld`(보류)로 표시합니다.
후보마다 A–E **등급**(카이제곱, 잔차 구조, 위반, 경고, 표준 오차, 축퇴, 수렴)과 감점 내역이
붙으므로 일괄 처리 결과를 한눈에 가려 볼 수 있습니다. `background: {type: auto, mode: auto}`와
`shape: auto`를 쓰면 배경과 피크 모양도 같은 방식으로 고릅니다.

이중선은 성분 하나입니다. 부 피크는 `중심 + 갈라짐`, `면적 × 비`, 같은 선폭으로 주 피크에 묶이므로
S 2p3/2와 2p1/2를 서로 다른 화학종으로 해석하는 일이 없습니다.

### 수식과 코드 위치

| 양 | 수식 | 코드 |
|---|---|---|
| Shirley 배경 | $B(E) = I_{lo} + (I_{hi} - I_{lo}) Q(E)/Q_{total}$, $Q$ = 배경을 뺀 신호의 누적 적분 | `core/background.py` |
| 능동 배경 | $B(E) = \mathrm{offset} + k S_{env}(E)$, $S_{env}$ = 피팅한 포락선의 Shirley 또는 Tougaard 적분. offset, $k$ 모두 피크와 함께 피팅 | `core/background.py`, `core/fitting.py` |
| Tougaard, universal | $F(T) = B T/(C + T^2)^2$, $C$ = 1643 eV² | `core/background.py` |
| Tougaard, 고분자 **(main)** | $F(T) = B T/((C - T^2)^2 + D T^2)$, $C$ = 551, $D$ = 436 eV² | `core/background.py` |
| 모델 선택 | $AIC = \chi^2 + 2k$, $AICc = AIC + 2k(k+1)/(n-k-1)$, $BIC = \chi^2 + k \ln n$ | `core/fitting.py`, `automation/model_selection.py` |
| Durbin-Watson | 가중 잔차에 대한 $\sum (r_i - r_{i-1})^2 / \sum r_i^2$ | `core/fitting.py` |
| 조성 | $n_i = (A_i/D_i)/\sum_j (A_j/D_j)$, $D_i = RSF_i \cdot KE_i^{a+b}$ | `core/quantification.py` |
| 오제 파라미터 | $\alpha' = BE + KE$ | `core/quantification.py` |
| 일함수, 이온화 에너지 **(main)** | $\Phi = h\nu - E_{cut}$, $IE = h\nu - (E_{cut} - E_{VBM})$ | `automation/ups.py` |
| 가전자대 어긋남 **(main)** | $\Delta E_V = (C_A - V_A) - (C_B - V_B) - (C_{A,int} - C_{B,int})$ | `automation/band_offset.py` |
| REELS 문턱 피팅 **(main)** | 측정한 탄성 피크와 합성곱한 $A(\Delta - E_g)_+^{n}$ | `automation/reels.py` |

경로는 `src/xps_autofit/` 기준입니다. 전체 절차와 각 기본값을 정한 시험은
[docs/algorithm.md](docs/algorithm.md)에 있습니다.

### 전하 기준

레시피에 전하 기준(예: 표면 오염 탄소의 C 1s를 284.8 eV로)을 둘 수 있습니다. 그 영역이 파일에 있을
때만 적용하고, 적용할 때마다 경고를 출력합니다. 오염 탄소의 위치는 시료마다 달라지기 때문입니다
(Greczynski & Hultman 2020). `--no-charge-correction`으로 끌 수 있으며, 적용한 이동량은 모든 출력에
기록됩니다. 기준 성분의 위치에 표준 오차가 없으면 이동은 그대로 적용하되 `withheld`(보류)로 표시합니다
(`summary_regions.csv`와 프로젝트 파일의 `charge_shift_status`, 명령줄 메시지, PDF 보고서의 한 줄). 그
파일의 모든 결합 에너지가 이 값에 달려 있기 때문입니다. 대전된 시료에서는 선들이 제 범위를 벗어나
이웃한 선에 기준의 이름이 붙을 수 있습니다. 다른 선을 기준으로 삼을 때 전체 배치가 레시피와 더 잘
맞거나 기준 선을 찾지 못하면, 가장 잘 맞는 선을 기준으로 쓰고 상태를 `needs_review`로 적습니다. 기준
선이 전체 면적의 10 %보다 작을 때도 `needs_review`입니다. 에너지를 쓰기 전에 기준 영역의 피팅을 직접 확인하십시오
([docs/algorithm.md](docs/algorithm.md) 6절).

## 출력

파일과 영역마다(`<file>__<region>`) 저장하는 파일입니다.

- `_components.csv` - 중심, FWHM, 면적과 표준 오차, 분율, Gaussian / Lorentzian 선폭, 비대칭도
- `_fit.csv` - 에너지, 원본, 배경, 배경을 뺀 신호, 포락선, 잔차, 각 성분
- `_models.csv` / `_models.png` - 모든 후보 모델의 AICc, BIC, 카이제곱, Durbin-Watson, 최대 상관,
  등급, 물리 검사 결과
- `.png` / `.svg` / `.pdf` - 잔차 창이 있는 출판용 그림. 기본은 Origin 풍(흰 바탕, 네 변의 검은 테두리,
  안쪽 눈금, Arial 계열 글자, 빨간 포락선, 테두리 있는 범례)이며, `--figure-style classic`은 옅은
  격자가 있는 이전 모양으로 그립니다
- `.json` - 프로젝트 파일: 데이터, 설정, 초기값, 파라미터, 마스크, 상관, 등급, 버전
- `.xlsx` - 같은 표를 통합 문서 하나로 저장
- `_origin.csv` / `_origin_components.csv`(`--formats origin`) - 피팅 곡선(결합 에너지가 X, 원본, 배경,
  포락선, 배경 위에 얹은 각 성분, 잔차)과 성분 표에 Origin의 머리글 세 줄(Long Name, Units, Comments)을
  붙인 파일입니다. OriginLab Origin에 끌어다 놓거나 열면 열 이름과 단위가 붙은 워크북이 되어 바로
  그릴 수 있습니다

`--formats report`를 쓰면 **(main)** 파일마다 `<file>_report.pdf`를 만듭니다. 요약 쪽(파일, 레시피, 버전과
날짜, 영역별 상태·성분 수·배경과 피크 모양·환산 카이제곱·등급, RSF 출처가 적힌 조성)과 피팅한 영역마다
한 쪽(그림, 제안된 화학 상태가 있는 성분 표, 모델 선택 메모)으로 이루어집니다. `report: vbm` 영역은 요약
쪽에 가전자대 표를, VBM마다 그림이 있는 쪽을 더합니다. `report: ups` 영역은 UPS 표와 판독마다 한 쪽을,
`report: reels` 영역은 REELS 표와 띠틈마다 한 쪽을 더합니다.

실행마다 `summary_regions.csv`(`grade`, `quality_score`, `durbin_watson`, `max_correlation` 포함. `main`에서는
`report: vbm` 영역의 `vbm_eV`와 오차, `report: ups` 영역의 `ups_work_function_eV`,
`ups_ionization_energy_eV`와 오차, `report: reels` 영역의 `reels_band_gap_eV`, `reels_band_gap_fit_eV`와
시작점 지수도 포함), `summary_components.csv`, `summary_quantification.csv`(그리고 `summary.xlsx`)를
저장합니다. 조성이 있는 파일이 두 개 이상이면 **(main)** `summary_series.csv`(자연스러운 이름 순서로 파일마다
한 행, 원소마다 원자 백분율 한 열)와 `composition_series.png`를 만들어 깊이 프로파일이나 시료 시리즈를 한눈에
볼 수 있게 하고, `--formats origin`이면 `summary_series_origin.csv`도 만듭니다.

![S 2p 피팅의 Origin 풍 출판용 그림](docs/images/figure_s2p_origin.png)

*산화된 P3HT의 합성 S 2p 영역에 대해 `xps-autofit fit`이 저장한 그림입니다.*

표준 오차는 공분산 행렬에서 구합니다(가중하지 않은 피팅에서만 환산 카이제곱으로 다시 조정합니다).
`--bootstrap N`은 면적, 중심, 선폭, 분율의 Poisson 또는 잔차 부트스트랩 표준 편차와 백분위수를 프로젝트
파일에 더하고, `summary_quantification.csv`의 원자 백분율까지 전파합니다.

## 파일 형식

| 형식 | 설명 |
|--------|-------|
| CSV / TSV / TXT / DAT / XY / ASC | 구분자 자동 판별, 머리글로 에너지 열과 세기 열 찾기, 소수점 쉼표, 내림차순 축, 한 파일의 여러 숫자 블록, `Kinetic Energy` 열 변환(광자 에너지는 `--photon-energy`, 기본값 Al Kα 1486.6 eV) |
| 엑셀 `.xlsx` / `.xlsm` | 모든 시트에서 숫자 표를 찾습니다. 에너지 열은 머리글(`Binding Energy (eV)`, `BE`, `KE`, `eV`)이나 단조로운 열로 정합니다. 영역마다 시트 하나, 공통 축에 시료마다 세기 열 하나, 나란히 놓인 에너지/세기 쌍, 시트 하나에 여러 표를 지원합니다. 제조사의 `Background` / `Envelope` / `Residual` / 피크 열은 건너뛰고 측정한 `Counts / s`를 씁니다. `Photon energy`, `Dwell time`, `Number of scans` 행을 읽고, `C1s Scan` 같은 시트나 표 제목을 레시피 영역과 맞춥니다. `--sheet`, `--energy-col`, `--intensity-col`로 직접 지정할 수 있습니다 |
| VAMAS `.vms` | ISO 14976 NORM / REGULAR 및 IRREGULAR 스캔. 운동 에너지는 광원 에너지로 변환하고, 체류 시간과 스캔 수는 가중치에 씁니다. 파라미터 포함/제외 목록이 있는 파일은 메시지를 내고 읽지 않습니다 |

세기가 **counts**이면 Poisson 가중치를 씁니다. **cps** 파일은 체류 시간과 스캔 수가 있어야 가중할 수
있습니다(VAMAS에서 읽거나 Python에서 `dwell_time_s` / `n_scans`로 지정). 그렇지 않으면 가중하지 않고
피팅하며 프로젝트 파일에 그렇게 적습니다.

제조사 전용 바이너리 형식은 지원하지 않습니다. 장비 소프트웨어에서 VAMAS나 ASCII로 내보내십시오. 다른
형식의 판독기는 `xps_autofit.readers.register_reader`로 등록할 수 있습니다.

## 저장소 구조

| 경로 | 내용 |
|---|---|
| `src/xps_autofit/core/` | 배경, 피크 모양, 피팅, 제약 조건, 등급, 부트스트랩, 정량 |
| `src/xps_autofit/automation/` | 피크 검출, 모델 선택, 일괄 처리, 서베이 식별, 레시피 제안. `main`에는 서베이 조성, 시리즈, VBM, UPS, REELS, 띠 어긋남도 있음 |
| `src/xps_autofit/readers/` | CSV, 엑셀, VAMAS 판독기와 등록부 |
| `src/xps_autofit/database/` | 결합 에너지, 서베이 선, 감도 인자와 출처 |
| `src/xps_autofit/recipes/` | 내장 레시피(YAML) |
| `src/xps_autofit/export/` | 표, 그림, 프로젝트 JSON, Origin CSV, PDF 보고서 |
| `src/xps_autofit/gui/` | 데스크톱 프로그램(PySide6, PyQtGraph) |
| `src/xps_autofit/cli.py`, `synthetic.py` | 명령줄, 합성 스펙트럼 생성기 |
| `examples/` | 참값과의 비교, 화면 캡처 스크립트 |
| `tests/` | 시험 모음 |
| `docs/` | 알고리즘, 프로그램, 레시피, 설치 안내, 그림 |
| `packaging/`, `.github/workflows/` | 설치 파일 스크립트, CI·설치 파일·배포 워크플로 |

계산 엔진(`core`, `automation`, `readers`, `database`, `export`)은 Qt 없이 동작하고 네트워크에 접속하지
않습니다.

## 검증

`tests/`에는 참값을 아는 합성 데이터 시험이 있습니다.

- 피크 모양의 정규화와 FWHM, Doniach-Šunjić 피크와 합성 금속 피크에서 비대칭도 복원
- Shirley 형 배경에서 Shirley 복원, Tougaard의 끝점 거동, 고분자형 손실 배경에서 고분자 단면적이 S 2p
  면적을 2 % 이내로 복원하고 universal 단면적은 두 배 이상 벗어나는 것, 능동 Shirley와 Tougaard의
  오프셋과 산란 인자 복원
- 단일 및 겹친 Voigt 피크의 중심, 면적, FWHM 복원
- 어깨 검출, 잔차 진단, 잔차로 가르는 동점 처리
- 스파이크가 있는 데이터에서 강건 손실과 스파이크 마스크가 S 2p 이중선 두 개를 복원하는 것, 분리되지
  않은 성분의 상관 경고, 좋은 피팅과 나쁜 피팅의 등급
- 합성 서베이 일곱 개의 원소 식별(없는 원소를 보고하지 않음, Bi 4f / S 2p 겹침은 애매하다고 보고)
- 부트스트랩의 원자 백분율 전파
- 산란 인자 제한이 필요했던 C 1s 사례에서의 능동 배경, GL 곱 피크(정규화, 극한, 선폭, 피팅 복원),
  정량 보정 계산과 레시피 왕복 저장
- 화면 없이 실행한 데스크톱 프로그램: 불러오기, 피팅, FIT ALL, 끌기, 편집, 이름 바꾸기, 실행 취소·다시
  실행, 전하 보정, 조성, 비교 보기, 부트스트랩, 내보내기, PDF 보고서, Tougaard 단면적 선택, 일괄 처리,
  원소 식별, 업데이트 알림, 어두운 테마와 밝은 테마, Origin 풍 / 장비 모양 그래프(테두리 축, 안쪽 눈금,
  색, 설정 유지, 현재 피팅 다시 그리기)
- S 2p 갈라짐과 면적비 유지, 산화 전후의 P3HT 형 스펙트럼에서 올바른 성분 수, 신호 대 잡음비가 낮을 때
  과적합하지 않는 것
- 내림차순 축과 간격이 고르지 않은 에너지 축
- CSV 변형, 운동 에너지 열, VAMAS 왕복 저장, 지원하는 모든 엑셀 배치(영역별 시트, 공통 축 시리즈, 나란한
  쌍, 제조사 내보내기, 정보 행, 열 직접 지정, 내용으로 형식 판별)
- 일괄 실행과 단일 실행의 결과 일치
- Origin 풍과 classic 그림(테두리 축, 눈금 방향, 색), 합성 서베이에서 레시피 제안(영역, 이중선, RSF, 전하
  기준, 대전된 시료, 명령줄), 세션 파일(제목, 이동량, 피팅, 레시피를 새 창에 복원, 없는 파일 허용, 프로젝트
  파일 거부, 열려 있던 피팅 유지)
- 장비 RSF 라이브러리(CSV / YAML 읽기, 오류, 레시피와 Scofield 값보다 우선, 일괄 처리, 레시피 키, 명령줄,
  프로그램)와 Components 표의 화학 상태 제안
- 조성을 아는 합성 서베이 네 개에 대한 서베이 조성(상대 6 % 이내, 운동 에너지 보정, 대전, 계수 통계가 없는
  경우)과 조성 시리즈(이름 순서, 영역 합산, 빠진 시료, 일괄 표, 그림과 Origin 파일, 프로그램의 대화 상자와
  내보내기)
- Origin 내보내기(머리글 행, 열 순서, 값, 성분 표, 비교 쌍, 일괄 형식, Program Files에서 Origin 찾기, 파일
  열기)와 다시 그릴 때 그래프 항목을 해제하는 것
- 합성 가전자대의 가전자대 최대(분해능 0.5 eV에서 0.04 eV 이내, 0.9 eV에서는 낮게 읽힘, 구간 직접 지정,
  거부하는 범위, 평탄한 기준선 대체, 명령줄, 그림, 프로그램, `report: vbm` 영역이 있는 막 세 개의 일괄 처리)
- 합성 스펙트럼의 UPS 일함수와 이온화 에너지(Chung-Everhart 2차 전자. 일함수는 분해능의 약 1/3만큼 낮게
  읽히며 0.1 eV 분해능에서 0.02 eV, 이 치우침은 문서에 기록. 바이어스와 운동 에너지 스펙트럼의 페르미 준위
  기준, 성긴 간격, 명령줄, 프로그램, `report: ups` 영역이 있는 일괄 처리와 PDF 보고서)와 Kraut 띠 어긋남(손
  계산, 오차 전파, 정렬 유형, 피팅과 VBM 파일의 값, 프로그램의 대화 상자, 띠 그림)
- 합성 손실 스펙트럼의 REELS 띠틈(Drude 플라스몬 아래에서 `u^0.5`, `u`, `u^1.5`로 커지는 시작점, 탄성 피크
  0.5–1.2 eV, 띠틈 1.5–5.5 eV. 선형 외삽은 휘어지는 시작점에서 0.1–0.5 eV 낮게 읽히고, 문턱 피팅은 탄성
  피크 폭 0.8 eV까지 약 0.2 eV 이내. 치우침 표는 `docs/algorithm.md`. 운동·결합·손실 에너지 축, 짧은 이득 쪽,
  고정 구간, 명령줄, `reels` JSON의 띠틈을 쓰는 Kraut 계산, 프로그램, `report: reels` 영역이 있는 일괄 처리와
  PDF 보고서)
- 성분 사이 연결(간격, 비, 선폭을 정확히 또는 허용 오차 안에서 따름, 오차 전파, 순환과 없는 대상 거부,
  레시피와 프로젝트 왕복 저장, 이름 변경, 성분 표, 프로그램의 오른쪽 클릭 메뉴)과, 카이제곱이 가장 낮은
  초기값이 검사에 걸려도 그 성분 수를 버리지 않는 것
- 파라미터 고정(고정한 선폭과 중심이 다시 피팅하거나 끌어도 유지됨), 그래프 옵션(축 이름, 글꼴, 범례,
  채우기, 범위, 설정 유지, 대화 상자 왕복), 설정 패널에서 저장한 레시피(피팅한 성분을 후보 상태로 포함)
- 강건 피팅을 포함한 프로젝트 저장 / 불러오기 / 검증
- 화면 없이 실행한 데스크톱 프로그램(피팅, 끌어서 다시 피팅, 부트스트랩, 식별, 업데이트 알림, 설정 왕복)

`pytest`로 실행합니다(`main` 기준 303개, 약 8분). 실제 장비 데이터나 다른 프로그램과의 비교는 v1.0 계획에
들어 있으며 아직 하지 않았습니다. 이 비교에 쓸 측정 스펙트럼을 나눠 주실 수 있다면 Discussions에 글을 남겨
주십시오.

## 한계

- **측정 스펙트럼으로 검증한 적이 아직 없습니다.** 위의 확인은 모두 참값을 아는 합성 데이터로 했습니다.
  수치를 발표하기 전에 평소 쓰던 방법과 비교하십시오.
- **제안은 확정이 아닙니다.** 서베이 식별, 화학 상태 제안, 후보 구간은 대표적인 문헌 위치를 씁니다. 실제
  서베이에는 위성 피크, 플라스몬, 대전이 있으므로 고분해능 영역으로 확인해야 합니다.
- **서베이 조성**은 추정값입니다. 실제 서베이에서는 상대 10–20 %의 차이를 예상하십시오.
- **`auto`는 Doniach-Šunjić 피크를 고르지 않습니다.** 이 피크의 꼬리는 배경과 서로 주고받을 수 있어서 대칭
  데이터에서도 기준값이 이 모양을 선호할 때가 있습니다. 금속이면 직접 지정하십시오.
- **능동 배경이 언제나 더 나은 것은 아닙니다.** 겹친 C 1s 성분에서는 배경이 피크와 면적을 주고받을 수
  있습니다. 그래서 기본값은 static입니다.
- **UPS 일함수는 에너지 분해능의 약 1/3만큼 낮게 읽힙니다.** 표준 오차보다 큰 치우침이므로 같은 분해능으로
  잰 값끼리 비교하십시오.
- **REELS 띠틈은 읽는 방법에 따라 달라집니다.** 시작점이 휘어 있으면 선형 외삽이 낮게 읽히므로 문턱 피팅
  값도 함께 보십시오.
- **여러 종류가 섞인 폴더를 일괄 처리하면 에너지 범위만 겹치는 파일도 피팅합니다.** 폴더에 서베이가 있으면
  서베이가 포함하는 모든 영역에 맞춰지고, 대개 `needs_review`와 낮은 등급으로 끝납니다. 요약 표를 상태와
  등급으로 걸러 쓰십시오.
- **제조사 바이너리 파일**과 파라미터 포함/제외 목록이 있는 VAMAS 파일은 읽지 않습니다.

## 문제 해결

| 증상 | 원인과 해결 |
|---|---|
| `pip install xps-autofit`이 패키지를 찾지 못함 | PyPI에 없는 패키지입니다. 릴리스의 wheel이나 GitHub 주소를 쓰십시오([설치](#설치)) |
| `invalid choice: 'vbm'`(또는 `ups`, `reels`, `band-offset`) | v0.6.0을 쓰고 있습니다. 이 명령은 `main`에만 있습니다 |
| `no recipe region matches the energy ranges in this file` | 스펙트럼이 영역 범위의 60 % 이상을 덮어야 합니다. `xps-autofit info FILE`로 축을 확인하거나 `--range`를 지정하십시오 |
| 에너지가 크게 어긋남 | 운동 에너지 축이 다른 광자 에너지로 변환되었습니다. `--photon-energy`를 지정하십시오 |
| 다른 열을 읽음 | `--energy-col`, `--intensity-col`, 엑셀은 `--sheet`를 쓰십시오 |
| 보고서에 `weighted=False` | 세기가 체류 시간과 스캔 수가 없는 cps이거나 임의 단위입니다. counts로 내보내거나, 실제로 counts이면 `--intensity-unit counts`를 지정하십시오 |
| `ambiguous` | 두 모델이 여유 폭 안에 있습니다. Models 탭이나 `_models.csv`를 읽고, 화학적 근거로 선폭이나 후보를 제한하십시오 |
| `withheld` | 면적에 표준 오차가 없습니다. 대개 선폭이나 중심이 허용 범위의 끝에 걸린 경우이며, 어느 값인지 notes에 나옵니다. 이 면적을 그대로 보고하지 말고, 그 범위나 성분이 시료에 맞는지 확인해 레시피를 고친 뒤 다시 피팅하십시오 |
| `needs_review` | 물리 검사를 통과한 모델이 없습니다. 이유는 피팅 결과 아래에 나옵니다 |
| 조성이 `NOT_CALCULABLE` | 감도 인자가 없습니다. 영역에 `rsf`를 추가하십시오 |
| 조성이 `WITHHELD` | 조성에 쓴 면적 가운데 표준 오차가 없는 것이 있습니다. 어느 영역인지 note에 나옵니다. 모든 비율이 그 면적에 달려 있으므로 그 영역의 피팅부터 바로잡으십시오(위의 `withheld` 참고) |
| Windows나 macOS가 실행을 막음 | 서명되지 않은 빌드입니다. [설치](#설치)를 참고하십시오 |
| 업데이트 확인을 끄고 싶음(관리되는 컴퓨터) | *Help > Check for updates at startup*을 끄거나 `XPS_AUTOFIT_NO_UPDATE_CHECK=1`을 설정하십시오 |
| Windows에서 Origin을 찾지 못함 | `XPS_AUTOFIT_ORIGIN`에 프로그램 경로를 지정하십시오 |

## 로드맵

| 단계 | 버전 | 내용 |
|-------|---------|---------|
| 1 | v0.1.0 | 피팅 엔진, 판독기, Shirley/Tougaard, Voigt, 이중선, 모델 선택, 명령줄, 내보내기 |
| 2 | v0.2.0 | PySide6 + PyQtGraph 데스크톱 프로그램, 대화형 피크 편집 |
| 3 | v0.3.0 | 능동 배경, Doniach-Šunjić 피크, 잔차 진단, 부트스트랩 조성 오차, 프로그램의 진단·불확도, 설치 파일 |
| 3 | v0.4.0 | 강건 손실과 스파이크 마스크, 파라미터 상관, 품질 등급, 서베이 원소 식별, 업데이트 알림 |
| 3 | v0.5.0 | Composition 탭, 전하 보정, FIT ALL, 실행 취소·다시 실행, 쌓기가 있는 비교 보기, 범위를 제한한 능동 배경, GL 곱 피크, 에너지에 따른 정량 보정 |
| 3 | v0.6.0 | 세션 파일, 서베이에서 레시피 제안, Origin 풍 그림과 그래프, Origin 내보내기, 파라미터 고정, 그래프 옵션, 업데이트 자동 설치, Intel Mac 빌드(최신 릴리스) |
| 3 | v0.7.0 | 서베이 조성, 조성 시리즈(깊이 프로파일, 시료 시리즈), 장비 RSF 라이브러리, 프로그램의 화학 상태 제안, 고분자 Tougaard 단면적, PDF 보고서, 성분 사이 연결, 가전자대 최대, UPS 일함수와 이온화 에너지, REELS 띠틈, Kraut 띠 어긋남(`main`에 있음, 미배포) |
| 4 | v1.0.0 | 측정 데이터와 다른 소프트웨어로 검증 |
| 5 | v2.0 | PCA / 다변량 분석, 대규모 일괄 처리, 모델 추천 |

## 기여와 인용

문제는 [Issues](https://github.com/jongsu-king/xps-autofit-studio/issues)에 버전, 명령 또는 순서, 가능하면
프로젝트 JSON을 붙여 알려 주십시오. 보안 문제는 비공개 권고로 알려 주십시오([SECURITY.md](SECURITY.md)).

이슈와 풀 리퀘스트를 환영합니다. [CONTRIBUTING.md](CONTRIBUTING.md)에 기본 규칙이 있습니다(엔진은 GUI와
분리, 피팅은 원본 데이터로, 모든 수치는 재현 가능, 참고 자료에는 출처 표기). 질문과 피팅 상담은
[Discussions](https://github.com/jongsu-king/xps-autofit-studio/discussions)에 남겨 주십시오.

인용 정보는 [CITATION.cff](CITATION.cff)에 있습니다(GitHub의 *Cite this repository* 단추). 모든 릴리스는
Zenodo에 보관됩니다. 대표 DOI [10.5281/zenodo.24071088](https://doi.org/10.5281/zenodo.24071088)은 항상 최신
버전으로 연결되며, 릴리스마다 DOI가 따로 있습니다(0.6.0:
[10.5281/zenodo.24096285](https://doi.org/10.5281/zenodo.24096285), 0.5.0:
[10.5281/zenodo.24071089](https://doi.org/10.5281/zenodo.24071089)).

## 라이선스

MIT. [LICENSE](LICENSE)를 보십시오. 공개 자료에서 모은 참고 데이터의 출처는 `xps_autofit/database`에
적혀 있습니다.
