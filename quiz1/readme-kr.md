# Quiz 1: HOMER Peak Annotation

> 이 문서는 `README.md`의 한국어판이다. 명령어, 파일 경로, 버전 및 검증 수치는 영어 원문과 동일하다.

## 상태

완료. hg19 genome package를 사용한 HOMER annotation이 성공적으로 실행되었다.

## 과제

HOMER를 설치하고, hg19 genome build와 `annotatePeaks.pl`을 사용하여 제공된 `TEST.hg19.bed` 파일을 annotation한다.

## 입력

- 파일: `input/TEST.hg19.bed`
- Genome build: hg19
- Record 수: 269
- 열: chromosome, start, end, variant ID
- SHA-256: `ad99221ac8caf9ba9ec07fb4d0480b87441eeaee0a43c68145e1a95fce876754`

입력 QC 결과 269개의 variant ID와 269개의 genomic position이 모두 고유했다. 모든 행은 최소 네 개의 유효한 tab-delimited field를 가지고 있으며 23개 chromosome에 걸쳐 분포한다.

## 소프트웨어

- HOMER v5.1
- HOMER human organism package v7.0
- HOMER hg19 genome/annotation package v7.0
- Perl 5.34.1
- 실행 플랫폼: Apple Silicon macOS

HOMER 설치본과 genome data는 용량이 크고 설치 스크립트로 재현할 수 있으므로 의도적으로 Git에서 제외했다.

## 설치

Repository root에서 다음 명령을 실행한다.

```bash
bash quiz1/code/install_homer.sh
```

이 스크립트는 HOMER와 hg19를 `quiz1/software/` 아래에 로컬로 설치하고, 설치 로그를 `quiz1/logs/`에 기록한다.

## 분석

Repository root에서 다음 명령을 실행한다.

```bash
bash quiz1/code/run_quiz1.sh
```

실제로 실행되는 HOMER 명령은 다음과 같다.

```bash
quiz1/software/bin/annotatePeaks.pl \
  quiz1/input/TEST.hg19.bed hg19 \
  > quiz1/output/TEST.hg19.annotated.txt \
  2> quiz1/logs/annotatePeaks.hg19.log
```

## 출력

- `output/TEST.hg19.annotated.txt`: 과제에서 요청한 HOMER annotation table
- `logs/annotatePeaks.hg19.log`: 실행 메시지와 warning. 로컬에 보관

## 검증

- 입력 record: 269
- Annotation 출력 record: 269
- 고유한 입력 variant ID: 269
- 고유한 출력 variant ID: 269
- 입력/출력 variant ID 집합: 동일
- 출력 열 수: 19
- HOMER에 전달한 genome build: `hg19`
- HOMER 버전: v5.1

모든 입력 BED record에 대해 하나의 annotation 출력 행이 유지되었다. 출력은 HOMER annotation table의 좌표 표현법을 사용하며, 원본 BED 파일은 변경하지 않고 `input/` 아래에 보존했다.

### 좌표 및 행 순서에 관한 주의사항

제공된 SNP 형태의 BED 파일은 269개 record를 모두 `start == end`로 표현한다. 이는 표준적인 one-base BED interval이 아니라 zero-width 표현이다. 과제에서 제공된 파일에 직접 HOMER를 실행하라고 명시했기 때문에 입력을 임의로 변경하지 않았다. HOMER는 BED start에 1을 더하여 one-based 좌표로 변환하는 반면 BED end는 그대로 유지하므로, 생성된 annotation table에서 해당 record는 `Start > End`가 된다. 이 annotation table은 과제에서 직접 요청한 HOMER 출력이지만, 원래 의도된 좌표 규칙을 먼저 확인하지 않고 출력의 start/end field를 표준적인 one-base interval로 다시 사용해서는 안 된다.

HOMER는 입력 BED의 행 순서를 보존하지 않는다. 따라서 검증에서는 줄 번호가 아니라 `PeakID`를 기준으로 record를 비교한다. HOMER는 Perl hash를 순회하기도 하므로, `run_quiz1.sh`는 재실행 사이의 행 순서와 동일 거리 transcript 선택을 재현할 수 있도록 `PERL_HASH_SEED=0`과 `PERL_PERTURB_KEYS=0`을 고정한다.

## 재현성 참고사항

로컬 HOMER 설치본은 약 5.8 GB이므로 Git에서 제외했다. 설치 스크립트에는 설치를 재현하는 데 필요한 명령이 기록되어 있으며 관련 로그도 생성된다. 실행 스크립트는 QC 보고서에 버전을 고정하여 입력하지 않고 HOMER의 `config.txt`에서 실제 설치 버전을 읽는다. 결과 파일과 QC summary는 크기가 작으며 제출 package에 포함할 예정이다.
