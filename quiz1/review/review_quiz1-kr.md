# Quiz 1 검토 — `TEST.hg19.bed`에 대한 HOMER `annotatePeaks.pl` 실행

> 이 문서는 `review_quiz1.md`의 한국어판이며, 최초 독립 검토와 이후의 대응 및 해결 내용을 모두 포함한다.

**검토 범위:** 독립적인 검증만 수행했다. 이 검토 과정에서는 `quiz1/` 내부의 파일을 수정하지 않았다.

## 과제 요구사항 (`docs/intro.md`)

HOMER를 설치하고, 제공된 `TEST.hg19.bed` 파일에 대해 hg19 genome build를 사용하여 `annotatePeaks.pl`을 실행한 뒤 코드와 출력 파일을 제출한다.

## 디스크에서 확인된 파일

```text
quiz1/
├── README.md
├── code/install_homer.sh
├── code/run_quiz1.sh
├── input/TEST.hg19.bed
├── logs/annotatePeaks.hg19.log
├── logs/install_hg19.log
├── logs/install_homer.log
├── logs/run_quiz1.wrapper.log
├── output/TEST.hg19.annotated.txt
├── output/qc_summary.txt
└── software/   (5.7 GB 로컬 HOMER 설치본, .gitignore를 통해 Git에서 제외)
```

Quiz 1은 이전 세션에서 이미 전체 실행을 완료한 상태였다. 이번 검토에서는 분석을 다시 실행하지 않았으며, 기존 `README.md`와 `qc_summary.txt`의 주장을 그대로 신뢰하지 않고 각 수치를 독립적으로 다시 산출하여 확인했다.

## 수행한 독립 검증

| 검증 항목 | 주장된 값 (README / qc_summary.txt) | 독립적으로 재검증한 결과 | 판정 |
|---|---|---|---|
| 입력 record 수 | 269 | `wc -l input/TEST.hg19.bed` → 269 | ✓ 일치 |
| 출력 record 수 | 269 | `wc -l output/TEST.hg19.annotated.txt`에서 header 1개 제외 → 269 | ✓ 일치 |
| 입력/출력 variant ID 집합 동일 | TRUE | Python에서 두 파일을 읽고 `set(input_ids) == set(output_ids)` 비교 → `True`; 양쪽 모두 중복 ID 없음 | ✓ 일치 |
| 사용한 genome build | hg19 | `annotatePeaks.hg19.log`: `Genome = hg19`, `Peak file looks good!`, `Total Peaks: 269` | ✓ 일치 |
| 입력 BED의 SHA-256 | `ad99221ac8caf9ba9ec07fb4d0480b87441eeaee0a43c68145e1a95fce876754` | Python `hashlib.sha256`으로 재계산 → 동일한 64자 digest | ✓ 일치 |
| HOMER 버전 | v5.1 | `install_homer.sh`가 `homer.ucsd.edu`에서 `homer.v5.1.zip`을 내려받았으며 `logs/install_homer.log`에서도 확인 | ✓ 일치 |
| hg19 및 human organism package 설치 | hg19 v7.0, human v7.0 | `software/config.txt`에 `hg19 ... human,default`가 기록되어 있고, `logs/install_hg19.log`에는 `Installing/Updating Organism human (v7.0) for package hg19`가 기록됨. `software/data/genomes/hg19/`에는 23개 chromosome FASTA(chr1–22, chrX), `annotations/{basic,custom,repeats}`, `hg19.tss`가 존재 | ✓ 일치. human package dependency도 실제로 확인됨 |
| 출력 열 수 | README에는 37로 기재 | 실제 header(`head -1 output/TEST.hg19.annotated.txt`)는 **19개**의 tab-separated 열을 가짐: `PeakID, Chr, Start, End, Strand, Peak Score, Focus Ratio/Region Size, Annotation, Detailed Annotation, Distance to TSS, Nearest PromoterID, Entrez ID, Nearest Unigene, Nearest Refseq, Nearest Ensembl, Gene Name, Gene Alias, Gene Description, Gene Type` | **✗ 불일치 — 아래 문제점 참고** |
| Annotation 내용 채움 여부 | — | 전체 파일을 확인한 결과 269개 행 모두 Gene Name, Entrez ID, RefSeq ID, Distance-to-TSS가 비어 있지 않음. annotation category는 intron=124, Intergenic=96, exon=18, promoter-TSS=13, non-coding=8, TTS=6, 3'UTR=4로 합계가 정확히 269이며 `annotatePeaks.hg19.log`의 통계와 일치 | ✓ 일관됨 |
| 설치 로그에 실제 오류가 없는지 | — | 모든 로그에서 `error/fail/cannot/not found`를 검색함. 검색된 `error`는 `variable 'maxError' set but not used`와 같은 무해한 compiler warning뿐이며 설치 또는 실행 실패는 아님 | ✓ 이상 없음 |

## 발견된 문제점

1. **README/QC 문구 오류(표면적인 문제이며 산출물에는 영향 없음):**
   `README.md`의 Validation 섹션에는 `Output columns: 37`이라고 되어 있지만, 실제 HOMER 출력은 19열이다. 추가 `-go` 또는 gene-ontology 열을 요청하거나 붙이지 않은 일반적인 `annotatePeaks.pl` 출력의 올바른 열 수는 19개다. 이는 문서의 오타 또는 copy/paste 오류이며 데이터나 방법론의 결함은 아니다. 기본 출력 파일은 그대로 올바르다.
2. **입력과 출력의 행 순서가 다르다.** HOMER가 내부적으로 자체 peak ID에 따라 peak를 다시 정렬한 것이며, record가 누락되거나 중복된 결과는 아니다. ID *집합*은 동일하고(269 대 269), 누락 또는 중복된 ID가 없음을 확인했다. 이는 버그가 아니라 예상되는 HOMER 동작이지만, 두 파일을 peak ID가 아닌 줄 번호로 비교할 경우 주의해야 한다.
3. 다른 불일치는 발견되지 않았다. BED의 `start == end`인 single-bp variant/SNP 형태 interval은 HOMER의 좌표 변환(BED 0-based half-open → HOMER 1-based inclusive, `Start = BED_start + 1`)으로 올바르게 처리된다. `rs7542260`을 확인한 결과 `chr1 5743196 5743196`이 `chr1:5743197-5743196`으로 변환되었다.

## 결론

Quiz 1은 완전하게 수행되었으며 올바르다. HOMER v5.1, hg19 v7.0 genome package, human v7.0 organism dependency가 올바르게 설치되었다. `annotatePeaks.pl`은 올바른 genome build를 대상으로 오류 없이 실행되었고, 입력 peak 269개는 정확히 일치하는 ID 집합을 가진 269개의 annotation 출력 행과 1:1로 대응한다. Gene/TSS/RefSeq field와 annotation category 분포도 모두 채워져 있으며 HOMER 실행 로그와 내부적으로 일관된다. 확인된 유일한 결함은 `README.md`에 남아 있던 `37 columns` 문구이며 실제 값은 19열이다. 이는 한 줄짜리 문서 수정 사항이지 방법론적 문제는 아니다. 이 검토 과정에서는 파일을 수정하지 않았다.

---

## 대응 및 해결 (2026년 7월 15일)

대응을 위한 변경을 하기 전에 리뷰 지적 사항을 입력, 출력, HOMER source 및 독립적인 재실행 결과와 대조했다.

### 1. README의 출력 열 수 불일치 — 수용 및 해결

리뷰의 지적이 맞다. native HOMER annotation은 37열이 아니라 19열이다. `README.md`는 현재 19열로 수정되었으며, `run_quiz1.sh`는 수동으로 입력한 값에 의존하지 않고 실제 header 열 수를 계산하여 `output/qc_summary.txt`에 기록한다.

### 2. 입력/출력 record 및 annotation 검증 — 수용

독립적으로 확인된 핵심 검증은 여전히 유효하다. 입력 record 269개에서 출력 record 269개가 생성되고, 모든 variant ID는 고유하며, 입력/출력 ID 집합은 동일하다. hg19가 사용되었고 HOMER는 runtime error 없이 완료되었다. 누락되거나 중복된 peak는 없다.

### 3. 행 순서에 대한 설명 — 부분 수용 및 명확화

후속 비교에서 줄 번호가 아닌 `PeakID`를 사용해야 한다는 지적은 맞다. 그러나 HOMER가 자체 peak ID를 기준으로 record를 다시 정렬한다는 설명은 지나치게 구체적이었다. 반복 실행 결과, HOMER의 Perl hash iteration에 따라 출력 순서가 바뀔 수 있으며, gene name, annotation category, TSS distance가 그대로 유지되더라도 같은 거리에 있는 promoter isoform 사이에서 서로 다른 transcript ID가 선택될 수 있음을 확인했다.

제출 명령의 재현성을 확보하기 위해 `run_quiz1.sh`에서 현재 `PERL_HASH_SEED=0`과 `PERL_PERTURB_KEYS=0`을 고정한다. 이후 전체 분석을 두 번 다시 실행했으며 byte 단위로 동일한 출력이 생성되었다. SHA-256은 다음과 같다.

```text
325d99eebaf088a028236b494c363e535c8526fca0b23132fed1d9ab5ff54298
```

### 4. Zero-width 좌표 해석 — 리뷰 결론 정정

제공된 파일의 269개 record는 모두 `start == end`이다. 이는 표준적인 one-base BED interval이 아니다. HOMER의 `bed2pos.pl`은 BED start에 1을 더하고 BED end는 유지하므로, native 출력의 269개 행 모두에서 `Start > End`가 된다. 따라서 별도의 단서 없이 이 변환이 올바르게 처리되었다고 한 기존 설명은 지나치게 강한 결론이었다.

과제에서는 제공된 파일에 HOMER를 실행하라고 명시했다. 따라서 추정한 좌표 규칙에 따라 입력을 조용히 변경하지 않고 원본을 보존했다. 직접 생성된 HOMER 출력은 여전히 요청된 산출물이며, 현재 `README.md`와 `qc_summary.txt`에 이 좌표상의 주의점을 명시적으로 기록했다.

### 5. 버전 보고 — 선제적으로 보강

기존 `run_quiz1.sh`는 QC 값으로 `v5.1`을 고정하여 기록했다. 현재는 HOMER의 `config.txt`에서 실제 설치 버전을 읽으며, 검증된 실행 결과는 여전히 HOMER v5.1로 기록된다.

### 최종 대응 상태

과제는 여전히 완료 상태이며 요구사항을 충족한다. 문서 오류를 수정했고, 결정적인 재실행 결과를 확보했으며, 제공된 zero-width 좌표 규칙을 임의로 변경하지 않고 명시적으로 공개했다.
