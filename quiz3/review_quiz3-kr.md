# 퀴즈 3 검토 - R을 이용한 GTF 속성 파싱

**검토 범위:** 독립적인 검증만 수행했다. 이 검토 과정에서 `quiz3/` 내의
파일은 수정하지 않았다. 아래의 모든 수치는 R 스크립트가 출력한 결과나
`README.md`를 그대로 신뢰하지 않고, 원본 `test.anno.gtf.gz`를 Python으로
직접 파싱하여 다시 산출했다. Python 검증에서는 R 스크립트와 별도로 정규식을
사용해 속성을 추출했다.

## 과제 요구사항 (docs/intro.md)

R에서 `test.anno.gtf.gz`를 사용하여 다음을 보고한다.

- (a) `ENSG`로 시작하는 고유한 `gene_id` 개수
- (b) `ENST`로 시작하는 고유한 `transcript_id` 개수
- (c) 고유한 `transcript_type` 개수
- (d) `output1.txt`: 고유한 `gene_id` 표
- (e) `output2.txt`: 고유한 `gene_type` 표
- (f) `output3.txt`: 고유한 `gene_type`과 각 유형에 속하는 gene 수로 구성된 2열 표
- (g) `output4.txt`: `gene_type == "miRNA"`인 고유한 `gene_name` 표

## 디스크에서 확인한 파일

```text
quiz3/
├── README.md
├── code/quiz3_parse_gtf.R
├── code/run_quiz3.sh
├── input/test.anno.gtf.gz        (27 MB, GENCODE GRCh38 v32 / Ensembl 98)
├── logs/quiz3_run.log
└── output/
    ├── output1.txt                (고유한 gene_id 60,609행 + header)
    ├── output2.txt                (고유한 gene_type 40행 + header)
    ├── output3.txt                (gene_type/n_genes 40행 + header)
    ├── output4.txt                (miRNA gene_name 1,879행 + header)
    └── final_numbers.txt          ((a)/(b)/(c) 요약)
```

퀴즈 3은 이전 세션에서 `code/quiz3_parse_gtf.R`을 사용해 이미 완전히
실행되었다. 이 스크립트는 외부 패키지 없이 base R의 `read.delim`과
정규식 기반 속성 추출을 사용한다. 이번 검토에서는 원본 GTF를 처음부터
독립적으로 다시 파싱하고, 모든 수치와 출력 파일을 별도의 계산 결과와
대조했다.

## 수행한 독립 검증

`input/test.anno.gtf.gz`를 Python으로 직접 다시 파싱하여 전체 1,769,307개의
주석이 아닌 행에서 `gene_id`, `transcript_id`, `gene_type`,
`transcript_type`, `gene_name` 속성을 독립적으로 추출했다. Feature별
행 수는 gene 60,609개, transcript 108,610개, exon 750,826개, CDS
572,927개, UTR 160,035개, start_codon 58,155개, stop_codon 58,049개,
Selenocysteine 96개였다.

| 검사항목 | README / final_numbers.txt의 값 | 독립적으로 다시 산출한 결과 | 판정 |
|---|---|---|---|
| 입력 GTF의 SHA-256 | `1538ab22...5d2fe5a` | `hashlib.sha256`으로 다시 계산한 64자 digest와 동일 | 일치 |
| (a) 고유한 `gene_id` (ENSG) | 60,609 | 모든 `gene_id`를 Python 정규식으로 추출한 결과 고유값 60,609개. 파일 전체에 ENSG로 시작하지 않는 `gene_id`가 하나도 없음을 추가로 확인했으므로 `^ENSG` 조건은 실제 데이터를 제거하지 않는 안전장치이다. | 일치 |
| (b) 고유한 `transcript_id` (ENST) | 108,610 | Python 정규식 추출 결과 고유값 108,610개이며, ENST로 시작하지 않는 값은 없었다. | 일치 |
| (c) 고유한 `transcript_type` | 42 | 모든 행의 `transcript_type`을 Python 정규식으로 추출한 결과 고유값 42개 | 일치 |
| 고유한 `gene_type` | 40 | Python 정규식 추출 결과 고유값 40개 | 일치 |
| 고유한 miRNA `gene_name` | 1,879 | `gene_type == "miRNA"`로 필터링한 Python 정규식 추출 결과 고유한 gene name 1,879개. miRNA로 분류된 5,643개 행 중 `gene_name`이 누락된 행은 없었다. | 일치 |
| `output1.txt` 내용 | 고유한 `gene_id` 60,609개 | 파일을 읽어 독립적으로 추출한 `gene_id` set과 비교한 결과 동일했으며, 파일이 알파벳순으로 정렬된 것도 확인했다. | 일치 |
| `output2.txt` 내용 | 고유한 `gene_type` 40개 | 독립적으로 추출한 set과 비교한 결과 동일 | 일치 |
| `output3.txt` 내용 | `gene_type`과 `n_genes`, 40행 | 독립적으로 만든 `gene_id → gene_type` mapping을 이용해 각 `(gene_type, count)` pair를 비교한 결과 40개 유형 모두 동일했다. GTF feature 행이 아니라 고유한 gene을 계산했다. 모든 count의 합은 전체 gene 수와 같은 60,609이다. | 일치 |
| `output4.txt` 내용 | 고유한 miRNA `gene_name` 1,879개 | 독립적으로 추출한 결과와 set 비교 시 동일 | 일치 |
| 각 `gene_id`가 정확히 하나의 `gene_type`에 대응하는지 여부 | 암묵적인 전제 | 전체 1,769,307개 행을 확인한 결과, 하나의 `gene_id`가 둘 이상의 서로 다른 `gene_type`에 대응하는 경우가 없었다. | 확인됨 - `output3.txt`에 사용한 gene별 type mapping은 모호하지 않음 |
| 실행 log에 error가 없는지 여부 | - | `logs/quiz3_run.log`에서 “Reading GTF” → “Parsing attributes” → 최종 수치 표 → “Wrote output files” 순으로 경고나 error 없이 실행되었다. | 정상 |

## 방법론 관련 참고사항

다음은 결함은 아니지만 기록할 가치가 있는 사항이다.

1. **`output1.txt`/`output4.txt`에 사용한 필터는 이 파일에서는 결과를
   변경하지 않았다.** GTF의 모든 `gene_id`가 이미 `ENSG`로 시작하고,
   모든 `transcript_id`가 `ENST`로 시작한다. 따라서 R 스크립트의
   명시적 필터는 실제 결과를 결정하는 필터라기보다 비정상적인 행을
   방지하는 방어적 조건이다. 이는 좋은 구현 방식이며 보고된 수치를
   변경하지 않는다.
2. **`output3.txt`는 GTF 행이 아니라 각 `gene_type`에 속하는 고유한
   gene을 계산한다.** 하나의 gene에는 exon, CDS, UTR 등 여러 feature 행이
   있으므로 단순히 행 수를 계산하면 과대계산된다. R 스크립트와 독립 검증
   모두 `unique()`로 중복을 제거한 `gene_id`와 `gene_type` pair를
   사용했으며, 그 결과 정확히 gene당 한 번씩 계산되었다.
3. **`gene_type`은 `gene_name`으로 추론하지 않고 주석에 기록된 값을
   그대로 사용한다.** 예를 들어 `gene_name "SNORD138"`은 이름만 보면
   small nucleolar RNA처럼 보이지만, 원본 GTF에서는
   `ENSG00000284078.1`에 대해 `gene_type "miRNA"`로 명시되어 있다.
   따라서 이 gene은 `output4.txt`에 포함되며, 이는 gene name의 pattern을
   추정하지 않고 과제의 지시대로 실제 `gene_type` 속성을 사용한 올바른
   동작이다.
4. 이 검토를 수행한 환경에서는 `Rscript`가 `PATH`에 없어 R 스크립트를
   다시 실행하지 못했다. 대신 같은 원본 입력 파일을 Python으로 독립적으로
   파싱하고 기존 출력 파일과 비교하여 결과를 검증했다. 따라서 결과의
   정확성은 결과를 생성한 언어와 관계없이 확인되었다.

## 발견된 문제

없음. 보고된 수치, 출력 파일 내용, 원본 GTF를 처음부터 다시 파싱한 독립
결과 사이에서 불일치는 발견되지 않았다.

## 결론

퀴즈 3은 완전하며 결과가 정확하다. 다섯 개의 산출물
(`output1.txt`-`output4.txt`, `final_numbers.txt`)을 원본
`test.anno.gtf.gz`를 Python으로 처음부터 다시 파싱한 결과와 독립적으로
대조했다. 모든 수치(고유한 gene_id 60,609개, transcript_id 108,610개,
transcript_type 42개, gene_type 40개, miRNA gene_name 1,879개)와 각 출력
파일의 row set이 일치했다. `output3.txt`의 `gene_type`별 gene 수 계산은
GTF 행 수가 아니라 gene을 기준으로 올바르게 중복을 제거하며,
`output4.txt`의 miRNA 필터는 gene name으로 추정하지 않고 실제
`gene_type` 속성을 올바르게 사용한다. 이 검토 과정에서 파일은 수정하지
않았다.
