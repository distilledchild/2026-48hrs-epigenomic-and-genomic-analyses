# 퀴즈 3: GTF 속성 파싱

## 과제

`test.anno.gtf.gz`를 R에서 파싱하여 다음을 보고한다.

1. `ENSG`로 시작하는 고유한 `gene_id`의 개수
2. `ENST`로 시작하는 고유한 `transcript_id`의 개수
3. 고유한 `transcript_type`의 개수
4. `output1.txt`: 고유한 `gene_id` 목록
5. `output2.txt`: 고유한 `gene_type` 목록
6. `output3.txt`: 고유한 `gene_type`과 각 gene type에 속하는 gene 수
7. `output4.txt`: `gene_type == "miRNA"`인 고유한 `gene_name` 목록

## 입력

- `input/test.anno.gtf.gz`
- 출처: 퀴즈 이메일에서 제공된 Dropbox 링크
- SHA-256:

```text
1538ab226b12a1295231a2edcaff3eba6b91821fb66a02d5b9d064a0d5d2fe5a  quiz3/input/test.anno.gtf.gz
```

파일 header에 따르면 이 annotation은 GENCODE GRCh38 version 32 /
Ensembl 98이다.

## 소프트웨어

- R 4.5.2
- Base R 이외의 추가 패키지는 필요하지 않다.

## 실행 방법

저장소의 root directory에서 다음을 실행한다.

```bash
bash quiz3/code/run_quiz3.sh
```

동일한 직접 실행 명령은 다음과 같다.

```bash
Rscript quiz3/code/quiz3_parse_gtf.R quiz3/input/test.anno.gtf.gz quiz3/output
```

## 출력 파일

```text
quiz3/output/output1.txt
quiz3/output/output2.txt
quiz3/output/output3.txt
quiz3/output/output4.txt
quiz3/output/final_numbers.txt
```

## 최종 수치

| 항목 | 값 |
|---|---:|
| `ENSG`로 시작하는 고유한 `gene_id` | 60,609 |
| `ENST`로 시작하는 고유한 `transcript_id` | 108,610 |
| 고유한 `transcript_type` | 42 |
| 고유한 `gene_type` | 40 |
| 고유한 miRNA `gene_name` | 1,879 |

## 검증

다음을 확인했다.

- `output1.txt`에는 고유한 gene ID 60,609개와 header 1행이 들어 있다.
- `output3.txt`의 `n_genes` 열을 합하면 60,609로, 고유한 ENSG gene
  ID의 전체 개수와 일치한다.
- 독립적인 Python 정규식 검증에서도 동일한 값이 산출되었다.

```text
python_unique_gene_id 60609
python_unique_transcript_id 108610
python_unique_transcript_type 42
python_unique_gene_type 40
python_unique_gene_type_gene_pairs 60609
python_miRNA_gene_names 1879
```

## 가정

- GTF 파일의 정확한 `gene_id`와 `transcript_id` 속성값을 유지하기 위해
  `ENSG00000000003.15` 및 `ENST00000373020.9`와 같은 version이 포함된
  GENCODE ID를 그대로 사용했다.
- `output3.txt`에서는 exon, CDS, UTR처럼 반복되는 GTF feature 행 수가
  아니라 각 `gene_type`에 속하는 고유한 `gene_id`의 개수를 계산했다.
