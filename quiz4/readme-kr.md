# 퀴즈 4: FASTA 정렬 및 genetic alteration 계산

## 과제

`test.fasta`와 `reference.fasta`를 사용하여 다음을 수행한다.

1. Python을 사용하여 test read를 reference read에 정렬
2. Test와 reference 사이의 mutation 개수 계산
3. 정렬된 test read를 `al-test.fasta`로 저장
4. 정렬된 reference read를 `al-reference.fasta`로 저장
5. 정렬된 두 FASTA sequence 사이의 모든 mutation, deletion, insertion을
   출력하는 `count-genetic.alterations.py` 작성

## 입력

```text
quiz4/input/test.fasta
quiz4/input/reference.fasta
```

SHA-256 checksum:

```text
80959acb1c9dcd0de73f511a2c4f11f75f995ea131455cc065ac4af352f3cdbe  quiz4/input/test.fasta
01169a86fd05a6bf96edfd93363d0eafd797b54315710c01b76bba92365328d6  quiz4/input/reference.fasta
```

정렬 전 두 입력 sequence의 길이는 각각 808 bp이다.

## 소프트웨어

- Python 3
- 외부 Python 패키지는 필요하지 않다.

## 실행 방법

저장소의 root directory에서 다음을 실행한다.

```bash
bash quiz4/code/run_quiz4.sh
```

Wrapper script는 다음 명령을 실행한다.

```bash
python3 quiz4/code/align_sequences.py \
  --reference quiz4/input/reference.fasta \
  --test quiz4/input/test.fasta \
  --outdir quiz4/output

python3 quiz4/code/count-genetic.alterations.py \
  --reference quiz4/output/al-reference.fasta \
  --test quiz4/output/al-test.fasta \
  --outdir quiz4/output
```

## 정렬 방법

Python으로 직접 구현한 global Needleman-Wunsch alignment를 사용했다.

Scoring은 다음과 같다.

```text
match = 2
mismatch = -1
gap = -2
```

Insertion과 deletion은 reference sequence를 기준으로 다음과 같이 정의한다.

- mutation: reference base와 test base가 모두 존재하지만 서로 다름
- deletion: reference에는 base가 있지만 test read에는 해당 base가 없음
- insertion: reference에는 base가 없지만 test read에는 base가 존재함

## 출력 파일

```text
quiz4/output/al-reference.fasta
quiz4/output/al-test.fasta
quiz4/output/genetic_alterations.txt
quiz4/output/genetic_alterations_summary.txt
```

## 최종 결과

정렬된 두 sequence의 길이는 모두 810 bp이다.

| Alteration 유형 | 개수 |
|---|---:|
| mutation | 2 |
| deletion | 2 |
| insertion | 2 |
| 전체 altered base | 6 |

전체 alteration 표는 다음 파일에 저장되어 있다.

```text
quiz4/output/genetic_alterations.txt
```

검출된 alteration은 다음과 같다.

| 유형 | Alignment position | Reference position | Test position | Reference base | Test base |
|---|---:|---:|---:|---|---|
| mutation | 115 | 115 | 115 | T | C |
| mutation | 405 | 405 | 405 | T | A |
| deletion | 722 | 722 | - | T | - |
| deletion | 723 | 723 | - | T | - |
| insertion | 751 | after_750 | 749 | - | A |
| insertion | 752 | after_750 | 750 | - | A |

## 검증

다음을 확인했다.

- 정렬된 reference FASTA와 test FASTA의 길이가 같다.
- 정렬된 각 column은 match, mutation, deletion 또는 insertion 중 하나로
  분류된다.
- `genetic_alterations_summary.txt`의 수치가 상세 alteration 표와
  일치한다.
- Gap 문자는 정렬된 출력 FASTA에만 존재하며 원본 입력 FASTA에는 없다.
