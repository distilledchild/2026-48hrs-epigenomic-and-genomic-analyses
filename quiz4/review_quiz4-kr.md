# 퀴즈 4 검토 - FASTA 정렬 및 mutation/indel 계산

**검토 범위:** 독립적인 검증만 수행했다. 이 검토 과정에서 `quiz4/` 내의
파일은 수정하지 않았다.

## 과제 요구사항 (docs/intro.md)

`test.fasta`와 `reference.fasta`를 사용하여 다음을 수행한다.

- (a) R 또는 Python에서 test read를 reference read에 정렬
- (b) 두 read 사이의 mutation 개수 계산
- (c) 정렬된 read를 `al-test.fasta`와 `al-reference.fasta`로 저장
- (d) 정렬된 두 FASTA 사이의 모든 mutation, deletion, insertion을
  출력하고 각 범주에 해당하는 base 수를 보고하는
  `count-genetic.alterations.R` 또는 `.py` 스크립트 작성

문제에서는 특정 alignment algorithm, scoring scheme 또는 indel 방향의
정의를 지정하지 않았으므로, 이러한 선택은 분석자에게 맡겨져 있다.

## 디스크에서 확인한 파일

```text
quiz4/
├── README.md
├── code/align_sequences.py
├── code/count-genetic.alterations.py
├── code/run_quiz4.sh
├── input/test.fasta, input/reference.fasta   (각각 808 bp)
├── logs/quiz4_alignment.log
├── logs/quiz4_count_alterations.log
└── output/
    ├── al-test.fasta, al-reference.fasta      (각각 810 bp, gap 포함)
    ├── genetic_alterations.txt                (각 alteration 표)
    └── genetic_alterations_summary.txt        (mutation 2 / deletion 2 / insertion 2 / 총 6)
```

구현 내용은 다음과 같다. `align_sequences.py`는 직접 구현한 global
Needleman-Wunsch algorithm을 사용한다. 점수는 match=+2, mismatch=-1,
gap=-2이며, traceback에서 동점이 발생하면 diagonal을 우선한다. 그 결과를
`al-reference.fasta`와 `al-test.fasta`로 저장한다.
`count-genetic.alterations.py`는 정렬된 두 sequence를 column별로 비교하여
일치하지 않는 각 column을 다음과 같이 분류한다.

- mutation: 두 base가 모두 존재하지만 서로 다름
- deletion: reference에는 base가 있지만 test에는 gap이 있음
- insertion: reference에는 gap이 있지만 test에는 base가 있음

Insertion과 deletion은 README에 기록된 것처럼 reference를 기준으로 정의한다.

## 수행한 독립 검증

1. **Checksum** - 두 입력 FASTA의 SHA-256을 다시 계산했으며 README에 기록된
   digest와 정확히 일치했다.
2. **독립적으로 작성한 Needleman-Wunsch 구현으로 처음부터 정렬 재실행** -
   저장소의 코드를 참고하지 않고 같은 scoring scheme을 사용해 별도의
   Needleman-Wunsch 정렬을 구현했다. 그 결과 생성된
   `al-reference.fasta`와 `al-test.fasta`는 저장소의 출력 파일과
   byte 단위로 동일했다. 두 sequence의 정렬 길이는 각각 810 bp였고
   alignment score는 `logs/quiz4_alignment.log`와 동일한 1598이었다.
3. **Biopython `Align.PairwiseAligner`를 이용한 교차검증** - global mode에서
   동일한 match/mismatch/gap score를 사용했다. Biopython에서도 동일한
   최적 score 1598이 산출되었고, reference sequence의 gapped alignment도
   저장소의 결과와 동일했다. Test sequence에서는 Biopython의 기본
   traceback이 2-bp deletion 하나를 서로 다른 위치에 배치한 동일 점수의
   최적 alignment를 선택했다. 이 deletion은 reference의 연속된 여섯 개 T
   구간(`...CAACTTTTTT...`)에 존재한다. 이러한 homopolymer 구간에서는
   2-base gap을 여러 위치에 놓아도 동일한 alignment score를 얻을 수 있다.
   이는 error가 아니라 alignment algorithm의 tie-breaking 차이다. 두
   alignment 모두 mutation 2개, deletion base 2개, insertion base 2개로
   count는 동일하다. 다만 deletion의 보고 위치는 저장소의 traceback에서는
   722-723이고 Biopython에서는 726-727로 4 bp 이동한다. 별도의 비반복
   구간에 있는 2-bp insertion은 두 도구가 동일한 위치에 배치했다.
4. **Mutation/deletion/insertion 분류기를 처음부터 별도로 구현** - 저장소의
   `al-reference.fasta`와 `al-test.fasta`에 별도 분류기를 적용했다.
   그 결과 alignment position 115와 405의 mutation 2개, 722-723의 deletion
   base 2개, 751-752의 insertion base 2개로 구성된 동일한 6행의 alteration
   표를 얻었다. Summary도 mutation=2, deletion=2, insertion=2,
   total=6으로 `genetic_alterations.txt`,
   `genetic_alterations_summary.txt`, README의 표와 정확히 일치했다.
5. **정렬 길이 일관성** - 두 정렬된 FASTA의 길이가 모두 810 bp로 동일함을
   확인했다. 이는 column별 분류기가 유효하기 위한 필수 조건이다.
6. **Log 파일** - `quiz4_alignment.log`와
   `quiz4_count_alterations.log` 모두 error 없이 한 번에 실행되었으며,
   출력된 수치가 결과 파일과 정확히 일치한다.

## 발견된 문제

없음. 동일한 scoring parameter를 사용한 별도의 직접 구현과 제3자 도구인
Biopython 모두에서 alignment, 정렬된 FASTA 출력, mutation/deletion/insertion
count가 재현되었다.

다음 사항은 결함이 아니라 기록해야 할 caveat이다. 이 sequence pair에서
생성되는 정확한 alignment는 완전히 유일하지 않다. Reference의
homopolymer T 구간(`CAACTTTTTT`)과 test의 `CAACTTTT` 사이에 2-bp
deletion이 존재하므로, 동일한 Needleman-Wunsch score를 갖는 gap 위치가
둘 이상 가능하다. 이는 현재 구현에만 발생하는 문제가 아니라 입력
sequence와 scoring scheme의 특성이다. Tie-breaking 순서에 따라 한
deletion의 보고 위치가 몇 bp 이동할 수 있지만, mutation 2개, deletion
base 2개, insertion base 2개라는 count는 변하지 않는다. 다른 위치의
insertion은 모호하지 않으며 별도 구현과 Biopython에서 모두 같은 위치에
배치되었다.

## 결론

퀴즈 4는 완전하며 결과가 정확하다. Global Needleman-Wunsch alignment,
`al-test.fasta`와 `al-reference.fasta` 출력, 그리고
`count-genetic.alterations.py`의 분류를 처음부터 독립적으로 다시
검증했다. 직접 작성한 별도 Python 구현과 Biopython 교차검증 모두 보고된
결과를 뒷받침한다. 808 bp의 test 및 reference read는 810 bp로 정렬되며,
두 sequence 사이에는 **mutation base 2개, deletion base 2개, insertion
base 2개로 총 6개의 altered base**가 존재한다. 이 검토 과정에서 파일은
수정하지 않았다.
