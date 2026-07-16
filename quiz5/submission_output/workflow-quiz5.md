# Quiz 5 Workflow

## Original question

>Please install basenji : https://github.com/calico/basenji and run get_model.sh and get_data.sh from https://github.com/calico/basenji/tree/master/manuscripts/akita to download dataset and models. Then, test running Akita by typing these command lines: https://github.com/calico/basenji/blob/master/manuscripts/akita/explore_model.ipynb 

>After testing, create pred-HFF and target-HFF images (png format) for chr16:74950000-76000000 and chr11:33752474-34276762 regions I hope that you can provide me with the codes and output files after completing the run. 

## 1. Working directory and environment

```bash
cd /Users/pete/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz5

conda env create --prefix "${PWD}/quiz5-env" --file environment.yml
conda activate "${PWD}/quiz5-env"

python --version
# Python 3.10.20

python -c "import tensorflow as tf; print(tf.__version__)"
# 2.19.1

python -c "import cooler, cooltools; print(cooler.__version__, cooltools.__version__)"
# 0.10.4 0.7.1
```

The environment was created locally under `quiz5/quiz5-env`. Large Akita data
files were stored on the external drive and linked into the official data
directory.

## 2. Basenji source checkout and Keras 3 compatibility modification

The Basenji repository was cloned and checked out at a fixed commit. Only
`seqnn.py` was modified for Keras 3 compatibility and is included with the
submission.

```bash
export QUIZ5_DIR="${PWD}"
export AKITA_DIR="${QUIZ5_DIR}/software/basenji/manuscripts/akita"

# Clone Basenji and check out the pinned version.
git clone https://github.com/calico/basenji.git software/basenji
git -C software/basenji checkout 06ce5d387e20b47184d05433b3983163c5f923cd

# Confirm the pinned Basenji version.
git -C software/basenji rev-parse HEAD
# 06ce5d387e20b47184d05433b3983163c5f923cd

# Replace only seqnn.py with the submitted Keras 3-compatible version.
cp code/seqnn.py software/basenji/basenji/seqnn.py

# Add the patched Basenji source checkout to Python's module search path.
export PYTHONPATH="${QUIZ5_DIR}/software/basenji"

# Verify the modules required by the official Akita notebook.
python -c "from basenji import dataset, dna_io, seqnn; print(seqnn.__file__)"
# .../quiz5/software/basenji/basenji/seqnn.py
```

The pinned Basenji source predates Keras 3. The submitted `code/seqnn.py`
contains one compatibility fallback: the removed `layer.input_shape` and
`layer.output_shape` attributes are replaced by `layer.input.shape` and
`layer.output.shape` when necessary. The model architecture and weights are
unchanged. All other Basenji modules come directly from the pinned source.

## 3. Official model and data

```bash
# download scripts for Akita model and data

cd "${AKITA_DIR}"
bash get_model.sh
bash get_data.sh

# check model
test -s "${AKITA_DIR}/model_best.h5"
shasum -a 256 "${AKITA_DIR}/model_best.h5"
# 673966e1f27c3fcd4cb27746dc07c05e135f07938e3672d6ab2dc4a29ac78b75

# check data
find -L "${AKITA_DIR}/data/tfrecords" -type f -name '*.tfr' | wc -l
# 32

find -L "${AKITA_DIR}/data/tfrecords" -type f -name '*.tfr' -size 0 | wc -l
# 0

test -s "${AKITA_DIR}/data/hg38.ml.fa"

```

## 4. Official notebook test

The official `explore_model.ipynb` was executed from the Akita directory using
the pinned Basenji source with the submitted Keras 3-compatible `seqnn.py`.

```bash
cd "${AKITA_DIR}"
export PYTHONPATH="${QUIZ5_DIR}/software/basenji"

jupyter nbconvert \
  --to notebook \
  --execute explore_model.ipynb \
  --ExecutePreprocessor.timeout=-1 \
  --output explore_model.executed.ipynb \
  --output-dir "${QUIZ5_DIR}/output" \
  2>&1 | tee "${QUIZ5_DIR}/logs/explore_model.log"
```

Validation: all 12 code cells executed and the notebook contains no error
output. TensorFlow's `OUT_OF_RANGE: End of sequence` message is produced when a
finite TFRecord dataset is exhausted and is not a failed run.

## 5. Coordinate strategy

Akita accepts a 1,048,576-bp input and returns a 448 by 448 matrix for the
central 917,504 bp at 2,048-bp resolution. Official HFF targets are available
only for the predefined windows in `data/sequences.bed`.

For each request, `run_akita_quiz5.py`:

1. finds official windows that overlap the request;
2. selects the window with the greatest overlap, then the closest center;
3. reads its sequence and target index 0 (`HFF`) from the official TFRecord;
4. predicts HFF contacts for the same sequence;
5. reconstructs prediction and target with the official notebook method; and
6. crops both matrices to the nearest boundaries on the native 2,048-bp grid.

| Requested interval | Selected model window | Split[index] | Plotted region | Shape |
|---|---|---|---|---:|
| `chr16:74950000-76000000` | `chr16:74954752-76003328` | `test[251]` | `chr16:75020288-75937792` | 448 x 448 |
| `chr11:33752474-34276762` | `chr11:33447936-34496512` | `train[1746]` | `chr11:33753088-34277376` | 256 x 256 |

The chr16 request is 1,050,000 bp, which is longer than one Akita output span,
so one prediction-target pair cannot cover its outer 70,288 bp on the left and
62,208 bp on the right. The chr11 request is exactly 256 bins long, but its
boundaries are offset from the native grid; the plotted interval is shifted by
614 bp. Requested and plotted coordinates are printed in every PNG and documented
in the table above.

The official TFRecord HFF target was used directly. This preserves the released
target preprocessing and keeps prediction and target on the same grid. No
surrogate contact matrix is used.

## 6. Generate the requested images

```bash
cd "${QUIZ5_DIR}"
export PYTHONPATH="${QUIZ5_DIR}/software/basenji"

python code/run_akita_quiz5.py 2>&1 | tee logs/run_akita_quiz5.log
```

Run results:

```text
Processing requested region chr16:74950000-76000000
chr16_74950000_76000000: selected test[251], model window chr16:74954752-76003328, plotted chr16:75020288-75937792, matrix (448, 448)
Processing requested region chr11:33752474-34276762
chr11_33752474_34276762: selected train[1746], model window chr11:33447936-34496512, plotted chr11:33753088-34277376, matrix (256, 256)
```

The chr11 target is from the training split. It is a requested visualization,
not an independent model-performance estimate.

## 7. Output validation

```bash
python -m py_compile code/run_akita_quiz5.py

test -s output/pred-HFF_chr16_74950000_76000000.png; echo $?
test -s output/target-HFF_chr16_74950000_76000000.png; echo $?
test -s output/pred-HFF_chr11_33752474_34276762.png; echo $?
test -s output/target-HFF_chr11_33752474_34276762.png; echo $?
```

The final script passed syntax validation, and all four requested PNG files were
generated successfully and were nonempty.

## 8. Primary files to submit

```text
quiz5/code/run_akita_quiz5.py
quiz5/code/seqnn.py               # Keras 3 compatibility modification
quiz5/environment.yml
quiz5/workflow-quiz5.md
quiz5/output/explore_model.executed.ipynb
quiz5/output/pred-HFF_chr16_74950000_76000000.png
quiz5/output/target-HFF_chr16_74950000_76000000.png
quiz5/output/pred-HFF_chr11_33752474_34276762.png
quiz5/output/target-HFF_chr11_33752474_34276762.png
```
