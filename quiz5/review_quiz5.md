# Quiz 5 Final Review

Review date: 2026-07-16

## Result

- The official model, 32 TFRecords, and hg38 reference were validated.
- All 12 code cells in the official `explore_model.ipynb` executed without
  error.
- `target-HFF` is official Akita TFRecord target 0 (`HFF`), not a surrogate.
- Prediction and target come from the same sequence and are plotted on the same
  2,048-bp grid.
- Four requested PNG files were regenerated and visually inspected.
- Matrices are symmetric and have matching prediction-target dimensions:
  448 x 448 for chr16 and 256 x 256 for chr11.
- `run_akita_quiz5.py` passes syntax checking and completes successfully.

## Coordinate limitations

- Neither request exactly matches a predefined Akita window.
- The chr16 request is longer than Akita's 917,504-bp output span, so its plotted
  region is `chr16:75020288-75937792`.
- The chr11 request is aligned to the nearest native grid boundaries, producing
  `chr11:33753088-34277376`, a 614-bp shift.
- The chr11 window belongs to the train split and should not be presented as an
  independent performance evaluation.

These limitations are visible in the PNG titles and recorded in
`output/window_coords.json`.
