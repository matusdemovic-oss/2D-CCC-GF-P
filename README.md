# 2D Complete Complementary Codes over GF(p)

This repository provides 2D complete complementary code (CCC) datasets over finite fields GF(3), together with a small Python reader. The stored codes can be reconstructed, displayed, independently checked for their aperiodic autocorrelation (AC) and cross-correlation (CC) properties, and exported as readable text or NumPy arrays.

## Dataset layout

```text
read_codes.py
README.md
datasets/
  EXPERIMENT_NAME/
    metadata.json
    pool/
      pool_000000.npz
      ...
    M2/
      codes_000000.npz
      ...
    M3/
      codes_000000.npz
      ...
    M4/
      ...
```

Each `EXPERIMENT_NAME` is a self-contained dataset. `metadata.json` records the field, matrix dimensions, code counts, and chunk filenames. Files under `pool/` store the matrices, while files under `M2/`, `M3/`, etc. store the **indices** of matrices used by each CCC; no separate matrix copies are saved for every code. Not every dataset necessarily contains every M value.

- Pool array (`matrices`): `(pool_size, L, L)`.
- Code array (`codes`): `(number_of_codes_in_chunk, M, N)`.
- Reconstructed CCC: `(M, N, L, L)`.

`M` is the number of complementary sets, `N` is the number of matrices per set, and `L` is the matrix side length. Code numbers shown by the reader start at **1**; matrix pool IDs start at **0**.

## Usage

Requires Python 3.10+ and NumPy (`pip install numpy`). Replace `EXPERIMENT_NAME` with a folder present in `datasets/`.

```bash
# Available parameters and code counts
python read_codes.py datasets/EXPERIMENT_NAME --info

# Display code 1 from the M=3 dataset
python read_codes.py datasets/EXPERIMENT_NAME --m 3 --index 1

# Check AC and CC for selected codes
python read_codes.py datasets/EXPERIMENT_NAME --m 3 --index 1 10 25 --verify

# Save selected codes, with matrices, pool IDs, AC peaks and verification results
python read_codes.py datasets/EXPERIMENT_NAME --m 3 --index 1 10 25 --verify --txt selected_codes.txt

# Save one reconstructed code in machine-readable format
python read_codes.py datasets/EXPERIMENT_NAME --m 3 --index 1 --npy selected_code.npy
```

Verification checks **summed aperiodic 2D AC and CC modulo p**, including a common, nonzero autocorrelation peak at zero shift. The reader verifies only the selected codes; verification is not performed unless `--verify` is given. A failed verification returns a nonzero exit code. The text output includes the exact matrices and their original pool IDs; the `.npy` output contains the reconstructed numerical array.

## Citation

If you use these datasets, please cite the associated paper:

> **[Authors]. [Paper title]. [Journal or conference], [Year]. [DOI or URL].**

## Acknowledgements

The Python utilities provided in this repository were developed with the assistance of OpenAI's ChatGPT. The repository maintainer is responsible for the code, its validation, and the published datasets.
