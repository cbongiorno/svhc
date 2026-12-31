# SVHC performance on the reference machine

Each row compares the median of three complete calls to `Find_ValidatedCluster`. The two versions receive the same input and the same sequence of bootstrap draws. The timer includes tree construction, validation and FDR. Imports and file reads are outside the timed section. See the [raw timings in seconds](measurements.jsonl).

| Case | Objects | Draws | Workers | 0.42 | Optimized | Speedup | Groups including root |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pearson | 100 | 1000 | 1 | 1.107 s | 77.15 ms | 14.3× | 8 |
| Pearson | 100 | 1000 | 16 | 1.938 s | 18.15 ms | 106.8× | 8 |
| Spearman | 100 | 1000 | 1 | 12.485 s | 94.61 ms | 132.0× | 8 |
| Pearson, complete | 100 | 1000 | 1 | 0.880 s | 368.86 ms | 2.4× | 29 |
| Analytical | 100 | 0 | 1 | 20.553 s | 5.60 ms | 3,667.2× | 8 |
| Pearson, simulated | 1000 | 100 | 1 | 3.170 s | 98.22 ms | 32.3× | 31 |
| Pearson, simulated | 1000 | 100 | 16 | 2.523 s | 55.82 ms | 45.2× | 31 |
| Pearson, 5% missing | 100 | 100 | 1 | 0.978 s | 123.21 ms | 7.9× | 2 |
| Pearson, NumPy only | 100 | 1000 | 1 | 1.066 s | 255.45 ms | 4.2× | 8 |

All nine dendrograms matched version 0.42. All bootstrap p-values and ordered lists of validated clusters matched exactly. The largest absolute difference for analytical p-values was 6.66e-15 on the example. Nearly identical series can be more sensitive to roundoff when the contrast variance approaches zero.

### Analytical selection changed

The reference returned 16 groups with `Nt=0`. After ranking the same p-values before FDR, SVHC returned 8 groups, including the root. The comparison independently checks this result by passing the ranked 0.42 p-values to the original 0.42 threshold function. On these data the corrected groups match the bootstrap and all eight groups in the factor model. Analytical and bootstrap results need not coincide on other inputs.

A separate run on 1,000 objects with 100 draws and 16 workers measured 261.0 MiB vs 19.1 MiB of peak traced allocations. This is the peak reported by Python's `tracemalloc` during the call. It excludes the preloaded input and can omit allocations made outside Python's memory tracking. See the [separate memory run](memory.jsonl).

## Method

The reference is the PyPI 0.42 source archive with SHA-256 `76698d4e61d26cf11b67d69e864205a05676264649f985d5f3e3348ca2e8dd79`. GitHub master was at 0.29. The baseline commit `0e54b64` restores the released Python 3 source. The benchmarks used the development build `0.43.dev0` of SVHC 0.43.

Hardware and software were an Intel Core i7-11850H (8 physical cores, 16 logical CPUs), Linux x86-64, Python 3.11.11, NumPy 1.26.4, SciPy 1.16.3, pandas 2.3.3, fastcluster 1.3.0 and Cython 3.1.2. Timings depend on the machine, its load, and the BLAS configuration. Worker counts are the same in both columns. The 0.42 default with 16 workers was slower than a single worker.

Each series has 500 observations. The first five and last rows use the existing 100-series benchmark TSV with SHA-256 `bd775b646fe06b3da2cb672182315b97ddf3148dbd8db44a048bccb6e62b623c`. The file was read with pandas and transposed. It is not distributed with the package. Other rows use independent standard normal samples from `RandomState(9)`. The missing-data row uses a 5% independent mask from that same generator. Each run resets NumPy's seed to 42. The `native` field indicates extension availability. Only the ordinary, complete-data average-linkage bootstrap calls that extension.

## Repeat the comparison

Run from the checkout with the native extension built, the 0.42 dependencies including joblib installed and the shell variable `DATA` pointing to the example TSV. An unpacked PyPI release can replace the archived commit. The simulated cases work without the TSV.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
reference=$(mktemp -d)
git archive 0e54b64 svhc | tar -x -C "$reference"
compare_svhc() {
    python -m benchmarks.compare --reference "$reference" "$@"
}
compare_svhc --data "$DATA" --ncpu 1
compare_svhc --data "$DATA" --ncpu 16
compare_svhc --data "$DATA" --ncpu 1 --metric spearman
compare_svhc --data "$DATA" --ncpu 1 --method complete
compare_svhc --data "$DATA" --nt 0 --ncpu 1
compare_svhc --objects 1000 --nt 100 --ncpu 1
compare_svhc --objects 1000 --nt 100 --ncpu 16
compare_svhc --objects 100 --nt 100 --missing .05 --ncpu 1
compare_svhc --data "$DATA" --ncpu 1 --numpy
compare_svhc --objects 1000 --nt 100 --ncpu 16 --memory --repeat 1
```
