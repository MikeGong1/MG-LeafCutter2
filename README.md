# MGLeafCutter2

Splice junction quantification and functional classification based on LeafCutter2 2.0.1. Reduces reference lookups and matrix memory use.

This repository builds on [leafcutter2/leafcutter2](https://github.com/leafcutter2/leafcutter2). See the [baseline documentation](https://github.com/MikeGong1/MGLeafCutter2/blob/7dedb0a62247e97f01558533d65ce60d0aeb7f86/README.md) and the [MG source revision](https://github.com/MikeGong1/MGLeafCutter2/tree/aadf6324542e418504ce88f76bcc65042066a216) for the two code snapshots.

## What changed

- [src/leafcutter2/_junctions.py](src/leafcutter2/_junctions.py) — Stores nonzero counts on temporary storage and transposes wide matrices in strips ending at cluster boundaries. Repeated coordinates are handled after pooling libraries.
- [src/leafcutter2/_coding.py](src/leafcutter2/_coding.py) — Bounds sequence fetches, reuses coding context and sends incomplete or ambiguous codons through the original translation machinery.
- [src/leafcutter2/pipeline.py](src/leafcutter2/pipeline.py) — Uses gzip level 1 by default. Set --gzip-level 9 to match the original compression level. Allocate temporary disk space for the count transpose.

## Performance and memory

Four complete single-core CLI runs per input format on Xeon Gold 6330 with Python 3.12, 48 regional inputs and upstream 7dedb0a. The original writes gzip level 9. The candidate used zlib-ng to read compressed inputs. To enable that path, install the gzip-input extra and set LEAFCUTTER2_ZLIB_NG=1. A first-run wait in the original plain-input case was retained. The first two comparisons hold the output compression level constant.

These measurements come from development builds. Unless specified otherwise, elapsed time and peak RSS are medians across runs. A fresh build can differ with the compiler, linked libraries and input. Times are wall-clock seconds. Speedup is baseline time divided by MG time. Peak RSS is in MiB. Negative RSS changes indicate savings.

| Workload | Baseline (s) | MG (s) | Speedup | Baseline RSS | MG RSS | RSS change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Plain input, level 9 | 3.2051 | 0.5687 | 5.64× | 224.14 | 20.38 | -90.9% |
| Gzip input, level 9 | 3.1885 | 0.5933 | 5.37× | 224.17 | 21.01 | -90.6% |
| Plain input, level 1 | 3.2051 | 0.3876 | 8.27× | 224.14 | 20.80 | -90.7% |
| Gzip input, level 1 | 3.1885 | 0.4099 | 7.78× | 224.17 | 20.96 | -90.6% |

## Result agreement and limits

All eight output files matched after decompression in every run. At level 9 the compressed bytes matched after excluding the gzip timestamp. Level 1 changes file sizes and compressed bytes. Classification keeps the order of path traversal and the handling of failed paths.

## Quick start

Run these commands in an environment with the [upstream prerequisites](https://github.com/MikeGong1/MGLeafCutter2/blob/7dedb0a62247e97f01558533d65ce60d0aeb7f86/README.md). Replace example paths with your own.

```bash
git clone --branch mg-optimized https://github.com/MikeGong1/MGLeafCutter2.git
cd MGLeafCutter2
python -m pip install .
leafcutter2 --help
```

[Build and usage notes](MG.md) · [Source changes](https://github.com/MikeGong1/MGLeafCutter2/compare/7dedb0a62247e97f01558533d65ce60d0aeb7f86...aadf6324542e418504ce88f76bcc65042066a216)

## License

The upstream package declares MIT in [pyproject.toml](pyproject.toml). MITNC applies only to separately licensable original MG contributions, including the new documentation and benchmark commentary. Upstream materials, third-party components, and rights already granted remain governed by their existing terms. See [MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) for the exclusion and its scope.

## Citation

Please cite the original method and identify the software revision used in your analysis. For this MG source snapshot, cite [MikeGong1, MGLeafCutter2 (2026), aadf6324542e](https://github.com/MikeGong1/MGLeafCutter2/tree/aadf6324542e418504ce88f76bcc65042066a216). [CITATION.cff](CITATION.cff) contains the software citation.

- [Genetic and functional analysis of unproductive splicing using LeafCutter2. Nature Genetics, 2026](https://doi.org/10.1038/s41588-026-02874-7)
