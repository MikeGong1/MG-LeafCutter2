# MG-LeafCutter2

Single-core comparison with LeafCutter2 7dedb0a on 48 regional inputs. Upstream writes gzip level 9.

| Workload | Speedup | Peak RSS vs. baseline |
| --- | ---: | ---: |
| Plain input, level 9 | 5.64× | 90.9% lower |
| Gzip input, level 9 | 5.37× | 90.6% lower |
| Plain input, level 1 | 8.27× | 90.7% lower |
| Gzip input, level 1 | 7.78× | 90.6% lower |

All eight decoded files matched. Compression level and gzip timestamps can change the compressed bytes.

## Quick start

Download the Linux x86-64 archive and its SHA-256 file from [v1.0.0](https://github.com/MikeGong1/MG-LeafCutter2/releases/tag/v1.0.0). Run these commands in the download directory, replacing the example inputs with your own.

```bash
sha256sum -c MG-LeafCutter2-v1.0.0-linux-x86_64.tar.gz.sha256
tar -xzf MG-LeafCutter2-v1.0.0-linux-x86_64.tar.gz
export PATH="$PWD/MG-LeafCutter2-v1.0.0-linux-x86_64/bin:$PATH"
leafcutter2 -j junctions.txt -A genes.gtf -G genome.fa -r results
```

Provide a junction-file list, GTF annotations and the matching genome FASTA. [Upstream documentation](https://github.com/leafcutter2/leafcutter2).

## Citation and license

Cite [MikeGong1, MG-LeafCutter2 v1.0.0](https://github.com/MikeGong1/MG-LeafCutter2/releases/tag/v1.0.0) and the original research listed in [CITATION.cff](CITATION.cff).

[MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) covers separately licensable original MG contributions. Upstream and third-party licenses remain in effect.
