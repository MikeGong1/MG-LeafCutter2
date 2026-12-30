# MGLeafCutter2

Single-core comparison with LeafCutter2 7dedb0a on 48 regional inputs. Upstream writes gzip level 9.

| Workload | Speedup | Peak RSS vs. baseline |
| --- | ---: | ---: |
| Plain input, level 9 | 5.64× | 90.9% lower |
| Gzip input, level 9 | 5.37× | 90.6% lower |
| Plain input, level 1 | 8.27× | 90.7% lower |
| Gzip input, level 1 | 7.78× | 90.6% lower |

All eight decoded files matched. Compression level and gzip timestamps can change the compressed bytes.
