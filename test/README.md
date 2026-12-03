# Test of the quantification on three libraries of known status

Internal to the original project: the samplesheet (`samples_test.tsv`, GenOuest paths), the
CheckV-filtered panel made from these libraries (`panel/`, md5 `7e6c68189205e945e7f66cd644caf97a`;
the 43 kb *Pseudomonas* phage contaminant is excluded) and the expected counts. Not in the public
repository.

## Run

Before the full set, run mapping and counting on C-O-2, C-W-72-H-1 and E-B-2 (almost non-infected,
moderately and highly infected) with the test panel (`test/panel/`):

```bash
conda activate virome_quant
j=$(sbatch --parsable -p <partition> --array=1-3 map.sbatch test/samples_test.tsv test/panel out_test)
sbatch -p <partition> --dependency=afterok:$j count.sbatch test/samples_test.tsv test/panel out_test
```

`samples_test.tsv` gives the GenOuest paths of the three libraries; correct them if they have
moved. `out_test/results/viral_rpm.tsv` must have these three columns and values (counts from
Genotoul with the same tool versions; a difference in the last digits means another tool version):

| Library | *R. padi* iflavirus 1-BJ (94 % aa) [RPAE_M_C-O-2_k141_196] | *R. padi* virus (100 % aa) [RPAE_M_E-B-2_k141_43] | *Riboviria* sp. (97 % aa, MQ) [RPAE_S_E-B-2_4] |
|---|---|---|---|
| C-O-2 | 934.708 | 0.000 | 33.872 |
| C-W-72-H-1 | 0.000 | 940.320 | 7.995 |
| E-B-2 | 0.000 | 931480.823 | 26.478 |

C-O-2 has 10 RhPV reads covering 11.0 % of the genome, below the 75 % rule, so it counts 0
(`reads_id90` = 10, `covered_fraction` = 0.1104 in `viral_long.tsv`). In E-B-2, RhPV accounts for
93.1 % of post-fastp reads, so `rpm_nonviral` in `viral_long.tsv` gives 13,599,709.7 for RhPV and
386.6 for the permutotetra-like virus (`RPAE_S_E-B-2_4`). If these values come out, run the full set.
