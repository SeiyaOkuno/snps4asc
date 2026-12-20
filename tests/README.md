# Test data

A small synthetic VCF and the alignments snps4asc should produce from it.
The data contain no real samples or locations.

## Files

| File | Content |
|---|---|
| `data/test.vcf` | Synthetic VCF, 4 samples, 18 records covering the cases below |
| `data/test.vcf.gz` | The same file, gzip-compressed |
| `data/dup_names.vcf` | Same records with a duplicated sample name (must fail) |
| `data/bad_columns.vcf` | A record with too few sample columns (must fail) |
| `expected/<name>.phy` | Expected alignment for each option set below |
| `expected/<name>_sites.tsv` | Expected site list (`--keep-sites`) for each option set |

The expected files were written by hand from the VCF specification and the
rules in the main README, not by running snps4asc.

## How to check

From the repository root:

```bash
mkdir -p check
python3 snps4asc.py -i tests/data/test.vcf -o check/default.phy \
    --keep-sites check/default_sites.tsv
diff check/default.phy tests/expected/default.phy
diff check/default_sites.tsv tests/expected/default_sites.tsv
```

No output from `diff` means the result matches. Repeat with the options for
each option set:

| Name | Options |
|---|---|
| `default` | (none) |
| `het_missing` | `--het missing` |
| `only_pass_min3` | `--only-pass --min-samples 3` |
| `keep_invariant` | `--no-drop-invariant` |

`data/test.vcf.gz` must give the same result as `data/test.vcf`.

The two inputs below must stop with an error and write no alignment:

| Input | Expected message |
|---|---|
| `data/dup_names.vcf` | `ERROR: duplicate sample names: S1` |
| `data/bad_columns.vcf` | `ERROR: line 11: expected 13 columns, found 11` |

## Records in `data/test.vcf`

The ID column names the case. Genotypes are for S1, S2, S3, S4.

| Site | ID | Genotypes | Default (`--het iupac`) | `--het missing` |
|---|---|---|---|---|
| chr1:101 | hom_and_het | 0/0 1/1 0/1 ./. | kept: `A G R N` | kept: `A G N N` |
| chr1:102 | var_only_in_hets | 0/0 0/1 0/1 0/0 | dropped (C fits all) | dropped |
| chr1:103 | indel | REF AT | skipped, not a SNP | skipped |
| chr1:104 | multiallelic | 0/0 2/2 1\|1 0/2 | kept: `G T A K` | kept: `G T A N` |
| chr1:105 | lowqual | FILTER LowQual | kept; removed by `--only-pass` | same |
| chr1:106 | star_allele | ALT `*` | dropped (`*` is N) | dropped |
| chr1:107 | haploid_symbolic | 0 1 2 0/. with ALT `<*>` | kept: `A G N N` | kept |
| chr1:108 | no_GT | FORMAT without GT | skipped | skipped |
| chr1:109 | tetraploid_bad_index | 0/0/0/0 1/1/1/1 0/0/0/1 5/5/5/5 | kept: `A G R N` (warning) | kept: `A G N N` |
| chr2:201 | AAR_invariant | 0/0 0/0 0/1 ./. | dropped (A fits all) | dropped |
| chr2:202 | MR_invariant | 0/1 0/2 ./. ./. | dropped (A fits all) | dropped |
| chr2:203 | AGR_variable | 0/0 1/1 0/1 ./. | kept: `A G R N` | kept: `A G N N` |
| chr2:204 | RY_hets_only | 0/1 2/3 ./. ./. | kept: `R Y N N` | dropped (all N) |
| chr2:205 | AAY | 0/0 0/0 1/2 ./. | kept: `A A Y N` | dropped |
| chr2:206 | star_het | 0/\* 0/1 1/1 0\|0 | kept: `N R G A` (warning) | kept: `N N G A` |
| chr2:207 | het_with_star | 0/2 1/1 0/0 0/1, ALT2 `*` | kept: `N G A R` | kept: `N G A N` |
| chr2:208 | two_samples_only | 0/0 1/1 ./. ./. | kept; removed by `--min-samples 3` | same |
| chr2:209 | all_missing | ./. ./. ./. .\|. | skipped (no data) | skipped |

With `--no-drop-invariant`, the records marked "dropped" above are kept as
well (chr1:102 `C Y Y C`, chr1:106 `A N A A`, chr2:201 `A A R N`, chr2:202
`M R N N`).

If you change the behaviour of the script on purpose, update the expected
files and this table by reasoning from the rules, not by copying the new
output.
