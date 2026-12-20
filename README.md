# snps4asc

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25445357.svg)](https://doi.org/10.5281/zenodo.25445357)

Convert a SNP VCF into a relaxed PHYLIP alignment that can go straight into
maximum-likelihood tree inference with **ascertainment bias correction**
(RAxML-NG `+ASC_LEWIS` / `+ASC_FELS` / `+ASC_STAM`, IQ-TREE `+ASC`).

Programs that apply an ascertainment bias correction stop with an error when
the alignment contains invariant sites, and they define "invariant" more
broadly than most people expect: a column that varies only through IUPAC
ambiguity codes, gaps or missing data still counts as invariant (for example
`A A R`, or `M R`). This script removes every such column, using the same rule
as RAxML-NG, so the output passes the RAxML-NG and IQ-TREE checks without
further processing.

Heterozygous genotypes are written as IUPAC ambiguity codes by default
(`--het iupac`), or as `N` with `--het missing`.

- Single file, Python standard library only
- Plain or gzip/bgzip-compressed VCF input
- Any ploidy
- Writes the list of sites used, for reporting and reproducibility

## Requirements

Python 3.9 or later. No third-party packages.

## Usage

```bash
# heterozygotes as IUPAC codes (default)
python3 snps4asc.py -i input.vcf.gz -o snps.phy --keep-sites snps_sites.tsv

# heterozygotes as N
python3 snps4asc.py -i input.vcf.gz -o snps_hetN.phy --het missing
```

Then, for example:

```bash
raxml-ng --parse --msa snps.phy --model GTR+G+ASC_LEWIS --prefix check
raxml-ng --all   --msa snps.phy --model GTR+G+ASC_LEWIS \
         --bs-trees 200 --seed 12345 --threads auto --prefix ml_asc
```

### Options

| Option | Default | Description |
|---|---|---|
| `-h`, `--help` | | Show the help message and exit |
| `-i`, `--vcf` | required | Input VCF (`.vcf`, `.vcf.gz`, `.vcf.bgz`, or `-` for stdin) |
| `-o`, `--out` | required | Output alignment (relaxed sequential PHYLIP) |
| `--het {missing,iupac}` | `iupac` | Write heterozygous genotypes as IUPAC ambiguity codes (`iupac`) or as `N` (`missing`) |
| `--keep-sites TSV` | off | Write `CHROM<TAB>POS` for every site in the alignment, in alignment order, no header |
| `--only-pass` | off | Keep only records whose FILTER is `PASS` or `.` |
| `--min-samples INT` | 1 | Minimum number of samples that must not be `N` at a site. With `--het missing`, heterozygotes count as `N`; with `--het iupac` they count as data |
| `--drop-invariant` / `--no-drop-invariant` | on | Drop sites that RAxML-NG would treat as invariant. Turn off only if you do **not** use `+ASC` |
| `-v`, `--version` | | Print the version and exit |

A summary of how many records were read, skipped (and why) and written, and
how many heterozygous genotypes were written, is printed to standard error.

## How genotypes are coded

| Genotype | `--het iupac` (default) | `--het missing` |
|---|---|---|
| Homozygous, any ploidy (`0/0`, `1\|1`, `2/2`, `1`, `0/0/0/0`) | The base of that allele | The base of that allele |
| Heterozygous (`0/1`, `1\|2`, `0/0/0/1`) | IUPAC code of the alleles present (A/G → `R`, C/T → `Y`, A/C/G → `V`, ...) | `N` |
| Missing or partly missing (`./.`, `0/.`, `.`) | `N` | `N` |
| Any allele that is not A/C/G/T (`*`, `<*>`, `<NON_REF>`, `N`) | `N` | `N` |
| Allele index not present in the record | `N` (reported as a warning) | `N` (reported as a warning) |

### Which mode to use

- **`--het iupac`** (default) keeps heterozygous genotypes. Note that in DNA
  models (`GTR`, `HKY`, ...) RAxML-NG and IQ-TREE read an ambiguity code as
  *uncertainty* about a single base ("A or G"), not as a heterozygous state.
  More sites are kept than with `--het missing` (for example `A A Y` or
  `R Y`), but sites such as `A A R` are still dropped because a single base
  (A) fits every sample. For biallelic SNPs the two modes keep the same sites.
- **`--het missing`** gives an alignment of `A`, `C`, `G`, `T` and `N` only.
  The information carried by heterozygotes is lost, and samples with high
  heterozygosity get correspondingly more missing data. A site that varies
  only through heterozygotes is dropped.

## Which records and sites are used

1. **SNPs only.** REF and every non-symbolic ALT must be exactly one base.
   Indels, MNPs and breakends are skipped. Symbolic ALTs (`<*>`, `<NON_REF>`)
   are ignored when making this decision. Multiallelic SNPs are used.
2. **FILTER** (only with `--only-pass`): `PASS` or `.` is kept.
3. **GT field** must be present in FORMAT; records without it are skipped.
4. **`--min-samples`**: at least this many samples must not be `N`.
5. **Invariant sites** (default): each character is read as the set of bases
   it allows (`R` = {A, G}, `N` = {A, C, G, T}). A site is dropped when at
   least one base is allowed by every sample, which is how RAxML-NG decides
   that a DNA site is invariant. With `--het missing` this simply means that
   at least two different bases must be observed.

The script does **not** filter on depth, genotype quality, allele frequency
or linkage. Apply those filters upstream (e.g. with `bcftools` or `vcftools`)
and use `--min-samples` or an upstream missing-data filter to control how
much missing data is allowed per site.

## Input checks

The script stops with an error instead of writing a broken alignment when:

- there is no `#CHROM` header line, or it has no sample columns;
- sample names are duplicated, empty, or contain whitespace;
- a data line has a different number of columns from the header;
- no site remains after filtering.

It warns when a sample name contains characters that can break Newick trees
(`( ) [ ] : ; , ' "`) and when a sample has no data at all in the output.

## Output

- **Alignment**: relaxed sequential PHYLIP. The first line gives the number of
  taxa and sites; each following line is the sample name (padded with spaces)
  and its sequence. Sample order follows the VCF header.
- **Site list** (`--keep-sites`): one `CHROM<TAB>POS` line per alignment
  column. It can be passed to `bcftools view -T` to extract the same sites.

## Limitations

- The whole alignment is held in memory (about one byte per sample per kept
  site). This is fine for typical RAD-seq or MIG-seq data sets; for very large
  whole-genome VCFs, thin or subset the VCF first.
- Only PHYLIP is written. Use another tool if you need FASTA, NEXUS or SNAPP
  input.
- The choice between `ASC_LEWIS`, `ASC_FELS` and `ASC_STAM` is up to you.
  The Felsenstein and Stamatakis corrections need the number of invariant
  sites, which this script does not count.

## Testing

`tests/` contains a small synthetic VCF and the alignments snps4asc should
produce from it, written by hand. Run snps4asc on the test data and compare
the output with `diff`; see [tests/README.md](tests/README.md).

## Acknowledgements

### vcf2phylip

This tool was inspired by
[vcf2phylip](https://github.com/edgardomortiz/vcf2phylip) by Edgardo M. Ortiz,
the widely used converter from VCF to phylogenetic matrices. snps4asc does
not contain code from vcf2phylip and is not a fork or a new version of it; it
covers one narrower task: removing every column that `+ASC` models would
reject, with heterozygotes coded as `N` or as IUPAC codes.

If you need FASTA, NEXUS or SNAPP input, an outgroup placed first, or very
large inputs, use vcf2phylip. If you use it, please cite it as its authors
request:

> Ortiz, E.M. 2019. vcf2phylip v2.0: convert a VCF matrix into several matrix
> formats for phylogenetic analysis. DOI: 10.5281/zenodo.2540861

### raxml_ascbias

[raxml_ascbias](https://github.com/btmartin721/raxml_ascbias) (`ascbias.py`)
by btmartin721 is the widely used script for removing invariant sites from a
PHYLIP alignment before an ascertainment bias correction, and for counting
them for the Felsenstein and Stamatakis corrections. snps4asc addresses the
same problem when starting from a VCF. Its handling of IUPAC-coded columns
(dropping columns such as `A A R` or `M R`, where one base fits every sample)
follows the discussion in raxml_ascbias
[issue #6](https://github.com/btmartin721/raxml_ascbias/issues/6). snps4asc
does not contain code from raxml_ascbias.

If you start from an existing PHYLIP file, or need invariant-site counts from
a full alignment for `ASC_FELS` or `ASC_STAM`, use raxml_ascbias.

## Use of generative AI

The code, its comments and this README were written with Claude
(Anthropic; model Claude Opus 5.5) in December 2026.
The author(s) checked and tested the code.
Please report problems through the issue tracker.

## Citation

If you use this script, please cite:

> Seiya Okuno. (2026). snps4asc (version 1.0.0) [Computer software]. DOI: 10.5281/zenodo.25445357

<!-- Replace with your name, the year, and the Zenodo DOI of the release. -->

## License

MIT License. See [LICENSE](LICENSE).

## Changelog

### 1.0.0

- First stable release. No changes to the output since 0.1.0.

### 0.1.0

First public release.
