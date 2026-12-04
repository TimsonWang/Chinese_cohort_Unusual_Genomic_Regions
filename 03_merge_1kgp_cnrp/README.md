# merge_1kgp_cnrp

Merges the 1kGP 30x hg38 (high-coverage) CHS+CHB reference panel with the CNRP
QC'd unrelated cohort panel (`04b_unrelated_qc`, from `01_QC`). Produces:

- `cnrp_1kgp_CHSCHB.{bed,bim,fam}` — merged panel (CNRP + CHB/CHS references,
  rsIDs backfilled from 1kGP). This is the ADMIXTURE-NS input
  (`04_admixture_ns`): the CHB/CHS rows anchor the supervised North/South
  classification.
- `cnrp_match_detail.txt` — per-variant canonical-key match table
  (`canonical_key  class  kgp_original_ID`), the provenance record consumed by
  the GWAS_simulation LDSC reference build (`00a_ldsc_ref.sh`) to map cohort
  variant IDs to 1kGP IDs.

## Pipeline

```
1kGP 30x hg38 (pgen/pvar.zst/psam) + ALL.panel     CNRP 04b_unrelated_qc (pgen/pvar/psam)
        |                                                |
   extract CHS+CHB (chr 1-22, FID <- pop code)     convert to bed (chr 1-22)
        |                                                |
   variant QC (GENO 0.05, MAF 0.05, drop <*> alleles)
        |                                                |
        +--------- canonical ID rewrite: chr:pos:sorted-allele-pair ----+
              match / flip (complementary strand, rescued via --flip) /
              ambiguous (A/T, C/G, dropped) / no_match (dropped, intersection kept)
        |
   plink1.9 --bmerge  ->  rsID backfill  ->  cnrp_1kgp_CHSCHB + cnrp_match_detail.txt
```

## Usage

```bash
cp config.template.sh env.sh
# edit env.sh: replace every /path/to/... with a real location
source env.sh && bash run_all.sh
```

Breakpoint-safe: each step leaves a `.done_<step>_<config-fingerprint>` marker;
unchanged configurations resume, changed ones rerun from scratch
(`rm -f $OUTDIR/.done_*` to force).

## Inputs

| Variable | Content |
|---|---|
| `KGP_PGEN/PVAR/PSAM` | 1kGP 30x hg38 SNPs+indels, multiallelics split (directly downloadable) |
| `POP_MAP` | `ALL.panel` (sample, pop, super_pop, gender) |
| `CNRP_PGEN/PVAR/PSAM` | CNRP QC'd unrelated panel from `01_QC` |
| `POPS` | reference populations to extract (default `CHS CHB`) |
| `GENO`, `MAF` | 1kGP-side variant QC thresholds (default 0.05 / 0.05) |
| `SNPS_ONLY` | `true` = SNPs only; default `false` keeps indels (maximizes the merge) |

## Outputs (in `$OUTDIR`)

| File | Content |
|---|---|
| `cnrp_1kgp_CHSCHB.{bed,bim,fam}` | merged panel, 2611 CNRP + 208 CHB/CHS in the manuscript, rsID-backfilled |
| `cnrp_match_detail.txt` | canonical-key match table (input of GWAS_simulation `00a_ldsc_ref.sh`) |
| `cnrp_flip_ids.txt`, `cnrp_drop_ambiguous.txt`, `cnrp_drop_nomatch.txt`, `*_dup_ids.txt` | per-class variant lists |
| `merged_freq.frq` | MAF distribution of the merged panel |
| `merge_1kgp_cnrp.log` | full run log |

## Notes

1. **Canonical IDs** are `chr:pos:sorted-allele-pair` (strand- and
   order-independent), so plink1.9 can align alleles; A/T and C/G sites are
   ambiguous on the strand and dropped.
2. **Population sets differ by purpose**: this module extracts CHS+CHB (the
   anchor panel for the ADMIXTURE North/South classification), while the
   LDSC reference build (`GWAS_simulation/00a_ldsc_ref.sh`) uses five EAS
   populations (CHS CHB JPT KHV CDX).
