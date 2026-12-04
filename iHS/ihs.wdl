version 1.0

# ============================================================
# iHS analysis pipeline (selscan 2.0.3)
# Changes relative to the previous in-house version:
#   1. real genetic map (SHAPEIT5 gmap interpolation, cM units) replaces the
#      former flat placeholder map
#   2. plink --recode step removed (it only existed to generate the fake map)
#   3. awk rewrite of ihs.out removed (the real map carries true locus IDs;
#      the output is directly usable)
#   4. norm now standardizes all 22 chromosomes jointly (official
#      recommendation); window percentiles are on genome-wide scale
#   5. significance outputs at both SNP level (incl. crit flag) and window
#      level (top 1%)
#
# Setup: replace the two TODO placeholders (docker image, selscan binaries)
# with your local locations before running; see inputs.example.json.
# ============================================================

workflow ihs_analysis {

  input {
    Array[File]   vcf_files      # 22 phased VCFs (Beagle output, 0|1 coding)
    Array[File]   map_files      # matching selscan maps (4 columns: chr id cM pos, space-separated)
    Array[String] chr_numbers    # chromosome numbers "1".."22", same order as the two arrays
    Int           threads = 15   # selscan threads per chromosome
    Int           winsize = 200000  # norm window size (bp)
  }

  # run selscan --ihs independently for each chromosome
  scatter (i in range(length(vcf_files))) {
    call ihs_scan {
      input:
        vcf_file   = vcf_files[i],
        map_file   = map_files[i],
        chr_number = chr_numbers[i],
        threads    = threads
    }
  }

  # after all 22 chromosomes: joint norm standardization + window analysis + significance filtering
  call norm_genomewide {
    input:
      ihs_files = ihs_scan.ihs_out,
      winsize   = winsize
  }

  output {
    # raw per-chromosome iHS results (6 columns: locus pos freq ihh1 ihh0 ihs_unstd)
    Array[File] ihs_raw          = ihs_scan.ihs_out
    Array[File] ihs_log          = ihs_scan.ihs_log
    # standardized per-chromosome results (8 columns: + ihs_std, crit)
    Array[File] ihs_norm         = norm_genomewide.norm_out
    # per-chromosome 200kb window results (6 columns: winStart winEnd nSNP fracCrit percentile maxAbs)
    Array[File] ihs_windows      = norm_genomewide.windows_out
    # genome-wide merged results (with header and chr column)
    File snp_allchr       = norm_genomewide.snp_allchr
    File extreme_snps     = norm_genomewide.extreme_snps
    File windows_allchr   = norm_genomewide.windows_allchr
    File top1pct_windows  = norm_genomewide.top1pct_windows
    File norm_log         = norm_genomewide.norm_log
  }
}


task ihs_scan {

  input {
    File   vcf_file
    File   map_file
    String chr_number
    Int    threads
  }

  String out_prefix = "chr~{chr_number}.iHS"

  runtime {
    docker_url: "TODO:replace_with_your_selscan_image:latest"
    req_memory: "60Gi"
    req_cpu: 15
  }

  command <<<
    set -e

    # selscan --ihs:
    #   --maf defaults to 0.05 (variants with MAF<0.05 are not used as core
    #   SNPs; the skip warnings in the log are expected)
    #   --skip-low-freq is on by default (low-frequency variants do not
    #   participate in haplotype construction)
    #   VCF coding 0=REF 1=ALT; the iHS sign is arbitrary, downstream uses |iHS|
    /path/to/selscan-2.0.3 --ihs \
      --threads ~{threads} \
      --vcf ~{vcf_file} \
      --map ~{map_file} \
      --out ~{out_prefix}

    # sanity check: number of core SNPs (should be far below the VCF variant count)
    echo "core SNPs with iHS score:"
    wc -l ~{out_prefix}.ihs.out
  >>>

  output {
    File ihs_out = "~{out_prefix}.ihs.out"
    File ihs_log = "~{out_prefix}.ihs.log"
  }
}


task norm_genomewide {

  input {
    Array[File] ihs_files
    Int         winsize
  }

  runtime {
    docker_url: "TODO:replace_with_your_selscan_image:latest"
    req_memory: "16Gi"
    req_cpu: 4
  }

  command <<<
    set -e

    # norm writes its outputs next to the input files, so first copy the
    # scatter results into this task's working directory
    for f in ~{sep=' ' ihs_files}; do
      cp "$f" .
    done

    FILES=$(ls *.ihs.out | tr '\n' ' ')
    echo "norm input files: $FILES"

    # genome-wide joint standardization:
    #   mean/variance per 100 allele-frequency bins -> standardized iHS
    #   --bp-win: non-overlapping 200kb windows, fraction of SNPs with
    #   |std iHS|>2 (--crit-val default 2.0)
    #   windows are grouped into 10 percentile bins by SNP count, flagging
    #   top 5% / top 1%
    /path/to/selscan/bin/linux/norm --ihs \
      --files $FILES \
      --bp-win --winsize ~{winsize} \
      2> norm.log

    # ---- merge SNP-level results (add chr column) ----
    # norm outputs 8 columns: locus pos freq ihh1 ihh0 ihs_unstd ihs_std crit
    echo -e "chr\tlocus\tpos\tfreq_alt\tihh1\tihh0\tihs_unstd\tihs_std\tcrit" > cnrp_iHS_norm_allchr.tsv
    for f in *.ihs.out.100bins.norm; do
      c=$(basename "$f" | sed 's/^chr\([0-9][0-9]*\)\..*/\1/')
      awk -v c="$c" 'BEGIN{OFS="\t"} {print c, $0}' "$f" >> cnrp_iHS_norm_allchr.tsv
    done

    # extreme SNPs: crit==1, i.e. |std iHS| > 2
    awk 'NR==1 || $9==1' cnrp_iHS_norm_allchr.tsv > cnrp_iHS_extreme_snps.tsv

    # ---- merge window-level results (add chr column) ----
    # windows output 6 columns: winStart winEnd nSNP fracCrit percentile maxAbs
    echo -e "chr\twinStart\twinEnd\tnSNP\tfracCrit\tpercentile\tmaxAbs" > cnrp_iHS_windows_allchr.tsv
    for f in *.ihs.out.100bins.norm.*.windows; do
      c=$(basename "$f" | sed 's/^chr\([0-9][0-9]*\)\..*/\1/')
      awk -v c="$c" 'BEGIN{OFS="\t"} {print c, $0}' "$f" >> cnrp_iHS_windows_allchr.tsv
    done

    # top 1% windows (percentile==1; in the old workflow this was the $5==1 column)
    awk 'NR==1 || $6==1' cnrp_iHS_windows_allchr.tsv > cnrp_iHS_top1pct_windows.tsv

    # sanity check summary
    echo "==== summary ===="
    echo "total scored SNPs: $(tail -n +2 cnrp_iHS_norm_allchr.tsv | wc -l)"
    echo "extreme SNPs (|std iHS|>2): $(tail -n +2 cnrp_iHS_extreme_snps.tsv | wc -l)"
    echo "total windows: $(tail -n +2 cnrp_iHS_windows_allchr.tsv | wc -l)"
    echo "top 1% windows: $(tail -n +2 cnrp_iHS_top1pct_windows.tsv | wc -l)"
  >>>

  output {
    Array[File] norm_out    = glob("*.ihs.out.100bins.norm")
    Array[File] windows_out = glob("*.ihs.out.100bins.norm.*.windows")
    File snp_allchr      = "cnrp_iHS_norm_allchr.tsv"
    File extreme_snps    = "cnrp_iHS_extreme_snps.tsv"
    File windows_allchr  = "cnrp_iHS_windows_allchr.tsv"
    File top1pct_windows = "cnrp_iHS_top1pct_windows.tsv"
    File norm_log        = "norm.log"
  }
}
