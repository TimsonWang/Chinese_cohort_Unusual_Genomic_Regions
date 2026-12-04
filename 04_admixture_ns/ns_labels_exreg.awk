# ns_labels_exreg.awk -- derive NS_labels_exreg.txt from NS_labels_two_runs.csv
#
# Reads (in this order):
#   $1 = NS_labels_two_runs.csv  (run,IID,pop,Q_CHB,NS; R write.csv -> quoted fields)
#   $2 = admix_exreg.fam         (FID IID ...; PLINK fam, no header)
# Writes to stdout: "FID IID NS" header, then the cohort samples (pop == "-")
# of the exreg run with FID backfilled from the fam.
# Consumer: GWAS_simulation/03_sim_pheno.sh (NS_LABELS: header + FID IID LABEL).
NR==FNR{
  gsub(/"/, "")
  split($0, F, ",")
  if (FNR > 1 && F[1] == "exreg" && F[3] == "-") lab[F[2]] = F[5]
  next
}
!hdr_done { print "FID", "IID", "NS"; hdr_done = 1 }   # fam has no header line
($2 in lab) { print $1, $2, lab[$2] }
