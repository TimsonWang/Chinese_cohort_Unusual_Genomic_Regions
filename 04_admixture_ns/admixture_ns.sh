#!/bin/bash
# =============================================================================
# admixture_ns_v5.sh -- 监督 ADMIXTURE K=2 南北分类 (去区域前后双跑) + Ψ 2×2 比较
# 输入: merge_1kgp_cnrp.sh 的合并面板 (2819 样本 = 2611 CNRP + 208 CHB/CHS, hg38,
#   rsID 已回填) —— 本脚本不再内嵌合并, 直接消费 cnrp_1kgp_CHSCHB
# 区域集: 02_Find_region 的最终合并区域 region_final.txt (500 kb 合并)
# Ψ = 1 - 组内散布/总散布 (Liu 2022; top-K PC 群体间方差占比, trace 形式)
# 2×2 设计: {全位点PCA, 去区域PCA} × {全位点分组, 去区域分组}
#   主比较 (论文式): Psi_F_P1 (基线) vs Psi_E_P2 (去区域, 各自分组)
#   结构检验:        Psi_F_P1 vs Psi_F_P2 (同一套标签, 看 PCA 空间变化)
#   分组检验:        Psi_F_P1 vs Psi_E_P1 (同一 PCA, 看分组变化)
# 输出: NS_labels_two_runs.csv (run,IID,pop,Q_CHB,NS; 06_fst_ns_scan 的输入)
#       NS_labels_exreg.txt (FID IID NS; GWAS_simulation 03_sim_pheno 的输入)
#       psi_2x2.csv, fig_psi_2x2.png, fig_pca_ns.png
# v5 修复 (相对 v4):
#   ① ADMIXTURE 线程参数改为附着式 -j${THREADS} (分离式 "-j N" 会报 Usage 错, 实测复现)
#   ② 去区域列表默认按坐标从 REGIONS_BED 生成 (region_snps.txt 的 rsID 与合并面板
#      回填的 1kGP rsID 命名空间不兼容, 实测 0/110950 匹配); rsID 文件仅作备用并加匹配数诊断
# =============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ------------------------------- CONFIG --------------------------------------
EAS_DIR=${EAS_DIR:-/path/to/1kGP_EAS}
MERGED=${MERGED:-$EAS_DIR/merge_1kgp_cnrp/cnrp_1kgp_CHSCHB}   # merge_1kgp_cnrp.sh 的合并产物 (bed/bim/fam)
PANEL=${PANEL:-$EAS_DIR/ALL.panel}                             # sample pop super_pop gender
ADMIXTURE=${ADMIXTURE:-/path/to/admixture_linux-1.3.0/admixture}
REGIONS_BED=${REGIONS_BED:-/path/to/output/New_Region/region_final.txt}  # 3列 chr start end (1-based 闭区间); 02_Find_region 的 region_final.txt
REGION_SNPS=${REGION_SNPS:-/path/to/output/New_Region/region_snps_final.txt}  # 备用: 按坐标生成的排除列表
OUT=${OUT:-/path/to/output/ADMIXTURE_NS}
PLINK2=${PLINK2:-plink2}
PLINK=${PLINK:-plink}                                      # plink1.9 (LD prune 必需)
THREADS=${THREADS:-8}
SEED=${SEED:-1}
NPCA_PSI=${NPCA_PSI:-10}                                   # Ψ 曲线 top 1..10 PC
GENO=${GENO:-0.02}                                         # 合并面板联合缺失过滤
# -----------------------------------------------------------------------------

mkdir -p "$OUT"/logs; cd "$OUT"
exec > >(tee logs/run.log) 2>&1
echo "== admixture_ns_v5 $(date) =="

## 0. 预检
for f in "$MERGED.bed" "$MERGED.bim" "$MERGED.fam" "$PANEL" "$ADMIXTURE"; do
  [ -e "$f" ] || { echo "缺少: $f"; exit 1; }
done
$PLINK --version 2>&1 | grep -q "PLINK v1.9" || { echo "错误: $PLINK 不是 plink1.9 (prune 必需)"; exit 1; }
NS=$(wc -l < "$MERGED.fam"); NV=$(wc -l < "$MERGED.bim")
echo "合并面板: $NS 样本 × $NV 位点"
[ "$NS" -eq 2819 ] || echo "警告: 样本数不是 2819 (2611 CNRP + 208 CHB/CHS), 请确认输入"

## 1. 监督标签: CHB/CHS 按 IID 匹配, CNRP = "-"
awk '($2=="CHB"||$2=="CHS"){print $1, $2}' "$PANEL" > iid_pop.txt
awk 'NR==FNR{p[$1]=$2; next} {print ($2 in p)?p[$2]:"-"}' iid_pop.txt "$MERGED.fam" > all.pop
NCHB=$(grep -c '^CHB$' all.pop || true); NCHS=$(grep -c '^CHS$' all.pop || true)
echo "标签: CHB=$NCHB CHS=$NCHS 待推断=$(grep -c '^-$' all.pop || true)"
[ "${NCHB:-0}" -eq 0 ] && { echo "错误: 未解析出 CHB 标签, 检查 PANEL 格式 (表头 sample pop ...)"; exit 1; }

## 2. 联合 QC + LD prune (必须在合并面板上做: LD 模式群体特异)
[ -f snp_qc.bim ] || $PLINK2 --bfile "$MERGED" --snps-only just-acgt --geno "$GENO" \
  --make-bed --out snp_qc
[ -f prune_full.prune.in ] || $PLINK --bfile snp_qc --indep-pairwise 50 10 0.1 --out prune_full
$PLINK2 --bfile snp_qc --extract prune_full.prune.in --make-bed --out admix_full
echo "LD prune 后: $(wc -l < admix_full.bim) 独立 SNP"

## 3. 去区域面板 (坐标匹配为主 —— 与 ID 命名空间无关)
if [ -e "$REGIONS_BED" ]; then
  awk 'NR==FNR{sub(/^chr/,"",$1); n[$1]++; s[$1]=s[$1]" "$2; e[$1]=e[$1]" "$3; next}
       $1!=lc{lc=$1; split(s[lc],S," "); split(e[lc],E," ")}
       {for(i=1;i<=n[$1];i++) if(($4+0)>=S[i]+0 && ($4+0)<=E[i]+0){print $2; next}}' \
    "$REGIONS_BED" admix_full.bim > region_snps_regen.txt
  EXCL=region_snps_regen.txt
  echo "去区域列表 (按坐标, 来自 $REGIONS_BED): $(wc -l < "$EXCL") SNP"
else
  [ -e "$REGION_SNPS" ] || { echo "错误: REGIONS_BED 与 REGION_SNPS 均不存在"; exit 1; }
  EXCL=$REGION_SNPS
  NMATCH=$(awk 'NR==FNR{ids[$1]=1; next} ($2 in ids){c++} END{print c+0}' "$EXCL" admix_full.bim)
  echo "去区域列表 (rsID): $(wc -l < "$EXCL") ID, 与骨架匹配 $NMATCH 个"
  [ "$NMATCH" -eq 0 ] && { echo "错误: rsID 命名空间与合并面板不兼容 (0 匹配) —— 请提供 REGIONS_BED 按坐标生成"; exit 1; }
fi
[ -s "$EXCL" ] || { echo "错误: 去区域列表为空 —— 检查区域文件格式 (chr start end) 与坐标"; exit 1; }
$PLINK2 --bfile admix_full --exclude "$EXCL" --make-bed --out admix_exreg
echo "去区域后: $(wc -l < admix_exreg.bim) SNP (移除 $(( $(wc -l < admix_full.bim) - $(wc -l < admix_exreg.bim) )))"

## 4. 监督 ADMIXTURE K=2 双跑 (已有 .Q 则跳过)
for tag in full exreg; do
  cp all.pop admix_$tag.pop
  if [ ! -f admix_$tag.2.Q ]; then
    echo "==== ADMIXTURE run: $tag ===="
    "$ADMIXTURE" --supervised -s "$SEED" -j${THREADS} admix_$tag.bed 2 \
      > logs/admix_$tag.log 2>&1 \
      || { echo "ADMIXTURE 失败 ($tag), 见 logs/admix_$tag.log"; tail -20 logs/admix_$tag.log; exit 1; }
  fi
done

## 5. PCA 双跑 (Ψ 空间; 含 208 参考, Ψ 只算 CNRP 个体)
run_pca () {  # $1=tag
  if [ "$NS" -lt 50 ]; then   # plink2 --pca 拒绝 <50 样本 (无法可靠估计等位基因频率); 仅迷你测试触发
    $PLINK2 --bfile admix_$1 --freq --out af_$1
    $PLINK2 --bfile admix_$1 --pca "$NPCA_PSI" --read-freq af_$1.afreq --threads "$THREADS" --out pca_$1
  else
    $PLINK2 --bfile admix_$1 --pca "$NPCA_PSI" --threads "$THREADS" --out pca_$1
  fi
}
[ -f pca_full.eigenvec ]  || run_pca full
[ -f pca_exreg.eigenvec ] || run_pca exreg

## 6. Ψ 2×2 比较 + 图
cat > psi_compare.R <<'REOF'
library(ggplot2)
NPCA <- as.integer(commandArgs(TRUE)[1])

## Psi = 1 - WSS/TSS (top-K PC 空间群体间方差占比; Liu 2022, trace 形式)
compute_psi <- function(X, labels) {
  X <- as.matrix(X)
  tss <- sum(scale(X, center = colMeans(X), scale = FALSE)^2)
  wss <- 0
  for (g in unique(labels)) {
    sub <- X[labels == g, , drop = FALSE]
    if (nrow(sub) > 1) wss <- wss + sum(scale(sub, center = colMeans(sub), scale = FALSE)^2)
  }
  1 - wss / tss
}

## 从监督 ADMIXTURE 运行提取标签 (CHB 锚识别列方向; 监督未生效则报错)
get_ns <- function(tag) {
  fam <- read.table(paste0("admix_", tag, ".fam"), stringsAsFactors = FALSE)
  q   <- read.table(paste0("admix_", tag, ".2.Q"))
  pop <- readLines(paste0("admix_", tag, ".pop"))
  stopifnot(nrow(fam) == nrow(q), length(pop) == nrow(q))
  m1 <- mean(q$V1[pop == "CHB"]); m2 <- mean(q$V2[pop == "CHB"])
  stopifnot(abs(m1 - 1) < 0.01 || abs(m2 - 1) < 0.01)
  qchb <- if (m1 > m2) q$V1 else q$V2
  data.frame(IID = fam$V2, pop = pop, Q_CHB = qchb,
             NS = ifelse(qchb >= 0.5, "North", "South"), stringsAsFactors = FALSE)
}

full <- get_ns("full"); exreg <- get_ns("exreg")
cn  <- full$IID[full$pop == "-"]
cnE <- exreg$IID[exreg$pop == "-"]
cat("CNRP 样本:", length(cn), "|", length(cnE), "
")
cat("两跑分组一致性 (crosstab):
")
print(table(full$NS[full$pop == "-"], exreg$NS[match(cn, cnE)]))
cat("Q_CHB 两跑 Pearson r =", round(cor(full$Q_CHB[full$pop == "-"],
    exreg$Q_CHB[match(cn, cnE)]), 4), "

")

read_pcs <- function(tag) {
  ev <- read.table(paste0("pca_", tag, ".eigenvec"), header = TRUE,
                   comment.char = "", stringsAsFactors = FALSE)
  iid <- if ("IID" %in% names(ev)) ev$IID else ev[[1]]   # plink2: #FID IID PC1...
  X <- as.matrix(ev[, paste0("PC", seq_len(NPCA)), drop = FALSE])
  rownames(X) <- iid
  X
}
P1 <- read_pcs("full"); P2 <- read_pcs("exreg")
labF <- full$NS[match(cn, full$IID)]; labE <- exreg$NS[match(cn, exreg$IID)]

## 2×2: F/E = 分组来源 (全位点/去区域), P1/P2 = PCA 空间 (全位点/去区域)
psi_tab <- do.call(rbind, lapply(seq_len(NPCA), function(k) {
  data.frame(K = k,
    Psi_F_P1 = compute_psi(P1[cn, 1:k, drop = FALSE], labF),
    Psi_F_P2 = compute_psi(P2[cn, 1:k, drop = FALSE], labF),
    Psi_E_P1 = compute_psi(P1[cn, 1:k, drop = FALSE], labE),
    Psi_E_P2 = compute_psi(P2[cn, 1:k, drop = FALSE], labE))
}))
write.csv(psi_tab, "psi_2x2.csv", row.names = FALSE)
write.csv(rbind(cbind(run = "full",   full[, c("IID", "pop", "Q_CHB", "NS")]),
                cbind(run = "exreg", exreg[, c("IID", "pop", "Q_CHB", "NS")])),
          "NS_labels_two_runs.csv", row.names = FALSE)

cat("== Ψ 2×2 (CNRP 样本, top-2 PC) ==
")
print(round(psi_tab[2, -1], 4))
cat("
主比较 (论文式, 各自分组): Psi_F_P1 =", round(psi_tab$Psi_F_P1[2], 4),
    "-> Psi_E_P2 =", round(psi_tab$Psi_E_P2[2], 4), "
")
cat("结构检验 (同一全位点分组):  Psi_F_P1 =", round(psi_tab$Psi_F_P1[2], 4),
    "-> Psi_F_P2 =", round(psi_tab$Psi_F_P2[2], 4), "

")

## 图 1: Ψ 曲线 (4 个格子)
pl <- do.call(rbind, lapply(list(
  c("Psi_F_P1", "All sites / own grouping"),
  c("Psi_E_P2", "Regions excluded / own grouping"),
  c("Psi_F_P2", "Regions excl. / full-run grouping"),
  c("Psi_E_P1", "All sites / exreg grouping")), function(spec) {
    d <- psi_tab[, c("K", spec[1])]; names(d)[2] <- "Psi"; d$arm <- spec[2]; d
  }))
p <- ggplot(pl, aes(K, Psi, colour = arm)) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  scale_colour_manual(values = c("#0279EE", "#FF9400", "#75A025", "#000000"), name = NULL) +
  labs(x = "Number of top PCs", y = "Psi (between-group variance)") +
  theme_classic(base_family = "Liberation Sans") + theme(legend.position = "top")
ggsave("fig_psi_2x2.png", p, width = 6.5, height = 4.5, dpi = 300)

## 图 2: PC1/PC2 (全位点 PCA), CNRP 按南北着色, 参考人群标出
ev1 <- read.table("pca_full.eigenvec", header = TRUE, comment.char = "",
                  stringsAsFactors = FALSE)
pd <- data.frame(IID = if ("IID" %in% names(ev1)) ev1$IID else ev1[[1]],
                 PC1 = ev1$PC1, PC2 = ev1$PC2, stringsAsFactors = FALSE)
pd$grp <- ifelse(!is.na(match(pd$IID, full$IID[full$pop == "CHB"])), "CHB (ref)",
          ifelse(!is.na(match(pd$IID, full$IID[full$pop == "CHS"])), "CHS (ref)",
                 as.character(full$NS[match(pd$IID, full$IID)])))
pd$is_ref <- grepl("ref$", pd$grp)
p2 <- ggplot(pd, aes(PC1, PC2, colour = grp, shape = is_ref)) +
  geom_point(alpha = 0.8, size = 1.6) +
  scale_colour_manual(values = c(North = "#0279EE", South = "#FF9400",
                                 "CHB (ref)" = "#000000", "CHS (ref)" = "#75A025"), name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17),
                     labels = c("cohort", "reference"), name = "") +
  theme_classic(base_family = "Liberation Sans") + theme(legend.position = "top")
ggsave("fig_pca_ns.png", p2, width = 6, height = 4.5, dpi = 300)
cat("输出: psi_2x2.csv, NS_labels_two_runs.csv, fig_psi_2x2.png, fig_pca_ns.png
")
REOF
Rscript psi_compare.R "$NPCA_PSI"

## 7. NS_labels_exreg.txt (FID IID NS) -- GWAS_simulation 03_sim_pheno 的
##    NS_LABELS 输入: exreg 跑的队列样本标签 (pop == "-"), FID 从 fam 回填
awk -f "$SCRIPT_DIR/ns_labels_exreg.awk" NS_labels_two_runs.csv admix_exreg.fam > NS_labels_exreg.txt
echo "NS_labels_exreg.txt: $(awk 'NR>1' NS_labels_exreg.txt | wc -l) 个队列样本 (North=$(awk 'NR>1 && $3=="North"' NS_labels_exreg.txt | wc -l), South=$(awk 'NR>1 && $3=="South"' NS_labels_exreg.txt | wc -l))"

echo "== 完成 $(date) =="
echo "产物: admix_full.2.Q/.P, admix_exreg.2.Q/.P, psi_2x2.csv, NS_labels_two_runs.csv, NS_labels_exreg.txt, fig_psi_2x2.png, fig_pca_ns.png"