#!/bin/bash
# scripts/01_inspection.sh

DATA="data/population"

echo "======================================"
echo "  STEP 1 — INITIAL INSPECTION"
echo "======================================"

echo ""
echo "--- Sample / SNP Counts ---"
echo "Individuals (.fam) : $(wc -l < ${DATA}.fam)"
echo "SNPs (.bim)        : $(wc -l < ${DATA}.bim)"

echo ""
echo "--- .fam Preview (First 5 lines) ---"
head -5 ${DATA}.fam

echo ""
echo "--- .bim Preview (First 5 lines) ---"
head -5 ${DATA}.bim

echo ""
echo "--- Chromosomes Present ---"
awk '{print $1}' ${DATA}.bim | sort -n | uniq -c

echo ""
echo "--- SNPs without position (BP=0) ---"
awk '$4 == 0 {print $2}' ${DATA}.bim | wc -l

echo ""
echo "--- SNPs with duplicate IDs ---"
awk '{print $2}' ${DATA}.bim | sort | uniq -d | wc -l

echo ""
echo "--- Individuals with unknown sex (col5=0) ---"
awk '$5 == 0' ${DATA}.fam | wc -l

echo ""
echo "--- Individuals with missing phenotype (col6=-9) ---"
awk '$6 == -9' ${DATA}.fam | wc -l

echo ""
echo "--- .bed File Size Consistency Check ---"
python3 - <<EOF
import os, math
with open("${DATA}.fam") as f:
    n_ind = sum(1 for _ in f)
with open("${DATA}.bim") as f:
    n_snp = sum(1 for _ in f)
expected = 3 + n_snp * math.ceil(n_ind / 4)
actual = os.path.getsize("${DATA}.bed")
print(f"Individuals      : {n_ind}")
print(f"SNPs             : {n_snp}")
print(f"Expected Size    : {expected} bytes")
print(f"Actual Size      : {actual} bytes")
print("STATUS: OK" if expected == actual else "STATUS: ERROR!")
EOF

echo ""
echo "--- Phenotype File Verification ---"
PHENO="data/phenotype.txt"
echo "Lines in .pheno   : $(wc -l < ${PHENO})"
echo "Preview:"
head -3 ${PHENO}

echo ""
echo "--- IIDs in .pheno but missing in .fam ---"
awk 'NR>1 {print $2}' ${PHENO} | sort > /tmp/pheno_iid.txt
awk '{print $2}' ${DATA}.fam    | sort > /tmp/fam_iid.txt
comm -23 /tmp/pheno_iid.txt /tmp/fam_iid.txt | wc -l

echo ""
echo "--- IIDs in .fam without phenotype data ---"
comm -13 /tmp/pheno_iid.txt /tmp/fam_iid.txt | wc -l

echo "======================================"
echo "  END STEP 1"
echo "======================================"

#!/bin/bash
# scripts/02_snp_qc.sh

IN="data/population"
OUT_STATS="stats"
OUT="data/step2_snp_qc"

echo "======================================"
echo "  STEP 2 — SNP QUALITY CONTROL"
echo "======================================"

# ── Pre-filtering Statistics ───────────────────────────────
echo "--- Calculating pre-filtering statistics ---"
plink --bfile ${IN} \
      --freq \
      --missing \
      --hardy \
      --out ${OUT_STATS}/pre_snp \
      --silent

# ── MAF + Geno + HWE Filtering ─────────────────────────────────
echo "--- Filtering: MAF >= 0.01 | Geno <= 0.05 | HWE p > 1e-6 ---"
plink --bfile ${IN} \
      --maf 0.01 \
      --geno 0.05 \
      --hwe 1e-6 \
      --make-bed \
      --out ${OUT} \
      --silent

# ── Summary ─────────────────────────────────────────────────────
SNP_BEFORE=$(wc -l < ${IN}.bim)
SNP_AFTER=$(wc -l < ${OUT}.bim)
REMOVED=$((SNP_BEFORE - SNP_AFTER))
PCT=$(python3 -c "print(f'{$REMOVED/$SNP_BEFORE*100:.1f}')")

echo ""
echo "--- SNP Filtering Results ---"
echo "SNPs Before     : ${SNP_BEFORE}"
echo "SNPs After      : ${SNP_AFTER}"
echo "SNPs Removed    : ${REMOVED} (${PCT}%)"

# ── Per-filter Detail ─────────────────────────────────────────
echo ""
echo "--- Breakdown by Filter Criterion ---"

# SNPs excluded for MAF
plink --bfile ${IN} \
      --maf 0.01 \
      --write-snplist \
      --out /tmp/snps_maf_ok \
      --silent
MAF_REMOVED=$((SNP_BEFORE - $(wc -l < /tmp/snps_maf_ok.snplist)))
echo "Excluded MAF < 0.01          : ${MAF_REMOVED}"

# SNPs excluded for geno
plink --bfile ${IN} \
      --geno 0.05 \
      --write-snplist \
      --out /tmp/snps_geno_ok \
      --silent
GENO_REMOVED=$((SNP_BEFORE - $(wc -l < /tmp/snps_geno_ok.snplist)))
echo "Excluded geno > 5%           : ${GENO_REMOVED}"

# SNPs excluded for HWE
plink --bfile ${IN} \
      --hwe 1e-6 \
      --write-snplist \
      --out /tmp/snps_hwe_ok \
      --silent
HWE_REMOVED=$((SNP_BEFORE - $(wc -l < /tmp/snps_hwe_ok.snplist)))
echo "Excluded HWE p < 1e-6        : ${HWE_REMOVED}"

# ── R Visualization ───────────────────────────────────────────
echo ""
echo "--- Generating Plots ---"
Rscript - <<'RSCRIPT'
library(ggplot2)

# MAF Distribution
freq <- read.table("stats/pre_snp.frq", header=TRUE)
p <- ggplot(freq, aes(x=MAF)) +
  geom_histogram(bins=60, fill="#378ADD", color="white", linewidth=0.2) +
  geom_vline(xintercept=0.01, color="red", linetype="dashed", linewidth=0.8) +
  annotate("text", x=0.015, y=Inf, label="MAF Threshold=0.01",
            hjust=0, vjust=2, color="red", size=3.5) +
  labs(title="MAF Distribution — Pre-filtering",
       x="MAF", y="SNP Count") +
  theme_minimal()
ggsave("plots/maf_distribution.png", p, width=8, height=5, dpi=150)

# Missing Data Rate by SNP
miss <- read.table("stats/pre_snp.lmiss", header=TRUE)
p2 <- ggplot(miss, aes(x=F_MISS)) +
  geom_histogram(bins=60, fill="#1D9E75", color="white", linewidth=0.2) +
  geom_vline(xintercept=0.05, color="red", linetype="dashed", linewidth=0.8) +
  labs(title="Missing Call Rate per SNP",
       x="Proportion Missing", y="SNP Count") +
  theme_minimal()
ggsave("plots/missing_snp.png", p2, width=8, height=5, dpi=150)

# HWE Distribution
hwe <- read.table("stats/pre_snp.hwe", header=TRUE)
hwe_all <- hwe[hwe$TEST == "ALL",]
hwe_all <- hwe_all[hwe_all$P > 0, ]
p3 <- ggplot(hwe_all, aes(x=-log10(P))) +
  geom_histogram(bins=60, fill="#BA7517", color="white", linewidth=0.2) +
  geom_vline(xintercept=6, color="red", linetype="dashed", linewidth=0.8) +
  annotate("text", x=6.2, y=Inf, label="p=1e-6 threshold",
            hjust=0, vjust=2, color="red", size=3.5) +
  labs(title="HWE p-value Distribution",
       x="-log10(p)", y="SNP Count") +
  theme_minimal()
ggsave("plots/hwe_pvalues.png", p3, width=8, height=5, dpi=150)

cat("Plots saved in plots/\n")
RSCRIPT

echo "======================================"
echo "  END STEP 2 — Output: ${OUT}"
echo "======================================"

#!/bin/bash
# scripts/03_mind_qc.sh

IN="data/step2_snp_qc"
OUT="data/step3_mind_qc"

echo "======================================"
echo "  STEP 3 — INDIVIDUAL CALL RATE QC"
echo "======================================"

# ── Calculate Missingness per Individual ─────────────────────────
plink --bfile ${IN} \
      --missing \
      --out stats/missing_ind \
      --silent

echo "--- Missing Data Distribution per Individual ---"
awk 'NR>1 {print $6}' stats/missing_ind.imiss | \
  python3 -c "
import sys
vals = [float(x) for x in sys.stdin]
vals.sort()
n = len(vals)
print(f'N Individuals  : {n}')
print(f'Min            : {min(vals):.4f}')
print(f'Max            : {max(vals):.4f}')
print(f'Median         : {vals[n//2]:.4f}')
print(f'> 5% Missing   : {sum(1 for v in vals if v > 0.05)}')
"

# ── Filtering ──────────────────────────────────────────────────
plink --bfile ${IN} \
      --mind 0.05 \
      --make-bed \
      --out ${OUT} \
      --silent

IND_BEFORE=$(wc -l < ${IN}.fam)
IND_AFTER=$(wc -l < ${OUT}.fam)
echo ""
echo "Individuals Before : ${IND_BEFORE}"
echo "Individuals After  : ${IND_AFTER}"
echo "Individuals Excluded: $((IND_BEFORE - IND_AFTER))"

# ── R Visualization ───────────────────────────────────────────────
Rscript - <<'RSCRIPT'
library(ggplot2)
miss <- read.table("stats/missing_ind.imiss", header=TRUE)
p <- ggplot(miss, aes(x=F_MISS)) +
  geom_histogram(bins=60, fill="#7F77DD", color="white", linewidth=0.2) +
  geom_vline(xintercept=0.05, color="red", linetype="dashed") +
  labs(title="Missing Call Rate per Individual",
       x="Proportion Missing", y="Number of Individuals") +
  theme_minimal()
ggsave("plots/missing_individuals.png", p, width=8, height=5, dpi=150)
cat("Plot saved: plots/missing_individuals.png\n")
RSCRIPT

echo "======================================"
echo "  END STEP 3 — Output: ${OUT}"
echo "======================================"

#!/bin/bash
# scripts/04_sex_check.sh

IN="data/step3_mind_qc"
OUT="data/step4_sex_qc"

echo "======================================"
echo "  STEP 4 — SEX CHECK"
echo "======================================"

# ── Test Discordance: Declared vs Genetic Sex ────────────
plink --bfile ${IN} \
      --check-sex \
      --out stats/sex_check \
      --silent

echo "--- Status Summary ---"
awk 'NR>1 {print $5}' stats/sex_check.sexcheck | sort | uniq -c

echo ""
echo "--- PROBLEM Individuals ---"
awk 'NR>1 && $5=="PROBLEM" {print $1, $2, $3, $4, $6}' \
    stats/sex_check.sexcheck

# ── Extract Exclusion List ───────────────────────────────
awk 'NR>1 && $5=="PROBLEM" {print $1, $2}' \
    stats/sex_check.sexcheck \
    > exclude/sex_discordant.txt
echo ""
echo "Individuals to exclude: $(wc -l < exclude/sex_discordant.txt)"

# ── R Visualization ───────────────────────────────────────────────
Rscript - <<'RSCRIPT'
library(ggplot2)
sex <- read.table("stats/sex_check.sexcheck", header=TRUE)
sex$PEDSEX_label <- factor(sex$PEDSEX,
                            levels=c(0,1,2),
                            labels=c("Unknown","Male","Female"))
p <- ggplot(sex, aes(x=F, fill=PEDSEX_label)) +
  geom_histogram(bins=60, alpha=0.8, position="identity",
                  color="white", linewidth=0.2) +
  geom_vline(xintercept=c(0.2, 0.8),
              linetype="dashed", color="red", linewidth=0.8) +
  annotate("text", x=0.1,  y=Inf, label="Female\nF < 0.2",
            vjust=2, hjust=0.5, size=3.2, color="#D4537E") +
  annotate("text", x=0.9,  y=Inf, label="Male\nF > 0.8",
            vjust=2, hjust=0.5, size=3.2, color="#378ADD") +
  scale_fill_manual(values=c("gray60","#378ADD","#D4537E"),
                    name="Declared Sex") +
  labs(title="X Chromosome F-Coefficient — Sex Check",
       x="F Inbreeding Coefficient (chrX)",
       y="Number of Individuals") +
  theme_minimal()
ggsave("plots/sex_check.png", p, width=9, height=5, dpi=150)
cat("Plot saved: plots/sex_check.png\n")
RSCRIPT

# ── Removal ─────────────────────────────────────────────────
plink --bfile ${IN} \
      --remove exclude/sex_discordant.txt \
      --make-bed \
      --out ${OUT} \
      --silent

echo ""
echo "Individuals Before : $(wc -l < ${IN}.fam)"
echo "Individuals After  : $(wc -l < ${OUT}.fam)"
echo "======================================"
echo "  END STEP 4 — Output: ${OUT}"
echo "======================================"

#!/bin/bash
# scripts/05_heterozygosity.sh

IN="data/step4_sex_qc"
OUT="data/step5_het_qc"

echo "======================================"
echo "  STEP 5 — HETEROZYGOSITY CHECK"
echo "======================================"

# ── Preliminary LD Pruning ──────────────────────────────────────
plink --bfile ${IN} \
      --indep-pairwise 50 5 0.2 \
      --out stats/prune_het \
      --silent
echo "SNPs retained after pruning: $(wc -l < stats/prune_het.prune.in)"

# ── Calculate Heterozygosity ──────────────────────────────────────
plink --bfile ${IN} \
      --extract stats/prune_het.prune.in \
      --het \
      --out stats/heterozygosity \
      --silent

# ── Identification of ±3 SD Outliers in R ──────────────────────
Rscript - <<'RSCRIPT'
library(ggplot2)

het <- read.table("stats/heterozygosity.het", header=TRUE)
het$HET_RATE <- (het$N.NM. - het$O.HOM.) / het$N.NM.

avg    <- mean(het$HET_RATE)
sd_het <- sd(het$HET_RATE)
lower_limit <- avg - 3 * sd_het
upper_limit <- avg + 3 * sd_het

cat(sprintf("Mean Heterozygosity : %.5f\n", avg))
cat(sprintf("Standard Deviation  : %.5f\n", sd_het))
cat(sprintf("Lower Bound (-3 SD) : %.5f\n", lower_limit))
cat(sprintf("Upper Bound (+3 SD) : %.5f\n", upper_limit))

outliers <- het[het$HET_RATE < lower_limit | het$HET_RATE > upper_limit, ]
cat(sprintf("Outliers to Exclude  : %d\n", nrow(outliers)))

write.table(outliers[, c("FID","IID")],
            "exclude/het_outliers.txt",
            row.names=FALSE, col.names=FALSE, quote=FALSE)

p <- ggplot(het, aes(x=HET_RATE)) +
  geom_histogram(bins=80, fill="#5DCAA5", color="white", linewidth=0.2) +
  geom_vline(xintercept=c(lower_limit, upper_limit),
              color="red", linetype="dashed", linewidth=0.8) +
  annotate("text", x=lower_limit - 0.003, y=Inf,
            label="-3 SD", hjust=1, vjust=2, color="red", size=3.5) +
  annotate("text", x=upper_limit + 0.003, y=Inf,
            label="+3 SD", hjust=0, vjust=2, color="red", size=3.5) +
  labs(title="Heterozygosity Rate Distribution per Individual",
       x="Observed Heterozygosity Rate", y="Number of Individuals") +
  theme_minimal()
ggsave("plots/heterozygosity.png", p, width=8, height=5, dpi=150)
cat("Plot saved: plots/heterozygosity.png\n")
RSCRIPT

# ── Removal ─────────────────────────────────────────────────
plink --bfile ${IN} \
      --remove exclude/het_outliers.txt \
      --make-bed \
      --out ${OUT} \
      --silent

echo "Individuals Before : $(wc -l < ${IN}.fam)"
echo "Individuals After  : $(wc -l < ${OUT}.fam)"
echo "======================================"
echo "  END STEP 5 — Output: ${OUT}"
echo "======================================"

#!/bin/bash
# scripts/06_ibd.sh

IN="data/step5_het_qc"
OUT="data/step6_unrelated"

echo "======================================"
echo "  STEP 6 — RELATEDNESS DETECTION (IBD)"
echo "======================================"

# ── LD Pruning ────────────────────────────────────────────────
plink --bfile ${IN} \
      --indep-pairwise 50 5 0.2 \
      --out stats/prune_ibd \
      --silent
echo "SNPs after pruning for IBD: $(wc -l < stats/prune_ibd.prune.in)"

# ── Calculate IBD ────────────────────────────────────────────────
plink --bfile ${IN} \
      --extract stats/prune_ibd.prune.in \
      --genome \
      --min 0.2 \
      --out stats/ibd \
      --silent

N_PAIRS=$(awk 'NR>1' stats/ibd.genome | wc -l)
echo "Pairs with PI_HAT > 0.2: ${N_PAIRS}"

echo ""
echo "--- Suspicious Pairs (PI_HAT > 0.9 = Duplicates) ---"
awk 'NR>1 && $10 > 0.9 {printf "%-12s %-12s PI_HAT=%.3f\n", $2, $4, $10}' \
    stats/ibd.genome

# ── Greedy Removal Algorithm in R ───────────────────────
Rscript - <<'RSCRIPT'
library(ggplot2)

ibd <- read.table("stats/ibd.genome", header=TRUE)

if(nrow(ibd) == 0) {
  cat("No related pairs detected (PI_HAT > 0.2)\n")
  file.create("exclude/related.txt")
  quit(save="no")
}

# PI_HAT Distribution
p <- ggplot(ibd, aes(x=PI_HAT)) +
  geom_histogram(bins=60, fill="#D85A30", color="white", linewidth=0.2) +
  geom_vline(xintercept=c(0.2, 0.5, 0.9),
              color=c("orange","red","darkred"),
              linetype="dashed", linewidth=0.7) +
  annotate("text", x=0.25, y=Inf, label="2nd Degree", vjust=2, size=3) +
  annotate("text", x=0.55, y=Inf, label="1st Degree", vjust=2, size=3) +
  annotate("text", x=0.92, y=Inf, label="Duplicates",  vjust=2, size=3) +
  labs(title="PI_HAT Distribution — Related Pairs",
       x="PI_HAT", y="Number of Pairs") +
  theme_minimal()
ggsave("plots/ibd_distribution.png", p, width=8, height=5, dpi=150)

# Greedy algorithm: exclude the most connected individual first
rel <- ibd[ibd$PI_HAT > 0.2, ]
to_exclude <- c()

while(nrow(rel) > 0) {
  all_indiv <- c(paste(rel$FID1, rel$IID1), paste(rel$FID2, rel$IID2))
  freq  <- sort(table(all_indiv), decreasing=TRUE)
  target <- names(freq)[1]
  to_exclude <- c(to_exclude, target)
  rel <- rel[paste(rel$FID1, rel$IID1) != target &
              paste(rel$FID2, rel$IID2) != target, ]
}

cat(sprintf("Related individuals to exclude: %d\n", length(to_exclude)))

if(length(to_exclude) > 0) {
  parts <- strsplit(to_exclude, " ")
  df <- data.frame(
    FID = sapply(parts, `[`, 1),
    IID = sapply(parts, `[`, 2)
  )
  write.table(df, "exclude/related.txt",
                row.names=FALSE, col.names=FALSE, quote=FALSE)
} else {
  file.create("exclude/related.txt")
}
cat("Plot saved: plots/ibd_distribution.png\n")
RSCRIPT

# ── Removal ─────────────────────────────────────────────────
plink --bfile ${IN} \
      --remove exclude/related.txt \
      --make-bed \
      --out ${OUT} \
      --silent

echo "Individuals Before : $(wc -l < ${IN}.fam)"
echo "Individuals After  : $(wc -l < ${OUT}.fam)"
echo "======================================"
echo "  END STEP 6 — Output: ${OUT}"
echo "======================================"

#!/bin/bash
# scripts/07_pca.sh

IN="data/step6_unrelated"
OUT="data/step7_homogeneous"

echo "======================================"
echo "  STEP 7 — PCA / POPULATION STRATIFICATION"
echo "======================================"

# ── LD Pruning for PCA ───────────────────────────────────────
plink --bfile ${IN} \
      --indep-pairwise 200 50 0.25 \
      --out stats/prune_pca \
      --silent
echo "SNPs after pruning for PCA: $(wc -l < stats/prune_pca.prune.in)"

# ── Calculate PCA ────────────────────────────────────────────────
plink --bfile ${IN} \
      --extract stats/prune_pca.prune.in \
      --pca 20 \
      --out stats/pca_initial \
      --silent

echo ""
echo "--- Variance Explained (Top 10 PCs) ---"
awk 'NR<=10 {printf "PC%d : %.4f\n", NR, $1}' stats/pca_initial.eigenval

# ── Outlier Identification & Plotting in R ────────────────
Rscript - <<'RSCRIPT'
library(ggplot2)

pcs  <- read.table("stats/pca_initial.eigenvec", header=FALSE)
eval <- read.table("stats/pca_initial.eigenval", header=FALSE)
colnames(pcs) <- c("FID","IID", paste0("PC", 1:20))

pct_var <- eval$V1 / sum(eval$V1) * 100

# Scree plot
png("plots/pca_screeplot.png", width=800, height=500, res=150)
barplot(pct_var[1:10],
        names.arg=paste0("PC", 1:10),
        main="Variance Explained by Principal Component",
        ylab="% Variance", col="#378ADD", las=2,
        border=NA)
dev.off()

# PC1 vs PC2
p1 <- ggplot(pcs, aes(x=PC1, y=PC2)) +
  geom_point(alpha=0.5, size=1.2, color="#378ADD") +
  labs(title="PCA — PC1 vs PC2",
       x=sprintf("PC1 (%.1f%%)", pct_var[1]),
       y=sprintf("PC2 (%.1f%%)", pct_var[2])) +
  theme_minimal()
ggsave("plots/pca_pc1_pc2.png", p1, width=7, height=6, dpi=150)

# PC1 vs PC3
p2 <- ggplot(pcs, aes(x=PC1, y=PC3)) +
  geom_point(alpha=0.5, size=1.2, color="#1D9E75") +
  labs(title="PCA — PC1 vs PC3",
       x=sprintf("PC1 (%.1f%%)", pct_var[1]),
       y=sprintf("PC3 (%.1f%%)", pct_var[3])) +
  theme_minimal()
ggsave("plots/pca_pc1_pc3.png", p2, width=7, height=6, dpi=150)

# Identify outliers > 6 SD on PC1 or PC2
pc1_sd <- sd(pcs$PC1); pc1_m <- mean(pcs$PC1)
pc2_sd <- sd(pcs$PC2); pc2_m <- mean(pcs$PC2)
outliers <- pcs[abs((pcs$PC1 - pc1_m)/pc1_sd) > 6 |
                abs((pcs$PC2 - pc2_m)/pc2_sd) > 6, ]
cat(sprintf("Ancestry Outliers (> 6 SD): %d\n", nrow(outliers)))

if(nrow(outliers) > 0) {
  cat("Outliers:\n")
  print(outliers[, c("FID","IID","PC1","PC2")])
}

write.table(outliers[, c("FID","IID")],
            "exclude/pca_outliers.txt",
            row.names=FALSE, col.names=FALSE, quote=FALSE)
cat("Plots saved in plots/\n")
RSCRIPT

# ── Outlier Removal ─────────────────────────────────────
plink --bfile ${IN} \
      --remove exclude/pca_outliers.txt \
      --make-bed \
      --out ${OUT} \
      --silent

# ── Final PCA on Cleaned Population ────────────────────────
plink --bfile ${OUT} \
      --extract stats/prune_pca.prune.in \
      --pca 20 \
      --out covariables/pca_final \
      --silent

echo ""
echo "Individuals Before : $(wc -l < ${IN}.fam)"
echo "Individuals After  : $(wc -l < ${OUT}.fam)"
echo "PCA Covariates File: covariables/pca_final.eigenvec"
echo "======================================"
echo "  END STEP 7 — Output: ${OUT}"
echo "======================================"


#!/bin/bash
# scripts/08_final.sh

IN="data/step7_homogeneous"
OUT="data/population_QC_final"
GWAS="data/gwas_sumstats.txt"
PHENO="data/phenotype.txt"

echo "======================================"
echo "  STEP 8 — ALIGNMENT + PHENOTYPE PREP"
echo "======================================"

# ── Extract SNPs from Summary Statistics ───────────────────────
awk 'NR>1 {print $2}' ${GWAS} | sort -u > /tmp/snps_gwas.txt
echo "SNPs in summary statistics: $(wc -l < /tmp/snps_gwas.txt)"

plink --bfile ${IN} \
      --extract /tmp/snps_gwas.txt \
      --make-bed \
      --out data/step8_matched \
      --silent
echo "Overlapping SNPs: $(wc -l < data/step8_matched.bim)"

# ── Allele Verification + Ambiguous SNP Removal in R ──────────────────
Rscript - <<RSCRIPT
bim  <- read.table("data/step8_matched.bim", header=FALSE,
                    col.names=c("CHR","SNP","cM","BP","A1","A2"))
gwas <- read.table("${GWAS}", header=TRUE, sep="\t")

# Merge BIM and GWAS (adjust column names to match your sumstats)
# Expected columns: SNP_ID, EFFECT_ALLELE, OTHER_ALLELE
merged <- merge(bim, gwas, by.x="SNP", by.y="SNP_ID")
cat(sprintf("SNPs after BIM/GWAS merge: %d\n", nrow(merged)))

# Palindromic SNP Detection (A/T and C/G)
ambiguous <- merged[
  (merged\$A1=="A" & merged\$A2=="T") |
  (merged\$A1=="T" & merged\$A2=="A") |
  (merged\$A1=="C" & merged\$A2=="G") |
  (merged\$A1=="G" & merged\$A2=="C"), ]
cat(sprintf("Palindromic SNPs excluded: %d\n", nrow(ambiguous)))

# Retain non-palindromic SNPs
snps_ok <- merged[!merged\$SNP %in% ambiguous\$SNP, "SNP"]
write.table(snps_ok, "data/snps_aligned_ok.txt",
            row.names=FALSE, col.names=FALSE, quote=FALSE)
cat(sprintf("SNPs retained: %d\n", length(snps_ok)))
RSCRIPT

plink --bfile data/step8_matched \
      --extract data/snps_alignes_ok.txt \
      --make-bed \
      --out data/step8_aligned \
      --silent

# ── Phenotype QC in R ──────────────────────────────────────
Rscript - <<RSCRIPT
library(ggplot2)

fam   <- read.table("data/step8_aligned.fam", header=FALSE,
                    col.names=c("FID","IID","PID","MID","SEX","PHENO"))
pheno <- read.table("${PHENO}", header=TRUE)

cat(sprintf("Individuals in .fam   : %d\n", nrow(fam)))
cat(sprintf("Individuals in .pheno : %d\n", nrow(pheno)))

# Intersection
common <- pheno[pheno\$IID %in% fam\$IID, ]
cat(sprintf("Common individuals    : %d\n", nrow(common)))
cat(sprintf("Missing values        : %d\n", sum(is.na(common\$phenotype))))

# Remove missing phenotypes
common <- common[!is.na(common\$phenotype), ]

# Inverse Normal Transformation (for continuous phenotypes)
is_continuous <- length(unique(common\$phenotype)) > 2
if(is_continuous) {
  common\$PHENO_FINAL <- qnorm(
    (rank(common\$phenotype, na.last="keep") - 0.5) /
    sum(!is.na(common\$phenotype))
  )
  cat("Continuous phenotype detected — applying INT transformation\n")
  p <- ggplot(common, aes(x=PHENO_FINAL)) +
    geom_histogram(bins=60, fill="#534AB7", color="white", linewidth=0.2) +
    labs(title="Phenotype Distribution After INT Transformation",
         x="Transformed Value (INT)", y="Frequency") +
    theme_minimal()
  ggsave("plots/phenotype_INT.png", p, width=8, height=5, dpi=150)
} else {
  common\$PHENO_FINAL <- common\$phenotype
  cat("Binary phenotype detected\n")
  print(table(common\$PHENO_FINAL))
}

write.table(common[, c("FID","IID","PHENO_FINAL")],
            "data/phenotype_final.txt",
            row.names=FALSE, quote=FALSE, sep="\t")
cat("Final phenotype saved: data/phenotype_final.txt\n")
RSCRIPT

# ── Final LD Pruning ──────────────────────────────────────────
plink --bfile data/step8_aligned \
      --indep-pairwise 200 50 0.25 \
      --out stats/prune_final \
      --silent

plink --bfile data/step8_aligned \
      --extract stats/prune_final.prune.in \
      --make-bed \
      --out ${OUT} \
      --silent

echo "======================================"
echo "  END STEP 8 — Output: ${OUT}"
echo "======================================"

#!/bin/bash
# scripts/09_report.sh

echo ""
echo "============================================="
echo "        COMPLETE QC REPORT — SUMMARY"
echo "============================================="
echo ""
printf "%-40s %12s %12s\n" "Step" "Individuals" "SNPs"
printf "%-40s %12s %12s\n" "----" "-----------" "----"
printf "%-40s %12s %12s\n" "Initial Data" \
  "$(wc -l < data/population.fam)" \
  "$(wc -l < data/population.bim)"
printf "%-40s %12s %12s\n" "Post SNP QC (MAF/Geno/HWE)" \
  "$(wc -l < data/step2_snp_qc.fam)" \
  "$(wc -l < data/step2_snp_qc.bim)"
printf "%-40s %12s %12s\n" "Post Sample Call Rate (MIND)" \
  "$(wc -l < data/step3_mind_qc.fam)" \
  "$(wc -l < data/step3_mind_qc.bim)"
printf "%-40s %12s %12s\n" "Post Sex Check" \
  "$(wc -l < data/step4_sex_qc.fam)" \
  "$(wc -l < data/step4_sex_qc.bim)"
printf "%-40s %12s %12s\n" "Post Heterozygosity" \
  "$(wc -l < data/step5_het_qc.fam)" \
  "$(wc -l < data/step5_het_qc.bim)"
printf "%-40s %12s %12s\n" "Post Relatedness (IBD)" \
  "$(wc -l < data/step6_unrelated.fam)" \
  "$(wc -l < data/step6_unrelated.bim)"
printf "%-40s %12s %12s\n" "Post PCA (Ancestry Outliers)" \
  "$(wc -l < data/step7_homogeneous.fam)" \
  "$(wc -l < data/step7_homogeneous.bim)"
printf "%-40s %12s %12s\n" "Post GWAS Alignment" \
  "$(wc -l < data/step8_aligned.fam)" \
  "$(wc -l < data/step8_aligned.bim)"
printf "%-40s %12s %12s\n" "FINAL (Post LD Pruning)" \
  "$(wc -l < data/population_QC_final.fam)" \
  "$(wc -l < data/population_QC_final.bim)"
echo ""
echo "--- Ready for PRS Calculation ---"
echo "Genotypes    : data/population_QC_final.bed/.bim/.fam"
echo "Phenotype    : data/phenotype_final.txt"
echo "Covariates   : covariables/pca_final.eigenvec (PC1-PC20)"
echo "Logs         : logs/"
echo "Plots        : plots/"
echo "============================================="
