#!/bin/bash
# =============================================================
# SCRIPT 3 — FIGURES GENERATION (8 individual PDF files)
# Study  : Verma A, 2024 — VA Million Veteran Program
# Trait  : Systolic Blood Pressure (SBP)
# Pop    : East Asian (N=6,422)
# Output : 8 separate PDF files, one per figure
# =============================================================

module load R/4.5.1

BASE="/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma/MVP_Verma_Asian"
TARGET_BASE="/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA"
PRS_DIR="${BASE}/PRS_results"
ANALYSIS_DIR="${BASE}/analysis"
PLOTS_DIR="${BASE}/plots"

mkdir -p ${ANALYSIS_DIR} ${PLOTS_DIR} ~/R_libs

echo "============================================================="
echo "  SCRIPT 3 — FIGURES GENERATION (MVP EAST ASIAN)"
echo "  Output format : 8 individual PDF files"
echo "  $(date)"
echo "============================================================="

# =============================================================
# STEP 1 — STANDARDISE PRS + DECILES + ASSOCIATION
# =============================================================
echo ""
echo "--- Step 1: Computing standardised PRS, deciles, association ---"

python3 - <<'PYEOF'
import math

base = "/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma/MVP_Verma_Asian"
tbase= "/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA"

prs_file   = f"{base}/PRS_results/MVP_SBP_ASIAN_PRS.best"
pheno_file = f"{tbase}/phenotype_final.txt"
cov_file   = f"{tbase}/covariables/covariables_PC10.txt"
std_out    = f"{base}/analysis/PRS_standardised.txt"
dec_out    = f"{base}/analysis/decile_results.txt"
assoc_out  = f"{base}/analysis/association_results.txt"

# Read PRS
prs_data = {}
with open(prs_file) as f:
    f.readline()
    for l in f:
        p = l.strip().split()
        if len(p) >= 4:
            prs_data[p[1]] = float(p[3])

# Read phenotype
pheno_data = {}
with open(pheno_file) as f:
    f.readline()
    for l in f:
        p = l.strip().split()
        if len(p) >= 3:
            try: pheno_data[p[1]] = float(p[2])
            except: pass

# Standardise
vals = list(prs_data.values())
n   = len(vals); moy = sum(vals)/n
sd  = math.sqrt(sum((v-moy)**2 for v in vals)/(n-1))
print(f"PRS — N:{n}  Mean:{moy:.6f}  SD:{sd:.6f}")

with open(std_out, 'w') as f:
    f.write("FID\tIID\tPRS\tPRS_std\n")
    for iid, prs in prs_data.items():
        f.write(f"{iid}\t{iid}\t{prs:.8f}\t{(prs-moy)/sd:.8f}\n")
print(f"Standardised PRS : {std_out}")

# Deciles
common = sorted(
    [(prs_data[i], pheno_data[i], i)
     for i in set(prs_data) & set(pheno_data)],
    key=lambda x: x[0])
nc = len(common)
print(f"Individuals for analysis : {nc}")

with open(dec_out, 'w') as f:
    f.write("Decile\tN\tPRS_std_mean\t"
            "SBP_mean\tSBP_SD\tSBP_min\tSBP_max\n")
    ds = nc // 10
    for d in range(10):
        s   = d*ds; e = (d+1)*ds if d < 9 else nc
        sub = common[s:e]
        prs_v = [(v-moy)/sd for v,_,_ in sub]
        sbp_v = [s2 for _,s2,_ in sub]
        nd    = len(sub)
        pm    = sum(prs_v)/nd; sm = sum(sbp_v)/nd
        ssd   = math.sqrt(
            sum((v-sm)**2 for v in sbp_v)/(nd-1))
        f.write(f"{d+1}\t{nd}\t{pm:.6f}\t{sm:.4f}\t"
                f"{ssd:.4f}\t{min(sbp_v):.1f}\t"
                f"{max(sbp_v):.1f}\n")
print(f"Decile results : {dec_out}")

# Association
prs_std = {iid:(prs_data[iid]-moy)/sd for iid in prs_data}
cov_data = {}
with open(cov_file) as f:
    for l in f:
        p = l.strip().split()
        if len(p) >= 12:
            cov_data[p[1]] = [float(p[i]) for i in range(2,12)]

ids = list(set(prs_std) & set(pheno_data) & set(cov_data))
print(f"Individuals for association : {len(ids)}")

X  = [[1.0, prs_std[i]] + cov_data[i] for i in ids]
y  = [pheno_data[i] for i in ids]
pn = len(X[0])

def mm(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B)))
             for j in range(len(B[0]))]
            for i in range(len(A))]
def tr(A):
    return [[A[j][i] for j in range(len(A))]
            for i in range(len(A[0]))]
def inv(A):
    n2=len(A)
    M=[r[:]+[1.0 if i==j else 0.0 for j in range(n2)]
       for i,r in enumerate(A)]
    for c in range(n2):
        pv=next((r for r in range(c,n2)
                 if abs(M[r][c])>1e-12),None)
        if pv is None: raise ValueError("Singular")
        M[c],M[pv]=M[pv],M[c]
        fc=M[c][c]; M[c]=[v/fc for v in M[c]]
        for r in range(n2):
            if r!=c:
                f2=M[r][c]
                M[r]=[M[r][k]-f2*M[c][k]
                      for k in range(2*n2)]
    return [[M[i][n2+j] for j in range(n2)]
            for i in range(n2)]

Xt=tr(X); XtX=mm(Xt,X); Xty=mm(Xt,[[v] for v in y])
bv=[b[0] for b in mm(inv(XtX),Xty)]
yh=[sum(X[i][j]*bv[j] for j in range(pn))
    for i in range(len(ids))]
res=[y[i]-yh[i] for i in range(len(ids))]
SSr=sum(r**2 for r in res); ym=sum(y)/len(y)
R2=1-SSr/sum((v-ym)**2 for v in y)
sig2=SSr/(len(ids)-pn); XI=inv(XtX)
SEv=[math.sqrt(sig2*XI[j][j]) for j in range(pn)]

def tp(t):
    z=abs(t)
    if z>10: return 0.0
    return min(1.0, 2*math.exp(-0.717*z-0.416*z*z))

vn = ['Intercept','PRS_std']+[f'PC{i}' for i in range(1,11)]
print(f"\nAssociation: N={len(ids)} "
      f"R²={R2:.6f} ({R2*100:.3f}%)")
print(f"{'Variable':<15} {'Beta':>10} {'SE':>8} "
      f"{'t':>7} {'p':>10}")
print("-"*52)
with open(assoc_out, 'w') as f:
    f.write("Variable\tBeta\tSE\tt_stat\tp_value\n")
    for j in range(pn):
        t  = bv[j]/SEv[j] if SEv[j]>0 else 0
        pv = tp(t)
        mk = ("***" if pv<0.001 else
              "**"  if pv<0.01  else
              "*"   if pv<0.05  else "")
        print(f"{vn[j]:<15} {bv[j]:>10.4f} {SEv[j]:>8.4f} "
              f"{t:>7.3f} {pv:>10.6f} {mk}")
        f.write(f"{vn[j]}\t{bv[j]:.6f}\t{SEv[j]:.6f}\t"
                f"{t:.6f}\t{pv:.6f}\n")
    f.write(f"R2\t{R2:.6f}\nN\t{len(ids)}\n")
PYEOF

# =============================================================
# STEP 2 — GENERATE 8 PDF FIGURES WITH R
# One PDF file per figure
# =============================================================
echo ""
echo "--- Step 2: Generating 8 individual PDF files with R ---"

Rscript - <<RSCRIPT

.libPaths(c("~/R_libs", .libPaths()))
library(ggplot2); library(scales)

plots_dir   <- "${PLOTS_DIR}"
prs_file    <- "${ANALYSIS_DIR}/PRS_standardised.txt"
pheno_file  <- "${TARGET_BASE}/phenotype_final.txt"
dec_file    <- "${ANALYSIS_DIR}/decile_results.txt"
prsice_file <- "${PRS_DIR}/MVP_SBP_ASIAN_PRS.prsice"
pca_file    <- "${TARGET_BASE}/covariables/pca_final.eigenvec"
eval_file   <- "${TARGET_BASE}/covariables/pca_final.eigenval"
assoc_file  <- "${ANALYSIS_DIR}/association_results.txt"

pop_label   <- "East Asian (N=6,422)"
study_label <- "MVP Verma 2024 — SBP"

# ── PDF save function (no X11 needed) ────────────────────────
save_pdf <- function(p, fn, w=10, h=7) {
  tryCatch({
    pdf(fn, width=w, height=h)
    print(p)
    dev.off()
    cat(sprintf("  Saved PDF: %s\n", basename(fn)))
  }, error=function(e) {
    cat(sprintf("  ERROR saving %s: %s\n", basename(fn), e\$message))
  })
}

# ── Common publication theme ──────────────────────────────────
th <- theme_minimal(base_size=13) +
  theme(
    plot.title    = element_text(face="bold", size=14,
                                 hjust=0.5, margin=margin(b=6)),
    plot.subtitle = element_text(size=11, hjust=0.5,
                                 color="grey50",
                                 margin=margin(b=12)),
    plot.caption  = element_text(size=9, color="grey60",
                                 hjust=1, margin=margin(t=10)),
    axis.title    = element_text(size=12),
    axis.text     = element_text(size=11),
    panel.grid.minor  = element_blank(),
    panel.grid.major  = element_line(color="grey92",
                                     linewidth=0.4),
    plot.background   = element_rect(fill="white", color=NA),
    panel.background  = element_rect(fill="white", color=NA),
    plot.margin       = margin(20, 25, 15, 20),
    legend.text       = element_text(size=10),
    legend.title      = element_text(size=11)
  )

# ── Read data files ───────────────────────────────────────────
cat("Reading data files...\n")
prs    <- read.table(prs_file,  header=TRUE, sep="\t")
pheno  <- read.table(pheno_file,header=TRUE, sep="\t")
dec    <- read.table(dec_file,  header=TRUE, sep="\t")
pca    <- read.table(pca_file,  header=FALSE)
colnames(pca) <- c("FID","IID", paste0("PC",1:20))
merged <- merge(prs, pheno, by="IID")
cat(sprintf("Individuals for plots: %d\n", nrow(merged)))

prsice <- tryCatch(
  read.table(prsice_file, header=TRUE, sep="\t"),
  error=function(e) read.table(prsice_file, header=TRUE))
prsice\$Threshold <- as.numeric(as.character(prsice\$Threshold))
prsice\$R2        <- as.numeric(as.character(prsice\$R2))
prsice\$Num_SNP   <- as.numeric(as.character(prsice\$Num_SNP))
prsice <- prsice[!is.na(prsice\$R2) & !is.na(prsice\$Threshold),]
bi <- which.max(prsice\$R2)

# ══════════════════════════════════════════════════════════════
# PDF 1 — PRS distribution histogram
# ══════════════════════════════════════════════════════════════
cat("PDF 1: PRS distribution...\n")
p1 <- ggplot(prs, aes(x=PRS_std)) +
  geom_histogram(aes(y=after_stat(density)), bins=45,
    fill="#378ADD", color="white",
    linewidth=0.15, alpha=0.82) +
  stat_function(fun=dnorm,
    args=list(mean=mean(prs\$PRS_std),
              sd=sd(prs\$PRS_std)),
    color="#E24B4A", linewidth=1.1,
    linetype="dashed") +
  geom_vline(xintercept=0, linetype="dotted",
    color="grey40", linewidth=0.8) +
  annotate("label",
    x=quantile(prs\$PRS_std, 0.80),
    y=max(density(prs\$PRS_std)\$y)*0.85,
    label=sprintf("N = %d\nMean = 0\nSD = 1", nrow(prs)),
    hjust=0, size=4, fill="white",
    label.size=0.3, color="grey30") +
  labs(
    title    = "Distribution of Polygenic Risk Scores",
    subtitle = paste0("Standardised PRS — ", study_label,
                      " | ", pop_label),
    x        = "Standardised PRS (Z-score)",
    y        = "Density",
    caption  = "Red dashed line: theoretical normal distribution"
  ) + th
save_pdf(p1,
  file.path(plots_dir,"01_PRS_distribution.pdf"), 10, 7)

# ══════════════════════════════════════════════════════════════
# PDF 2 — R² by p-value threshold
# ══════════════════════════════════════════════════════════════
cat("PDF 2: R2 by threshold...\n")
p2 <- ggplot(prsice, aes(x=Threshold, y=R2*100)) +
  geom_area(fill="#378ADD", alpha=0.12) +
  geom_line(color="#378ADD", linewidth=0.9) +
  geom_point(color="#378ADD", size=1.8, alpha=0.6) +
  geom_point(data=prsice[bi,],
    aes(x=Threshold, y=R2*100),
    color="#E24B4A", size=5, shape=18) +
  geom_vline(xintercept=prsice\$Threshold[bi],
    linetype="dashed", color="#E24B4A",
    linewidth=0.8, alpha=0.6) +
  annotate("label",
    x=prsice\$Threshold[bi]*3,
    y=prsice\$R2[bi]*100*0.80,
    label=sprintf("Best threshold\np = %.2e\nR² = %.3f%%\nSNPs = %d",
      prsice\$Threshold[bi], prsice\$R2[bi]*100,
      prsice\$Num_SNP[bi]),
    hjust=0, size=3.8, color="#E24B4A",
    fill="white", label.size=0.3) +
  scale_x_log10(labels=label_scientific()) +
  scale_y_continuous(
    labels=function(x) paste0(round(x,3),"%")) +
  labs(
    title    = "PRS Predictive Performance by P-value Threshold",
    subtitle = paste0(study_label, " | ", pop_label),
    x        = "P-value threshold (log scale)",
    y        = "R² (%)",
    caption  = "Red diamond: best threshold selected by PRSice-2"
  ) + th
save_pdf(p2,
  file.path(plots_dir,"02_R2_by_threshold.pdf"), 11, 7)

# ══════════════════════════════════════════════════════════════
# PDF 3 — Scatter PRS vs SBP
# ══════════════════════════════════════════════════════════════
cat("PDF 3: Scatter PRS vs SBP...\n")
lm_fit <- lm(SBP~PRS_std, data=merged)
r2_v   <- summary(lm_fit)\$r.squared
pval_v <- summary(lm_fit)\$coefficients[2,4]
beta_v <- coef(lm_fit)[2]
p3 <- ggplot(merged, aes(x=PRS_std, y=SBP)) +
  geom_point(alpha=0.25, size=1.5,
    color="#378ADD") +
  geom_smooth(method="lm", formula=y~x,
    color="#E24B4A", fill="#E24B4A",
    alpha=0.15, linewidth=1.1, se=TRUE) +
  annotate("label",
    x=min(merged\$PRS_std, na.rm=TRUE)+0.3,
    y=max(merged\$SBP, na.rm=TRUE)*0.97,
    label=sprintf(
      "β = %.3f mmHg/SD\nR² = %.4f (%.3f%%)\np = %.4f",
      beta_v, r2_v, r2_v*100, pval_v),
    hjust=0, vjust=1, size=3.8,
    fill="white", label.size=0.3,
    color="grey30", fontface="italic") +
  labs(
    title    = "Association between PRS and Systolic Blood Pressure",
    subtitle = sprintf("N = %d | %s | %s",
                       nrow(merged), study_label, pop_label),
    x        = "Standardised PRS (Z-score)",
    y        = "Systolic Blood Pressure (mmHg)",
    caption  = paste0("Each point = one individual",
                      " | Red line: OLS regression + 95% CI")
  ) + th
save_pdf(p3,
  file.path(plots_dir,"03_PRS_vs_SBP_scatter.pdf"), 10, 8)

# ══════════════════════════════════════════════════════════════
# PDF 4 — Mean SBP by PRS decile
# ══════════════════════════════════════════════════════════════
cat("PDF 4: SBP by decile...\n")
dec\$Decile  <- factor(dec\$Decile, 1:10, paste0("D",1:10))
dec\$SBP_SE <- dec\$SBP_SD / sqrt(dec\$N)
sbp_all     <- mean(merged\$SBP, na.rm=TRUE)
cols_d      <- colorRampPalette(
  c("#85B7EB","#378ADD","#F09595","#E24B4A"))(10)
p4 <- ggplot(dec, aes(x=Decile, y=SBP_mean, fill=Decile)) +
  geom_col(width=0.72, alpha=0.9,
    show.legend=FALSE,
    color="white", linewidth=0.3) +
  geom_errorbar(
    aes(ymin=SBP_mean-SBP_SE,
        ymax=SBP_mean+SBP_SE),
    width=0.30, linewidth=0.8,
    color="grey35") +
  geom_text(aes(label=round(SBP_mean,1)),
    vjust=-0.9, size=3.2,
    color="grey30", fontface="bold") +
  geom_hline(yintercept=sbp_all,
    linetype="dashed", color="grey50",
    linewidth=0.9) +
  annotate("text",
    x=0.55, y=sbp_all+0.8,
    label=sprintf("Cohort mean: %.1f mmHg", sbp_all),
    hjust=0, size=3.5, color="grey45") +
  scale_fill_manual(values=cols_d) +
  coord_cartesian(
    ylim=c(round(min(dec\$SBP_mean)-4),
           round(max(dec\$SBP_mean)+4))) +
  labs(
    title    = "Mean Systolic Blood Pressure by PRS Decile",
    subtitle = paste0(study_label, " | ", pop_label,
      " | D1 = lowest PRS, D10 = highest PRS"),
    x        = "PRS Decile",
    y        = "Mean Systolic Blood Pressure (mmHg)",
    caption  = sprintf(
      "Error bars = SEM | D10 vs D1: %.1f vs %.1f mmHg (Δ=%+.1f mmHg)",
      dec\$SBP_mean[10], dec\$SBP_mean[1],
      dec\$SBP_mean[10]-dec\$SBP_mean[1])
  ) + th +
  theme(axis.text.x=element_text(face="bold", size=11))
save_pdf(p4,
  file.path(plots_dir,"04_SBP_by_decile.pdf"), 12, 7)

# ══════════════════════════════════════════════════════════════
# PDF 5 — PCA PC1 vs PC2
# ══════════════════════════════════════════════════════════════
cat("PDF 5: PCA...\n")
eigenval <- read.table(eval_file, header=FALSE)\$V1
pct_var  <- round(eigenval/sum(eigenval)*100, 2)
p5 <- ggplot(pca, aes(x=PC1, y=PC2)) +
  geom_point(alpha=0.35, size=1.8,
    color="#378ADD") +
  stat_ellipse(color="#E24B4A", linewidth=1.0,
    linetype="dashed", level=0.95) +
  stat_ellipse(color="#1D9E75", linewidth=0.7,
    linetype="dotted", level=0.50) +
  labs(
    title    = "Population Structure — Principal Component Analysis",
    subtitle = sprintf(
      "Target: Nanoro cohort (Burkina Faso) | N = %d after QC",
      nrow(pca)),
    x        = sprintf("PC1 (%.2f%% variance explained)",
                        pct_var[1]),
    y        = sprintf("PC2 (%.2f%% variance explained)",
                        pct_var[2]),
    caption  = paste0("Red dashed: 95% confidence ellipse",
                      " | Green dotted: 50% confidence ellipse")
  ) + th
save_pdf(p5,
  file.path(plots_dir,"05_PCA_PC1_PC2.pdf"), 9, 8)

# ══════════════════════════════════════════════════════════════
# PDF 6 — Forest plot
# ══════════════════════════════════════════════════════════════
cat("PDF 6: Forest plot...\n")
assoc <- read.table(assoc_file, header=TRUE, sep="\t")
assoc <- assoc[!is.na(assoc\$Beta) &
               !assoc\$Variable %in% c("R2","N"),]
assoc\$Beta    <- as.numeric(assoc\$Beta)
assoc\$SE      <- as.numeric(assoc\$SE)
assoc\$p_value <- as.numeric(assoc\$p_value)
assoc\$CI_lo   <- assoc\$Beta - 1.96*assoc\$SE
assoc\$CI_hi   <- assoc\$Beta + 1.96*assoc\$SE
assoc\$Sig     <- ifelse(assoc\$p_value < 0.05,
                         "p < 0.05", "p >= 0.05")
assoc\$stars   <- ifelse(assoc\$p_value < 0.001, "***",
                  ifelse(assoc\$p_value < 0.01,  "**",
                  ifelse(assoc\$p_value < 0.05,  "*", "")))
assoc_p <- assoc[assoc\$Variable != "Intercept",]
assoc_p\$Variable <- factor(
  assoc_p\$Variable,
  levels=rev(assoc_p\$Variable))
p6 <- ggplot(assoc_p,
             aes(x=Beta, y=Variable, color=Sig)) +
  geom_vline(xintercept=0,
    linetype="dashed", color="grey50",
    linewidth=0.9) +
  geom_errorbarh(aes(xmin=CI_lo, xmax=CI_hi),
    height=0.35, linewidth=0.9) +
  geom_point(
    aes(size=Variable=="PRS_std"),
    shape=18) +
  geom_text(aes(x=CI_hi, label=stars),
    hjust=-0.3, size=5,
    color="#E24B4A", show.legend=FALSE) +
  scale_color_manual(
    values=c("p < 0.05"  ="#E24B4A",
             "p >= 0.05" ="#888780")) +
  scale_size_manual(
    values=c("TRUE"=6, "FALSE"=3.5),
    guide="none") +
  labs(
    title    = "Association of PRS and Covariates with SBP",
    subtitle = paste0("Model: SBP ~ PRS_std + PC1-PC10 | ",
                      study_label, " | ", pop_label),
    x        = "Regression coefficient (mmHg per unit)",
    y        = "",
    color    = "Significance",
    caption  = paste0("Error bars = 95% CI",
                      " | *** p<0.001  ** p<0.01  * p<0.05",
                      " | PRS_std shown as large diamond")
  ) + th +
  theme(legend.position="bottom")
save_pdf(p6,
  file.path(plots_dir,"06_Forest_plot.pdf"), 11, 8)

# ══════════════════════════════════════════════════════════════
# PDF 7 — Number of SNPs by threshold
# ══════════════════════════════════════════════════════════════
cat("PDF 7: SNPs by threshold...\n")
p7 <- ggplot(prsice, aes(x=Threshold, y=Num_SNP)) +
  geom_area(fill="#1D9E75", alpha=0.12) +
  geom_line(color="#1D9E75", linewidth=0.9) +
  geom_point(color="#1D9E75", size=1.8, alpha=0.6) +
  geom_point(data=prsice[bi,],
    aes(x=Threshold, y=Num_SNP),
    color="#E24B4A", size=5, shape=18) +
  geom_vline(xintercept=prsice\$Threshold[bi],
    linetype="dashed", color="#E24B4A",
    linewidth=0.8, alpha=0.6) +
  annotate("label",
    x=prsice\$Threshold[bi]*3,
    y=max(prsice\$Num_SNP, na.rm=TRUE)*0.70,
    label=sprintf("Best threshold\np = %.2e\n%d SNPs",
      prsice\$Threshold[bi],
      prsice\$Num_SNP[bi]),
    hjust=0, size=3.8, color="#E24B4A",
    fill="white", label.size=0.3) +
  scale_x_log10(labels=label_scientific()) +
  scale_y_continuous(labels=label_comma()) +
  labs(
    title    = "Number of SNPs Included by P-value Threshold",
    subtitle = paste0(study_label, " | ", pop_label),
    x        = "P-value threshold (log scale)",
    y        = "Number of SNPs in PRS",
    caption  = "Red diamond: best threshold selected by PRSice-2"
  ) + th
save_pdf(p7,
  file.path(plots_dir,"07_SNPs_by_threshold.pdf"), 11, 7)

# ══════════════════════════════════════════════════════════════
# PDF 8 — SBP distribution by quintile (violin + boxplot)
# ══════════════════════════════════════════════════════════════
cat("PDF 8: Quantile violin+boxplot...\n")
merged\$quintile <- cut(merged\$PRS_std,
  breaks=quantile(merged\$PRS_std,
                  probs=seq(0,1,0.2), na.rm=TRUE),
  labels=c("Q1\n(lowest 20%)", "Q2",
           "Q3\n(middle 20%)", "Q4",
           "Q5\n(highest 20%)"),
  include.lowest=TRUE)
cols_q <- c("#85B7EB","#5DCAA5",
            "#EF9F27","#F0997B","#E24B4A")
p8 <- ggplot(
  merged[!is.na(merged\$quintile),],
  aes(x=quintile, y=SBP, fill=quintile)) +
  geom_violin(alpha=0.35, color=NA,
    show.legend=FALSE) +
  geom_boxplot(width=0.26, alpha=0.85,
    outlier.size=0.9, outlier.alpha=0.4,
    show.legend=FALSE, color="grey30") +
  geom_hline(yintercept=mean(merged\$SBP, na.rm=TRUE),
    linetype="dashed", color="grey50",
    linewidth=0.9) +
  annotate("text",
    x=0.6,
    y=mean(merged\$SBP, na.rm=TRUE)+1.5,
    label=sprintf("Cohort mean: %.1f mmHg",
                  mean(merged\$SBP, na.rm=TRUE)),
    hjust=0, size=3.5, color="grey45") +
  stat_summary(fun=mean, geom="point",
    shape=23, size=3.5,
    fill="white", color="grey20",
    show.legend=FALSE) +
  scale_fill_manual(values=cols_q) +
  labs(
    title    = "SBP Distribution by PRS Quintile",
    subtitle = sprintf(
      "N = %d | %s | %s | White diamond = mean",
      sum(!is.na(merged\$quintile)),
      study_label, pop_label),
    x        = "PRS Quintile",
    y        = "Systolic Blood Pressure (mmHg)",
    caption  = paste0(
      "Violin = full distribution | ",
      "Box = interquartile range | ",
      "Diamond = group mean")
  ) + th +
  theme(axis.text.x=element_text(size=10,
                                  lineheight=1.3))
save_pdf(p8,
  file.path(plots_dir,"08_Quantile_violin.pdf"), 11, 8)

# ── Final summary ─────────────────────────────────────────────
cat("\n=== PDF FILES GENERATED ===\n")
files <- list.files(plots_dir, pattern="\\.pdf\$")
for (fn in files) {
  sz <- file.size(file.path(plots_dir, fn))
  cat(sprintf("  %-40s %.0f KB\n", fn, sz/1024))
}
cat(sprintf("Total: %d PDF files in %s\n",
            length(files), plots_dir))

RSCRIPT

# =============================================================
# FINAL OUTPUT SUMMARY
# =============================================================
echo ""
echo "--- All output files in ${BASE} ---"
echo ""
echo "QC sumstats:"
ls -lh ${BASE}/QC_sumstats/*.txt 2>/dev/null
echo ""
echo "Final target data:"
ls -lh ${BASE}/population_QC_final_ASIAN.* 2>/dev/null
echo ""
echo "PRS results:"
ls -lh ${PRS_DIR}/MVP_SBP_ASIAN_PRS* 2>/dev/null
echo ""
echo "Analysis:"
ls -lh ${ANALYSIS_DIR}/*.txt 2>/dev/null
echo ""
echo "PDF plots:"
ls -lh ${PLOTS_DIR}/*.pdf 2>/dev/null

echo ""
echo "============================================================="
echo "  END SCRIPT 3 — $(date)"
echo "============================================================="
