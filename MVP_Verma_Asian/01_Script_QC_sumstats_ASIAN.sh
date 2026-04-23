#!/bin/bash
# =============================================================
# SCRIPT 1 — QUALITY CONTROL: MVP SUMMARY STATISTICS
# Study  : Verma A, 2024 — VA Million Veteran Program
# Trait  : Systolic Blood Pressure (SBP)
# Pop    : East Asian (N=6,422)
# File   : GCST90479482.h.tsv
# =============================================================

BASE="/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma/MVP_Verma_Asian"
SUMSTATS_RAW="${BASE}/summerystats/GCST90479482.h.tsv"
OUT_DIR="${BASE}/QC_sumstats"
LOGS_DIR="${BASE}/logs"

mkdir -p ${OUT_DIR} ${LOGS_DIR}

echo "============================================================="
echo "  SCRIPT 1 — QC MVP SUMMARY STATISTICS"
echo "  Population : East Asian (N=6,422)"
echo "  $(date)"
echo "============================================================="

echo ""
echo "--- Input file ---"
echo "File      : ${SUMSTATS_RAW}"
echo "Total SNPs: $(($(wc -l < ${SUMSTATS_RAW}) - 1))"

echo ""
echo "--- Column structure ---"
head -1 ${SUMSTATS_RAW} | tr '\t' '\n' | nl

echo ""
echo "--- First 3 data lines ---"
head -4 ${SUMSTATS_RAW} | tail -3

# =============================================================
# STEP 1 — INITIAL INSPECTION
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 1 — INITIAL INSPECTION"
echo "============================================================="

python3 - <<'PYEOF'
f = ("/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma"
     "/MVP_Verma_Asian/summerystats/GCST90479482.h.tsv")

with open(f) as fh:
    header = fh.readline().strip().split('\t')
    lines  = [l.strip().split('\t') for l in fh if l.strip()]

print(f"Total SNPs        : {len(lines)}")
print(f"Number of columns : {len(header)}")

idx_beta = header.index('beta')
idx_se   = header.index('standard_error')
idx_p    = header.index('p_value')
idx_freq = header.index('effect_allele_frequency')
idx_rsid = header.index('rsid')
idx_chr  = header.index('chromosome')
idx_ea   = header.index('effect_allele')
idx_oa   = header.index('other_allele')

# Missing values
na_beta = sum(1 for l in lines
    if len(l)>idx_beta and l[idx_beta] in ('NA','','nan'))
na_p    = sum(1 for l in lines
    if len(l)>idx_p    and l[idx_p]    in ('NA','','nan'))
na_se   = sum(1 for l in lines
    if len(l)>idx_se   and l[idx_se]   in ('NA','','nan'))
na_rsid = sum(1 for l in lines
    if len(l)>idx_rsid and l[idx_rsid] in ('NA','','nan','.'))

print(f"\nMissing values:")
print(f"  NA on beta                    : {na_beta}")
print(f"  NA on standard_error          : {na_se}")
print(f"  NA on p_value                 : {na_p}")
print(f"  NA on rsid                    : {na_rsid}")

# Detect indels (allele length > 1)
n_indel = sum(1 for l in lines
    if len(l) > max(idx_ea, idx_oa)
    and (len(l[idx_ea]) > 1 or len(l[idx_oa]) > 1))
print(f"\nIndels detected (allele length > 1): {n_indel}")
print(f"  => Will be excluded (PRSice-2 requires SNPs only)")

# Chromosomes
chroms = {}
for l in lines:
    if len(l) > idx_chr:
        c = l[idx_chr]
        chroms[c] = chroms.get(c, 0) + 1
print(f"\nChromosomes: "
      f"{sorted(set(chroms.keys()), key=lambda x:(len(x),x))}")

# p-value distribution
pvals = []
for l in lines:
    if len(l) > idx_p and l[idx_p] not in ('NA','','nan'):
        try: pvals.append(float(l[idx_p]))
        except: pass
print(f"\nP-value distribution:")
print(f"  p < 5e-8  (GWAS significant): "
      f"{sum(1 for p in pvals if p < 5e-8)}")
print(f"  p < 1e-5  (suggestive)      : "
      f"{sum(1 for p in pvals if p < 1e-5)}")
print(f"  p < 0.05  (nominal)         : "
      f"{sum(1 for p in pvals if p < 0.05)}")
print(f"  Total with valid p-value    : {len(pvals)}")

# Sample size
n_vals = set()
idx_n  = header.index('n')
for l in lines:
    if len(l) > idx_n and l[idx_n] not in ('NA',''):
        n_vals.add(l[idx_n])
print(f"\nSample sizes present: {list(n_vals)[:5]}")
PYEOF

# =============================================================
# STEP 2 — REMOVE MISSING VALUES (beta / SE / p_value)
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 2 — REMOVE MISSING VALUES (beta / SE / p_value)"
echo "============================================================="

awk -F'\t' '
NR==1 {print; next}
$5 != "NA" && $5 != "" &&
$6 != "NA" && $6 != "" &&
$8 != "NA" && $8 != "" {print}
' ${SUMSTATS_RAW} > ${OUT_DIR}/step2_no_na.txt

SNP_BEFORE=$(($(wc -l < ${SUMSTATS_RAW}) - 1))
SNP_AFTER=$(($(wc -l < ${OUT_DIR}/step2_no_na.txt) - 1))
echo "SNPs before : ${SNP_BEFORE}"
echo "SNPs after  : ${SNP_AFTER}"
echo "SNPs removed: $((SNP_BEFORE - SNP_AFTER))"

# =============================================================
# STEP 3 — REMOVE INDELS
# Keep only SNPs: allele must be single nucleotide (A/T/C/G)
# Indels like C/CA or ins/del are excluded
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 3 — REMOVE INDELS"
echo "  Keep only single-nucleotide variants (A/T/C/G)"
echo "  Exclude multi-nucleotide alleles (insertions/deletions)"
echo "============================================================="

awk -F'\t' '
NR==1 {print; next}
{
    ea = toupper($3); oa = toupper($4)
    if (length(ea)==1 && length(oa)==1 &&
        ea ~ /^[ATCG]$/ && oa ~ /^[ATCG]$/) print
}
' ${OUT_DIR}/step2_no_na.txt > ${OUT_DIR}/step3_snps_only.txt

SNP_BEFORE=$(($(wc -l < ${OUT_DIR}/step2_no_na.txt) - 1))
SNP_AFTER=$(($(wc -l < ${OUT_DIR}/step3_snps_only.txt) - 1))
echo "SNPs before : ${SNP_BEFORE}"
echo "SNPs after  : ${SNP_AFTER}"
echo "SNPs removed: $((SNP_BEFORE - SNP_AFTER)) (indels excluded)"

# =============================================================
# STEP 4 — MAF FILTER (>= 0.01)
# Note: N=6,422 → MAF threshold especially important
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 4 — MAF FILTER (effect_allele_frequency >= 0.01)"
echo "  Note: N=6,422 — small sample → conservative MAF threshold"
echo "============================================================="

awk -F'\t' '
NR==1 {print; next}
$7 != "NA" && $7 != "" &&
$7+0 >= 0.01 && $7+0 <= 0.99 {print}
' ${OUT_DIR}/step3_snps_only.txt > ${OUT_DIR}/step4_maf.txt

SNP_BEFORE=$(($(wc -l < ${OUT_DIR}/step3_snps_only.txt) - 1))
SNP_AFTER=$(($(wc -l < ${OUT_DIR}/step4_maf.txt) - 1))
echo "SNPs before : ${SNP_BEFORE}"
echo "SNPs after  : ${SNP_AFTER}"
echo "SNPs removed: $((SNP_BEFORE - SNP_AFTER)) (MAF < 0.01 or > 0.99)"

# =============================================================
# STEP 5 — BETA AND SE SANITY CHECK
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 5 — BETA AND SE SANITY CHECK"
echo "  Exclude: SE=0 | |beta|>10 | SE>10"
echo "============================================================="

awk -F'\t' '
NR==1 {print; next}
{
    beta = $5+0; se = $6+0
    if (se > 0 && se <= 10 &&
        beta >= -10 && beta <= 10) print
}
' ${OUT_DIR}/step4_maf.txt > ${OUT_DIR}/step5_beta_se.txt

SNP_BEFORE=$(($(wc -l < ${OUT_DIR}/step4_maf.txt) - 1))
SNP_AFTER=$(($(wc -l < ${OUT_DIR}/step5_beta_se.txt) - 1))
echo "SNPs before : ${SNP_BEFORE}"
echo "SNPs after  : ${SNP_AFTER}"
echo "SNPs removed: $((SNP_BEFORE - SNP_AFTER)) (aberrant beta/SE)"

echo ""
echo "--- Beta distribution ---"
awk -F'\t' 'NR>1 {print $5}' ${OUT_DIR}/step5_beta_se.txt | \
python3 - <<EOF
import sys, math
vals = [float(x) for x in sys.stdin
        if x.strip() not in ('NA','')]
n    = len(vals); moy = sum(vals)/n
sd   = math.sqrt(sum((v-moy)**2 for v in vals)/(n-1))
vals.sort()
print(f"N       : {n}")
print(f"Min     : {min(vals):.6f}")
print(f"Median  : {vals[n//2]:.6f}")
print(f"Mean    : {moy:.6f}")
print(f"Max     : {max(vals):.6f}")
print(f"SD      : {sd:.6f}")
EOF

# =============================================================
# STEP 6 — REMOVE DUPLICATE SNPs (keep best p-value per rsid)
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 6 — REMOVE DUPLICATE SNPs (keep lowest p-value)"
echo "============================================================="

cat > /tmp/dedup_asian.py << 'PYEOF'
import sys

in_file  = sys.argv[1]
out_file = sys.argv[2]

seen = {}; dup = 0

with open(in_file) as f:
    header = f.readline()
    cols   = header.strip().split('\t')
    idx_id = cols.index('rsid')
    idx_p  = cols.index('p_value')

    for l in f:
        parts  = l.strip().split('\t')
        if len(parts) <= max(idx_id, idx_p): continue
        snp_id = parts[idx_id]
        try:    pval = float(parts[idx_p])
        except: pval = 1.0

        if snp_id not in seen:
            seen[snp_id] = (pval, l)
        else:
            dup += 1
            if pval < seen[snp_id][0]:
                seen[snp_id] = (pval, l)

with open(out_file, 'w') as out:
    out.write(header)
    for _, (_, l) in seen.items():
        out.write(l)

print(f"Unique SNPs        : {len(seen)}")
print(f"Duplicates removed : {dup}")
PYEOF

python3 /tmp/dedup_asian.py \
    ${OUT_DIR}/step5_beta_se.txt \
    ${OUT_DIR}/step6_dedup.txt

SNP_BEFORE=$(($(wc -l < ${OUT_DIR}/step5_beta_se.txt) - 1))
SNP_AFTER=$(($(wc -l < ${OUT_DIR}/step6_dedup.txt) - 1))
echo "SNPs before : ${SNP_BEFORE}"
echo "SNPs after  : ${SNP_AFTER}"

# =============================================================
# STEP 7 — REMOVE AMBIGUOUS PALINDROMIC SNPs
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 7 — REMOVE AMBIGUOUS PALINDROMIC SNPs"
echo "  Exclude A/T and C/G with MAF between 0.40 and 0.60"
echo "============================================================="

cat > /tmp/filter_pal_asian.py << 'PYEOF'
import sys

in_file  = sys.argv[1]
out_file = sys.argv[2]

pal    = {('A','T'),('T','A'),('C','G'),('G','C')}
n_excl = 0; n_kept_pal = 0; n_kept = 0

with open(in_file) as f, open(out_file, 'w') as out:
    header = f.readline()
    out.write(header)
    cols   = header.strip().split('\t')
    idx_ea = cols.index('effect_allele')
    idx_oa = cols.index('other_allele')
    idx_af = cols.index('effect_allele_frequency')

    for l in f:
        p = l.strip().split('\t')
        if len(p) <= max(idx_ea, idx_oa, idx_af): continue
        ea  = p[idx_ea].upper()
        oa  = p[idx_oa].upper()
        try:    af = float(p[idx_af])
        except: af = 0.5
        maf = min(af, 1-af)

        if (ea, oa) in pal:
            if maf >= 0.40:
                n_excl += 1
                continue
            else:
                n_kept_pal += 1

        n_kept += 1
        out.write(l)

print(f"Palindromic SNPs excluded (MAF 0.40-0.60): {n_excl}")
print(f"Palindromic SNPs kept    (MAF < 0.40)    : {n_kept_pal}")
print(f"Total SNPs retained                      : {n_kept}")
PYEOF

python3 /tmp/filter_pal_asian.py \
    ${OUT_DIR}/step6_dedup.txt \
    ${OUT_DIR}/step7_no_palindromic.txt

SNP_BEFORE=$(($(wc -l < ${OUT_DIR}/step6_dedup.txt) - 1))
SNP_AFTER=$(($(wc -l < ${OUT_DIR}/step7_no_palindromic.txt) - 1))
echo "SNPs before : ${SNP_BEFORE}"
echo "SNPs after  : ${SNP_AFTER}"

# =============================================================
# STEP 8 — REFORMAT FOR PRSice-2
# Output columns: SNP  A1  A2  BETA  SE  P  FREQ
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 8 — REFORMAT FOR PRSice-2"
echo "  Output columns: SNP  A1  A2  BETA  SE  P  FREQ"
echo "============================================================="

python3 - <<'PYEOF'
in_file  = ("/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma"
            "/MVP_Verma_Asian/QC_sumstats/step7_no_palindromic.txt")
out_file = ("/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma"
            "/MVP_Verma_Asian/QC_sumstats"
            "/MVP_SBP_ASIAN_QC_final.txt")

with open(in_file) as f, open(out_file, 'w') as out:
    cols     = f.readline().strip().split('\t')
    idx_rsid = cols.index('rsid')
    idx_ea   = cols.index('effect_allele')
    idx_oa   = cols.index('other_allele')
    idx_beta = cols.index('beta')
    idx_se   = cols.index('standard_error')
    idx_p    = cols.index('p_value')
    idx_freq = cols.index('effect_allele_frequency')

    out.write("SNP\tA1\tA2\tBETA\tSE\tP\tFREQ\n")
    n = 0
    for l in f:
        p = l.strip().split('\t')
        needed = [idx_rsid,idx_ea,idx_oa,
                  idx_beta,idx_se,idx_p,idx_freq]
        if len(p) <= max(needed): continue
        rsid = p[idx_rsid]
        if rsid in ('NA', '', '.'): continue
        out.write(f"{rsid}\t{p[idx_ea]}\t{p[idx_oa]}\t"
                  f"{p[idx_beta]}\t{p[idx_se]}\t"
                  f"{p[idx_p]}\t{p[idx_freq]}\n")
        n += 1

print(f"SNPs written to final QC file : {n}")
print(f"Output : {out_file}")
PYEOF

# =============================================================
# FINAL QC REPORT
# =============================================================
echo ""
echo "============================================================="
echo "  FINAL QC REPORT — MVP EAST ASIAN SUMMARY STATISTICS"
echo "============================================================="
echo ""
printf "%-50s %12s\n" "Step" "SNPs"
printf "%-50s %12s\n" \
    "------------------------------------------------" "----------"
printf "%-50s %12s\n" "Raw input (GCST90479482.h.tsv)" \
    "$(($(wc -l < ${SUMSTATS_RAW}) - 1))"
printf "%-50s %12s\n" "After NA removal (beta/SE/p)" \
    "$(($(wc -l < ${OUT_DIR}/step2_no_na.txt) - 1))"
printf "%-50s %12s\n" "After indel removal (SNPs only)" \
    "$(($(wc -l < ${OUT_DIR}/step3_snps_only.txt) - 1))"
printf "%-50s %12s\n" "After MAF filter (>= 0.01)" \
    "$(($(wc -l < ${OUT_DIR}/step4_maf.txt) - 1))"
printf "%-50s %12s\n" "After beta/SE sanity check" \
    "$(($(wc -l < ${OUT_DIR}/step5_beta_se.txt) - 1))"
printf "%-50s %12s\n" "After duplicate removal" \
    "$(($(wc -l < ${OUT_DIR}/step6_dedup.txt) - 1))"
printf "%-50s %12s\n" "After palindromic SNP removal" \
    "$(($(wc -l < ${OUT_DIR}/step7_no_palindromic.txt) - 1))"
printf "%-50s %12s\n" "FINAL (formatted for PRSice-2)" \
    "$(($(wc -l < ${OUT_DIR}/MVP_SBP_ASIAN_QC_final.txt) - 1))"

echo ""
echo "Final file : ${OUT_DIR}/MVP_SBP_ASIAN_QC_final.txt"
echo ""
echo "--- Preview of final file ---"
head -4 ${OUT_DIR}/MVP_SBP_ASIAN_QC_final.txt
echo ""
echo "============================================================="
echo "  END SCRIPT 1 — $(date)"
echo "============================================================="
