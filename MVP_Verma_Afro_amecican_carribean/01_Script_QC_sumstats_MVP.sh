#!/bin/bash
# =============================================================
# SCRIPT 1 — QUALITY CONTROL: MVP SUMMARY STATISTICS
# Study  : Verma A, 2024 — VA Million Veteran Program
# Trait  : Systolic Blood Pressure (SBP)
# Pop    : African American / Afro-Caribbean (N=119,334)
# File   : GCST90476399.h.tsv
# =============================================================

BASE_MVP="/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma_A"
SUMSTATS_RAW="${BASE_MVP}/summurystats/GCST90476399.h.tsv"
OUT_DIR="${BASE_MVP}/QC_sumstats"
LOGS_DIR="${BASE_MVP}/logs"

mkdir -p ${OUT_DIR} ${LOGS_DIR}

echo "============================================================="
echo "  SCRIPT 1 — QC MVP SUMMARY STATISTICS"
echo "  $(date)"
echo "============================================================="

echo ""
echo "--- Input file ---"
echo "File : ${SUMSTATS_RAW}"
echo "Total lines (including header): $(wc -l < ${SUMSTATS_RAW})"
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
import sys

f = "/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma_A/summurystats/GCST90476399.h.tsv"

with open(f) as fh:
    header = fh.readline().strip().split('\t')
    lines  = [l.strip().split('\t') for l in fh if l.strip()]

print(f"Total SNPs          : {len(lines)}")
print(f"Number of columns   : {len(header)}")

# Column indices
idx_chr  = header.index('chromosome')
idx_bp   = header.index('base_pair_location')
idx_ea   = header.index('effect_allele')
idx_oa   = header.index('other_allele')
idx_beta = header.index('beta')
idx_se   = header.index('standard_error')
idx_freq = header.index('effect_allele_frequency')
idx_p    = header.index('p_value')
idx_rsid = header.index('rsid')

print(f"\nKey column indices:")
print(f"  chromosome              : col {idx_chr+1}")
print(f"  base_pair_location      : col {idx_bp+1}")
print(f"  effect_allele           : col {idx_ea+1}")
print(f"  other_allele            : col {idx_oa+1}")
print(f"  beta                    : col {idx_beta+1}")
print(f"  standard_error          : col {idx_se+1}")
print(f"  effect_allele_frequency : col {idx_freq+1}")
print(f"  p_value                 : col {idx_p+1}")
print(f"  rsid                    : col {idx_rsid+1}")

# Missing values on key columns
na_beta = sum(1 for l in lines if len(l)>idx_beta and l[idx_beta] in ('NA','','nan'))
na_p    = sum(1 for l in lines if len(l)>idx_p    and l[idx_p]    in ('NA','','nan'))
na_se   = sum(1 for l in lines if len(l)>idx_se   and l[idx_se]   in ('NA','','nan'))
na_freq = sum(1 for l in lines if len(l)>idx_freq and l[idx_freq] in ('NA','','nan'))
na_rsid = sum(1 for l in lines if len(l)>idx_rsid and l[idx_rsid] in ('NA','','nan','.'))

print(f"\nMissing values:")
print(f"  NA on beta              : {na_beta}")
print(f"  NA on standard_error    : {na_se}")
print(f"  NA on p_value           : {na_p}")
print(f"  NA on effect_allele_freq: {na_freq}")
print(f"  NA on rsid              : {na_rsid}")

# Chromosomes
chroms = {}
for l in lines:
    if len(l) > idx_chr:
        c = l[idx_chr]
        chroms[c] = chroms.get(c,0) + 1
print(f"\nChromosomes present: {sorted(chroms.keys(), key=lambda x: (len(x),x))[:5]} ...")
print(f"Total chromosomes  : {len(chroms)}")
PYEOF

# =============================================================
# STEP 2 — REMOVE MISSING VALUES (NA on beta, SE, p-value)
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 2 — REMOVE MISSING VALUES"
echo "  Keep: beta != NA | SE != NA | p_value != NA"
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
# STEP 3 — MAF FILTER (MAF >= 0.01)
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 3 — MINOR ALLELE FREQUENCY FILTER (MAF >= 0.01)"
echo "============================================================="

awk -F'\t' '
NR==1 {print; next}
$7 != "NA" && $7 != "" &&
$7+0 >= 0.01 && $7+0 <= 0.99 {print}
' ${OUT_DIR}/step2_no_na.txt > ${OUT_DIR}/step3_maf.txt

SNP_BEFORE=$(($(wc -l < ${OUT_DIR}/step2_no_na.txt) - 1))
SNP_AFTER=$(($(wc -l < ${OUT_DIR}/step3_maf.txt) - 1))
echo "SNPs before : ${SNP_BEFORE}"
echo "SNPs after  : ${SNP_AFTER}"
echo "SNPs removed (MAF < 0.01 or > 0.99): $((SNP_BEFORE - SNP_AFTER))"

# =============================================================
# STEP 4 — BETA AND SE SANITY CHECK
# Exclude: SE=0 | |beta|>10 | SE>10
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 4 — BETA AND SE SANITY CHECK"
echo "  Exclude: SE=0 | |beta|>10 | SE>10"
echo "============================================================="

awk -F'\t' '
NR==1 {print; next}
{
    beta = $5+0; se = $6+0
    if (se > 0 && se <= 10 && beta >= -10 && beta <= 10) print
}
' ${OUT_DIR}/step3_maf.txt > ${OUT_DIR}/step4_beta_se.txt

SNP_BEFORE=$(($(wc -l < ${OUT_DIR}/step3_maf.txt) - 1))
SNP_AFTER=$(($(wc -l < ${OUT_DIR}/step4_beta_se.txt) - 1))
echo "SNPs before : ${SNP_BEFORE}"
echo "SNPs after  : ${SNP_AFTER}"
echo "SNPs removed: $((SNP_BEFORE - SNP_AFTER))"

# Beta statistics
echo ""
echo "--- Beta distribution ---"
awk -F'\t' 'NR>1 {print $5}' ${OUT_DIR}/step4_beta_se.txt | \
python3 - <<EOF
import sys, math
vals = [float(x) for x in sys.stdin if x.strip() not in ('NA','')]
n   = len(vals)
moy = sum(vals)/n
sd  = math.sqrt(sum((v-moy)**2 for v in vals)/(n-1))
vals.sort()
print(f"N       : {n}")
print(f"Min     : {min(vals):.6f}")
print(f"Median  : {vals[n//2]:.6f}")
print(f"Mean    : {moy:.6f}")
print(f"Max     : {max(vals):.6f}")
print(f"SD      : {sd:.6f}")
EOF

# =============================================================
# STEP 5 — REMOVE DUPLICATE SNPs
# Keep the one with the smallest p-value per rsid
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 5 — REMOVE DUPLICATE SNPs (keep best p-value)"
echo "============================================================="

cat > /tmp/dedup_mvp.py << 'PYEOF'
import sys

in_file  = sys.argv[1]
out_file = sys.argv[2]

seen    = {}
dup_cnt = 0

with open(in_file) as f:
    header = f.readline()
    cols   = header.strip().split('\t')
    idx_id = cols.index('rsid')
    idx_p  = cols.index('p_value')

    for l in f:
        parts = l.strip().split('\t')
        if len(parts) <= max(idx_id, idx_p):
            continue
        snp_id = parts[idx_id]
        try:
            pval = float(parts[idx_p])
        except ValueError:
            pval = 1.0

        if snp_id not in seen:
            seen[snp_id] = (pval, l)
        else:
            dup_cnt += 1
            if pval < seen[snp_id][0]:
                seen[snp_id] = (pval, l)

with open(out_file, 'w') as out:
    out.write(header)
    for snp_id, (pval, l) in seen.items():
        out.write(l)

print(f"Unique SNPs     : {len(seen)}")
print(f"Duplicates removed: {dup_cnt}")
PYEOF

python3 /tmp/dedup_mvp.py \
    ${OUT_DIR}/step4_beta_se.txt \
    ${OUT_DIR}/step5_dedup.txt

# =============================================================
# STEP 6 — REMOVE PALINDROMIC SNPs (A/T and C/G with MAF 0.4-0.6)
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 6 — REMOVE AMBIGUOUS PALINDROMIC SNPs"
echo "  Exclude A/T and C/G SNPs with MAF between 0.40 and 0.60"
echo "============================================================="

cat > /tmp/filter_palindromic_mvp.py << 'PYEOF'
import sys

in_file  = sys.argv[1]
out_file = sys.argv[2]

palindromes = {('A','T'),('T','A'),('C','G'),('G','C')}
n_excl = 0; n_kept_pal = 0; n_kept = 0

with open(in_file) as f, open(out_file, 'w') as out:
    header = f.readline()
    out.write(header)
    cols   = header.strip().split('\t')
    idx_ea = cols.index('effect_allele')
    idx_oa = cols.index('other_allele')
    idx_af = cols.index('effect_allele_frequency')

    for l in f:
        parts = l.strip().split('\t')
        if len(parts) <= max(idx_ea, idx_oa, idx_af):
            continue
        ea  = parts[idx_ea].upper()
        oa  = parts[idx_oa].upper()
        try:
            af = float(parts[idx_af])
        except ValueError:
            af = 0.5
        maf = min(af, 1-af)

        if (ea, oa) in palindromes:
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

python3 /tmp/filter_palindromic_mvp.py \
    ${OUT_DIR}/step5_dedup.txt \
    ${OUT_DIR}/step6_no_palindromic.txt

# =============================================================
# STEP 7 — REFORMAT FOR PRSice-2
# Output columns: SNP  A1  A2  BETA  SE  P  FREQ
# SNP = rsid (directly usable with .bim if rsIDs present)
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 7 — REFORMAT FOR PRSice-2"
echo "  Columns: SNP  A1  A2  BETA  SE  P  FREQ"
echo "============================================================="

python3 - <<'PYEOF'
in_file  = "/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma_A/QC_sumstats/step6_no_palindromic.txt"
out_file = "/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma_A/QC_sumstats/MVP_SBP_AFR_QC_final.txt"

with open(in_file) as f, open(out_file, 'w') as out:
    header = f.readline().strip().split('\t')
    idx_rsid= header.index('rsid')
    idx_ea  = header.index('effect_allele')
    idx_oa  = header.index('other_allele')
    idx_beta= header.index('beta')
    idx_se  = header.index('standard_error')
    idx_p   = header.index('p_value')
    idx_freq= header.index('effect_allele_frequency')

    out.write("SNP\tA1\tA2\tBETA\tSE\tP\tFREQ\n")

    n = 0
    for l in f:
        parts = l.strip().split('\t')
        if len(parts) <= max(idx_rsid,idx_ea,idx_oa,idx_beta,idx_se,idx_p,idx_freq):
            continue
        rsid = parts[idx_rsid]
        if rsid in ('NA','','.',None):
            continue
        out.write(f"{rsid}\t{parts[idx_ea]}\t{parts[idx_oa]}\t"
                  f"{parts[idx_beta]}\t{parts[idx_se]}\t"
                  f"{parts[idx_p]}\t{parts[idx_freq]}\n")
        n += 1

print(f"SNPs written to final file: {n}")
print(f"Output: {out_file}")
PYEOF

# =============================================================
# FINAL QC REPORT
# =============================================================
echo ""
echo "============================================================="
echo "  FINAL QC REPORT — MVP SUMMARY STATISTICS"
echo "============================================================="
echo ""
printf "%-45s %12s\n" "Step" "SNPs"
printf "%-45s %12s\n" "-------------------------------------------" "----------"
printf "%-45s %12s\n" "Raw input (GCST90476399.h.tsv)" \
    "$(($(wc -l < ${SUMSTATS_RAW}) - 1))"
printf "%-45s %12s\n" "After removing NA (beta/SE/p)" \
    "$(($(wc -l < ${OUT_DIR}/step2_no_na.txt) - 1))"
printf "%-45s %12s\n" "After MAF filter (>= 0.01)" \
    "$(($(wc -l < ${OUT_DIR}/step3_maf.txt) - 1))"
printf "%-45s %12s\n" "After beta/SE sanity check" \
    "$(($(wc -l < ${OUT_DIR}/step4_beta_se.txt) - 1))"
printf "%-45s %12s\n" "After duplicate removal" \
    "$(($(wc -l < ${OUT_DIR}/step5_dedup.txt) - 1))"
printf "%-45s %12s\n" "After palindromic SNP removal" \
    "$(($(wc -l < ${OUT_DIR}/step6_no_palindromic.txt) - 1))"
printf "%-45s %12s\n" "FINAL (formatted for PRSice-2)" \
    "$(($(wc -l < ${OUT_DIR}/MVP_SBP_AFR_QC_final.txt) - 1))"
echo ""
echo "Final file: ${OUT_DIR}/MVP_SBP_AFR_QC_final.txt"
echo ""
echo "--- Preview of final file ---"
head -4 ${OUT_DIR}/MVP_SBP_AFR_QC_final.txt
echo ""
echo "============================================================="
echo "  END SCRIPT 1 — $(date)"
echo "============================================================="
