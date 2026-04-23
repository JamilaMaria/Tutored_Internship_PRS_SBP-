#!/bin/bash
# Script_PRSice2_SBP
# Polygenic Risk Score Calculation — Systolic Blood Pressure
# Target Population: Nanoro (Burkina Faso) — AFR

module load plink

BASE="/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA"
GWAS_DIR="/home/ouedraogo/SUPERVISED_PROJECT/GWAS_base_data/Gurdasani_D/QC"
TOOLS="/home/ouedraogo/SUPERVISED_PROJECT/tools"
OUT_DIR="/home/ouedraogo/SUPERVISED_PROJECT/PRS_RESULTS"

TARGET="${BASE}/population_QC_final"
SUMSTATS_RAW="${GWAS_DIR}/SBP_Gurdasani2019_AFR_QC_final.txt"
SUMSTATS_HARM="${BASE}/sumstats_harmonised.txt"
PHENO="${BASE}/phenotype_final.txt"
COV="${BASE}/covariables/covariables_PC10.txt"
OUT="${OUT_DIR}/SBP_PRS"

mkdir -p ${OUT_DIR}

echo "================================================="
echo "  PRSice-2 PIPELINE — SBP Gurdasani 2019 AFR"
echo "  $(date)"
echo "================================================="

# ═════════════════════════════════════════════════════
# STEP 1 — INPUT FILE VERIFICATION
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  STEP 1 — FILE VERIFICATION"
echo "================================================="

for f in "${TARGET}.bed" "${TARGET}.bim" "${TARGET}.fam" \
          "${PHENO}" "${COV}"; do
    if [ -f "${f}" ]; then
        echo "OK      : ${f}"
    else
        echo "MISSING : ${f}"
    fi
done

echo ""
echo "Individuals in .fam        : $(wc -l < ${TARGET}.fam)"
echo "SNPs in .bim               : $(wc -l < ${TARGET}.bim)"
echo "Individuals in phenotype   : $(awk 'NR>1' ${PHENO} | wc -l)"
echo "Individuals in covariates  : $(wc -l < ${COV})"

# ═════════════════════════════════════════════════════
# STEP 2 — SNP ID HARMONIZATION
# Matches SNP IDs from .bim (h3a_*, kgp*, rs*)
# with sumstats SNP IDs (CHR:POS:REF:ALT)
# using chromosomal position CHR:BP
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  STEP 2 — SNP ID HARMONIZATION"
echo "================================================="

cat > /tmp/harmonise_ids.py << 'PYEOF'
import sys

bim_file      = sys.argv[1]
sumstats_file = sys.argv[2]
out_file      = sys.argv[3]

# ── Read .bim ──────────────────────────────────────────────
# Columns: CHR  SNP_ID  cM  BP  A1  A2
print("Reading .bim file...")
bim = {}
with open(bim_file) as f:
    for l in f:
        parts = l.strip().split()
        if len(parts) < 6:
            continue
        chrom  = parts[0]
        snp_id = parts[1]
        bp     = parts[3]
        a1_bim = parts[4].upper()
        a2_bim = parts[5].upper()
        key = f"{chrom}:{bp}"
        bim[key] = {
            'snp_id': snp_id,
            'a1': a1_bim,
            'a2': a2_bim
        }

print(f"SNPs in .bim: {len(bim)}")

# ── Read and reformat sumstats ──────────────────────────
print("Reading summary statistics...")

complement = {'A':'T','T':'A','C':'G','G':'C'}

n_total    = 0
n_matched  = 0
n_no_match = 0
n_ambig    = 0
n_allele   = 0

with open(sumstats_file) as f_in, open(out_file, 'w') as f_out:
    header = f_in.readline()
    f_out.write("SNP\tA1\tA2\tBETA\tSE\tP\tFREQ\n")

    for l in f_in:
        l = l.strip()
        if not l:
            continue

        # Accept tab or space as separator
        parts = l.split('\t') if '\t' in l else l.split()
        if len(parts) < 7:
            continue

        n_total  += 1
        snp_gwas  = parts[0]
        a1_gwas   = parts[1].upper()
        a2_gwas   = parts[2].upper()
        beta      = parts[3]
        se        = parts[4]
        pval      = parts[5]
        freq      = parts[6]

        # Extract CHR and POS from CHR:POS:REF:ALT
        snp_parts = snp_gwas.split(':')
        if len(snp_parts) != 4:
            n_no_match += 1
            continue

        chrom_g = snp_parts[0]
        pos_g   = snp_parts[1]
        ref     = snp_parts[2].upper()
        alt     = snp_parts[3].upper()

        # Search in .bim by CHR:BP
        key = f"{chrom_g}:{pos_g}"
        if key not in bim:
            n_no_match += 1
            continue

        bim_info   = bim[key]
        snp_id_bim = bim_info['snp_id']
        a1_bim     = bim_info['a1']
        a2_bim     = bim_info['a2']

        # Check alleles
        alleles_gwas = frozenset([ref, alt])
        alleles_bim  = frozenset([a1_bim, a2_bim])
        alleles_comp = frozenset([complement.get(a,a) for a in alleles_gwas])

        # Exclude palindromic A/T and C/G SNPs
        if alleles_gwas in [frozenset(['A','T']), frozenset(['C','G'])]:
            n_ambig += 1
            continue

        if alleles_gwas == alleles_bim:
            a1_out = alt
            a2_out = ref
        elif alleles_comp == alleles_bim:
            a1_out = complement.get(alt, alt)
            a2_out = complement.get(ref, ref)
        else:
            n_allele += 1
            continue

        n_matched += 1
        f_out.write(f"{snp_id_bim}\t{a1_out}\t{a2_out}\t"
                    f"{beta}\t{se}\t{pval}\t{freq}\n")

print(f"SNPs in sumstats             : {n_total}")
print(f"SNPs with no match           : {n_no_match}")
print(f"Palindromic SNPs excluded     : {n_ambig}")
print(f"Incompatible allele SNPs     : {n_allele}")
print(f"Harmonized SNPs (kept)       : {n_matched}")

if n_matched == 0:
    print("ERROR: no SNPs harmonized")
    sys.exit(1)
PYEOF

python3 /tmp/harmonise_ids.py \
    ${TARGET}.bim \
    ${SUMSTATS_RAW} \
    ${SUMSTATS_HARM}

if [ ! -f ${SUMSTATS_HARM} ]; then
    echo "ERROR: harmonization failed"
    exit 1
fi

N_HARM=$(awk 'NR>1' ${SUMSTATS_HARM} | wc -l)
echo ""
echo "Harmonized SNPs: ${N_HARM}"

if [ "${N_HARM}" -eq 0 ]; then
    echo "ERROR: 0 SNPs harmonized"
    echo "Checking chromosomes in .bim:"
    awk '{print $1}' ${TARGET}.bim | sort -n | uniq -c | head -5
    echo "Checking chromosomes in sumstats:"
    awk 'NR>1 {split($1,a,":"); print a[1]}' ${SUMSTATS_RAW} | \
        sort -n | uniq -c | head -5
    exit 1
fi

echo ""
echo "--- Harmonized sumstats preview ---"
head -4 ${SUMSTATS_HARM}

# ═════════════════════════════════════════════════════
# STEP 3 — CROSS-VERIFICATION OF INDIVIDUALS
# Phenotype / Covariates / .fam must have
# the same individuals
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  STEP 3 — CROSS-VERIFICATION OF INDIVIDUALS"
echo "================================================="

python3 - << 'PYEOF'
fam_file = "/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA/population_QC_final.fam"
phe_file = "/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA/phenotype_final.txt"
cov_file = "/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA/covariables/covariables_PC10.txt"

with open(fam_file) as f:
    fam_iids = set(l.split()[1] for l in f if l.strip())
with open(phe_file) as f:
    next(f)
    phe_iids = set(l.split()[1] for l in f if l.strip())
with open(cov_file) as f:
    cov_iids = set(l.split()[1] for l in f if l.strip())

common = fam_iids & phe_iids & cov_iids
print(f"Individuals in .fam           : {len(fam_iids)}")
print(f"Individuals in phenotype      : {len(phe_iids)}")
print(f"Individuals in covariates     : {len(cov_iids)}")
print(f"Common individuals (3 files)  : {len(common)}")
print(f"=> PRSice-2 will use {len(common)} individuals")

if len(common) == 0:
    print("ERROR: no common individuals between the 3 files")
    import sys
    sys.exit(1)
PYEOF

# ═════════════════════════════════════════════════════
# STEP 4 — PRSice-2 EXECUTION
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  STEP 4 — RUNNING PRSice-2"
echo "================================================="

echo ""
echo "Parameters:"
echo "  Target      : ${TARGET}"
echo "  Sumstats    : ${SUMSTATS_HARM}"
echo "  Phenotype   : ${PHENO}"
echo "  Covariates  : ${COV}"
echo "  Output      : ${OUT}"
echo ""

${TOOLS}/PRSice_linux \
    --base ${SUMSTATS_HARM} \
    --target ${TARGET} \
    --pheno ${PHENO} \
    --pheno-col SBP \
    --cov ${COV} \
    --binary-target F \
    --snp SNP \
    --a1 A1 \
    --a2 A2 \
    --stat BETA \
    --beta \
    --pvalue P \
    --clump-kb 250 \
    --clump-r2 0.1 \
    --clump-p 1 \
    --bar-levels 5e-8,1e-6,1e-5,1e-4,1e-3,0.01,0.05,0.1,0.2,0.5,1 \
    --lower 5e-8 \
    --upper 1 \
    --interval 5e-5 \
    --num-auto 22 \
    --all-score \
    --out ${OUT} \
    --thread 8 \
    --seed 12345

# ═════════════════════════════════════════════════════
# STEP 5 — RESULTS VERIFICATION
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  STEP 5 — RESULTS"
echo "================================================="

echo ""
echo "--- Produced files ---"
ls -lh ${OUT}* 2>/dev/null || echo "No files produced — check the log"

echo ""
if [ -f ${OUT}.summary ]; then
    echo "--- PRSice-2 Summary ---"
    cat ${OUT}.summary
else
    echo "WARNING: .summary file missing"
    echo "Check the log: ${OUT}.log"
fi

echo ""
if [ -f ${OUT}.best ]; then
    echo "--- PRS Scores (First 5 individuals) ---"
    head -6 ${OUT}.best
    echo ""
    echo "Number of individuals with PRS score: $(awk 'NR>1' ${OUT}.best | wc -l)"
else
    echo "WARNING: .best file missing"
fi

echo ""
if [ -f ${OUT}.log ]; then
    echo "--- Last lines of PRSice-2 log ---"
    tail -20 ${OUT}.log
fi

echo ""
echo "================================================="
echo "  END PRSice-2 PIPELINE — $(date)"
echo "================================================="
