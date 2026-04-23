#!/bin/bash
# =============================================================
# SCRIPT 2 — PRS COMPUTATION WITH PRSice-2
# Study  : Verma A, 2024 — VA Million Veteran Program
# Trait  : Systolic Blood Pressure (SBP)
# Pop    : African American / Afro-Caribbean (N=119,334)
# =============================================================

module load plink

BASE_MVP="/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma_A"
TARGET="/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA/population_QC_final"
SUMSTATS="${BASE_MVP}/QC_sumstats/MVP_SBP_AFR_QC_final.txt"
PHENO="/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA/phenotype_final.txt"
COV_RAW="/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA/covariables/pca_final.eigenvec"
COV="${BASE_MVP}/covariables_PC10.txt"
TOOLS="/home/ouedraogo/SUPERVISED_PROJECT/tools"
PRS_OUT="${BASE_MVP}/PRS_results"
HARM_FILE="${BASE_MVP}/QC_sumstats/MVP_SBP_AFR_harmonised.txt"
LOGS="${BASE_MVP}/logs"

mkdir -p ${PRS_OUT} ${LOGS}

echo "============================================================="
echo "  SCRIPT 2 — PRS COMPUTATION (MVP — Verma 2024)"
echo "  $(date)"
echo "============================================================="

# =============================================================
# STEP 1 — VERIFY INPUT FILES
# =============================================================
echo ""
echo "--- Input files verification ---"
for f in "${TARGET}.bed" "${TARGET}.bim" "${TARGET}.fam" \
          "${SUMSTATS}" "${PHENO}" "${COV_RAW}"; do
    if [ -f "${f}" ]; then
        echo "OK      : ${f}"
    else
        echo "MISSING : ${f}"
    fi
done

echo ""
echo "Individuals in .fam       : $(wc -l < ${TARGET}.fam)"
echo "Variants in .bim          : $(wc -l < ${TARGET}.bim)"
echo "SNPs in final sumstats    : $(($(wc -l < ${SUMSTATS}) - 1))"
echo "Individuals in phenotype  : $(($(wc -l < ${PHENO}) - 1))"

# =============================================================
# STEP 2 — PREPARE COVARIATE FILE (PC1-PC10)
# =============================================================
echo ""
echo "--- Preparing covariate file (PC1-PC10) ---"

awk '{print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12}' \
    ${COV_RAW} > ${COV}

echo "Covariate file : ${COV}"
echo "Individuals    : $(wc -l < ${COV})"

# =============================================================
# STEP 3 — SNP ID HARMONISATION
# MVP uses rsID → check if .bim also uses rsID
# If .bim uses h3a_* format → match via CHR:BP
# =============================================================
echo ""
echo "--- Checking SNP ID format in .bim ---"
echo "First 5 SNP IDs in .bim:"
awk '{print $2}' ${TARGET}.bim | head -5

echo ""
echo "First 5 SNP IDs in MVP sumstats:"
awk 'NR>1 {print $1}' ${SUMSTATS} | head -5

# Harmonise: match rsID from sumstats to .bim
# Strategy 1: direct rsID match
# Strategy 2: if no rsID in .bim, match via CHR:BP

echo ""
echo "--- Running SNP ID harmonisation ---"

cat > /tmp/harmonise_mvp.py << 'PYEOF'
import sys

bim_file      = sys.argv[1]
sumstats_file = sys.argv[2]
out_file      = sys.argv[3]

complement = {'A':'T','T':'A','C':'G','G':'C'}

# Read .bim — build two dictionaries:
# 1. rsid -> bim info (if .bim has rsIDs)
# 2. CHR:BP -> bim info (fallback)
print("Reading .bim file...")
bim_by_rsid = {}
bim_by_pos  = {}

with open(bim_file) as f:
    for l in f:
        p = l.strip().split()
        if len(p) < 6: continue
        chrom  = p[0]
        snp_id = p[1]
        bp     = p[3]
        a1     = p[4].upper()
        a2     = p[5].upper()
        info   = {'snp_id': snp_id, 'a1': a1, 'a2': a2}

        # If SNP ID looks like rsID
        if snp_id.startswith('rs'):
            bim_by_rsid[snp_id] = info

        # Always index by CHR:BP as fallback
        cle = f"{chrom}:{bp}"
        bim_by_pos[cle] = info

print(f"Variants in .bim         : {len(bim_by_pos)}")
print(f"rsID-format variants     : {len(bim_by_rsid)}")

# Read and harmonise sumstats
print("Reading and harmonising sumstats...")

n_total    = 0
n_rsid_hit = 0
n_pos_hit  = 0
n_no_match = 0
n_ambig    = 0
n_allele   = 0

with open(sumstats_file) as fi, open(out_file, 'w') as fo:
    header = fi.readline().strip().split('\t')
    idx_snp  = header.index('SNP')
    idx_a1   = header.index('A1')
    idx_a2   = header.index('A2')
    idx_beta = header.index('BETA')
    idx_se   = header.index('SE')
    idx_p    = header.index('P')
    idx_freq = header.index('FREQ')

    fo.write("SNP\tA1\tA2\tBETA\tSE\tP\tFREQ\n")

    for l in fi:
        l = l.strip()
        if not l: continue
        parts = l.split('\t')
        if len(parts) < 7: continue

        n_total += 1
        rsid = parts[idx_snp]
        a1g  = parts[idx_a1].upper()
        a2g  = parts[idx_a2].upper()
        beta = parts[idx_beta]
        se   = parts[idx_se]
        pval = parts[idx_p]
        freq = parts[idx_freq]

        # Strategy 1: direct rsID match
        bim_info = None
        if rsid in bim_by_rsid:
            bim_info   = bim_by_rsid[rsid]
            n_rsid_hit += 1

        if bim_info is None:
            n_no_match += 1
            continue

        snp_id_bim = bim_info['snp_id']
        a1_bim     = bim_info['a1']
        a2_bim     = bim_info['a2']

        # Check allele compatibility
        ag = frozenset([a1g, a2g])
        ab = frozenset([a1_bim, a2_bim])
        ac = frozenset([complement.get(a,a) for a in ag])

        # Exclude ambiguous palindromic
        if ag in [frozenset(['A','T']), frozenset(['C','G'])]:
            n_ambig += 1
            continue

        if ag == ab:
            a1_out = a1g; a2_out = a2g
        elif ac == ab:
            a1_out = complement.get(a1g, a1g)
            a2_out = complement.get(a2g, a2g)
        else:
            n_allele += 1
            continue

        fo.write(f"{snp_id_bim}\t{a1_out}\t{a2_out}\t"
                 f"{beta}\t{se}\t{pval}\t{freq}\n")

print(f"\nTotal SNPs in sumstats           : {n_total}")
print(f"Matched via rsID                 : {n_rsid_hit}")
print(f"No match in .bim                 : {n_no_match}")
print(f"Palindromic excluded             : {n_ambig}")
print(f"Incompatible alleles excluded    : {n_allele}")
matched = n_rsid_hit - n_ambig - n_allele
print(f"Successfully harmonised SNPs     : {matched}")
PYEOF

python3 /tmp/harmonise_mvp.py \
    ${TARGET}.bim \
    ${SUMSTATS} \
    ${HARM_FILE}

if [ ! -f ${HARM_FILE} ]; then
    echo "ERROR: harmonisation failed"
    exit 1
fi

N_HARM=$(($(wc -l < ${HARM_FILE}) - 1))
echo ""
echo "Harmonised SNPs: ${N_HARM}"

if [ "${N_HARM}" -eq 0 ]; then
    echo "ERROR: 0 SNPs harmonised"
    echo "The .bim may not contain rsIDs — checking..."
    echo "Sample .bim IDs:"
    awk '{print $2}' ${TARGET}.bim | head -20
    echo ""
    echo "If .bim uses h3a_* format, CHR:BP matching will be needed"
    echo "Check Script 1 output for variant_id column (CHR:POS format)"
    exit 1
fi

echo ""
echo "--- Preview of harmonised file ---"
head -4 ${HARM_FILE}

# =============================================================
# STEP 4 — CROSS-CHECK INDIVIDUALS
# =============================================================
echo ""
echo "--- Cross-checking individuals across files ---"

python3 - <<PYEOF
fam_file = "${TARGET}.fam"
phe_file = "${PHENO}"
cov_file = "${COV}"

with open(fam_file) as f:
    fam = set(l.split()[1] for l in f if l.strip())
with open(phe_file) as f:
    next(f)
    phe = set(l.split()[1] for l in f if l.strip())
with open(cov_file) as f:
    cov = set(l.split()[1] for l in f if l.strip())

common = fam & phe & cov
print(f"Individuals in .fam          : {len(fam)}")
print(f"Individuals in phenotype     : {len(phe)}")
print(f"Individuals in covariates    : {len(cov)}")
print(f"Common to all 3 files        : {len(common)}")
print(f"=> PRSice-2 will use {len(common)} individuals")
PYEOF

# =============================================================
# STEP 5 — RUN PRSice-2
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 5 — RUNNING PRSice-2"
echo "============================================================="

echo ""
echo "Parameters:"
echo "  Target    : ${TARGET}"
echo "  Base      : ${HARM_FILE}"
echo "  Phenotype : ${PHENO}"
echo "  Covariates: ${COV}"
echo "  Output    : ${PRS_OUT}/MVP_SBP_PRS"
echo ""

${TOOLS}/PRSice_linux \
    --base ${HARM_FILE} \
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
    --out ${PRS_OUT}/MVP_SBP_PRS \
    --thread 8 \
    --seed 12345

# =============================================================
# STEP 6 — RESULTS SUMMARY
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 6 — RESULTS SUMMARY"
echo "============================================================="

echo ""
echo "--- Output files ---"
ls -lh ${PRS_OUT}/MVP_SBP_PRS* 2>/dev/null

echo ""
if [ -f ${PRS_OUT}/MVP_SBP_PRS.summary ]; then
    echo "--- PRSice-2 summary ---"
    cat ${PRS_OUT}/MVP_SBP_PRS.summary
else
    echo "WARNING: .summary file not found — check log"
fi

echo ""
if [ -f ${PRS_OUT}/MVP_SBP_PRS.best ]; then
    echo "--- First 5 individual PRS scores ---"
    head -6 ${PRS_OUT}/MVP_SBP_PRS.best
    echo ""
    echo "Total individuals with PRS: $(($(wc -l < ${PRS_OUT}/MVP_SBP_PRS.best) - 1))"
fi

echo ""
echo "============================================================="
echo "  END SCRIPT 2 — $(date)"
echo "============================================================="
