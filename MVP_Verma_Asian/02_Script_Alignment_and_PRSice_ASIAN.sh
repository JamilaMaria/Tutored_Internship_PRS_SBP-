#!/bin/bash
# =============================================================
# SCRIPT 2 — STEP 8 TARGET QC ALIGNMENT + PRS COMPUTATION
# Study  : Verma A, 2024 — VA Million Veteran Program
# Trait  : Systolic Blood Pressure (SBP)
# Pop    : East Asian (N=6,422)
#
# STEP 8A : Harmonise MVP ASIAN sumstats with target .bim
#           (rsID match → CHR:BP fallback)
# STEP 8B : Extract harmonised SNPs → population_QC_final_ASIAN
# STEP 8C : Prepare covariates + cross-check individuals
# STEP 8D : Run PRSice-2
# STEP 8E : Results summary
# =============================================================

module load plink

BASE="/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma/MVP_Verma_Asian"
TARGET_BASE="/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA"

TARGET_IN="${TARGET_BASE}/step7_homogeneous"
TARGET_FINAL="${BASE}/population_QC_final_ASIAN"

SUMSTATS_QC="${BASE}/QC_sumstats/MVP_SBP_ASIAN_QC_final.txt"
SUMSTATS_RAW="${BASE}/summerystats/GCST90479482.h.tsv"
SUMSTATS_HARM="${BASE}/QC_sumstats/MVP_SBP_ASIAN_harmonised.txt"

PHENO="${TARGET_BASE}/phenotype_final.txt"
COV_RAW="${TARGET_BASE}/covariables/pca_final.eigenvec"
COV="${BASE}/covariables_PC10.txt"
TOOLS="/home/ouedraogo/SUPERVISED_PROJECT/tools"
PRS_OUT="${BASE}/PRS_results"
LOGS="${BASE}/logs"

mkdir -p ${PRS_OUT} ${LOGS}

echo "============================================================="
echo "  SCRIPT 2 — STEP 8 ALIGNMENT + PRS (MVP EAST ASIAN)"
echo "  Population : East Asian (N=6,422)"
echo "  $(date)"
echo "============================================================="

# =============================================================
# VERIFY INPUT FILES
# =============================================================
echo ""
echo "--- Input files verification ---"
for f in "${TARGET_IN}.bed" "${TARGET_IN}.bim" \
          "${TARGET_IN}.fam" "${SUMSTATS_QC}" \
          "${PHENO}" "${COV_RAW}"; do
    if [ -f "${f}" ]; then
        echo "OK      : ${f}"
    else
        echo "MISSING : ${f}"
    fi
done

echo ""
echo "Individuals in step7_homogeneous : \
$(wc -l < ${TARGET_IN}.fam)"
echo "Variants in step7_homogeneous    : \
$(wc -l < ${TARGET_IN}.bim)"
echo "SNPs in MVP ASIAN QC sumstats    : \
$(($(wc -l < ${SUMSTATS_QC}) - 1))"

# =============================================================
# STEP 8A — HARMONISE SNP IDs
# Strategy 1 : direct rsID match
# Strategy 2 : CHR:BP fallback using raw TSV
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 8A — HARMONISE MVP ASIAN SUMSTATS WITH TARGET .BIM"
echo "============================================================="

echo ""
echo "--- SNP ID formats ---"
echo "First 5 IDs in target .bim:"
awk '{print $2}' ${TARGET_IN}.bim | head -5
echo ""
echo "First 5 IDs in MVP ASIAN sumstats:"
awk 'NR>1 {print $1}' ${SUMSTATS_QC} | head -5

echo ""
echo "--- Checking rsID overlap ---"
python3 - <<'PYEOF'
bim_file = ("/home/ouedraogo/SUPERVISED_PROJECT"
            "/TARGET_DATA/step7_homogeneous.bim")
ss_file  = ("/home/ouedraogo/SUPERVISED_PROJECT/MVP_Verma"
            "/MVP_Verma_Asian/QC_sumstats"
            "/MVP_SBP_ASIAN_QC_final.txt")

bim_rsids  = set()
bim_posids = {}
with open(bim_file) as f:
    for l in f:
        p = l.strip().split()
        if len(p) < 6: continue
        snp_id = p[1]
        cle    = f"{p[0]}:{p[3]}"
        if snp_id.startswith('rs'):
            bim_rsids.add(snp_id)
        bim_posids[cle] = snp_id

ss_rsids = set()
with open(ss_file) as f:
    f.readline()
    for l in f:
        p = l.strip().split('\t')
        if p and p[0].startswith('rs'):
            ss_rsids.add(p[0])

overlap = bim_rsids & ss_rsids
print(f"rsIDs in .bim                : {len(bim_rsids)}")
print(f"rsIDs in MVP ASIAN sumstats  : {len(ss_rsids)}")
print(f"Direct rsID overlap          : {len(overlap)}")
print(f"Variants indexed by CHR:BP   : {len(bim_posids)}")

if len(overlap) == 0:
    print("\nWARNING: No direct rsID overlap")
    print("CHR:BP fallback will be used")
else:
    print(f"\nrsID matching: {len(overlap)} SNPs available")
PYEOF

# ── Strategy 1: rsID direct match ────────────────────────────
echo ""
echo "--- Running rsID harmonisation (Strategy 1) ---"

cat > /tmp/harmonise_asian_rsid.py << 'PYEOF'
import sys

bim_file      = sys.argv[1]
sumstats_file = sys.argv[2]
out_file      = sys.argv[3]

complement = {'A':'T','T':'A','C':'G','G':'C'}

print("Reading .bim (rsID index)...")
bim_by_rsid = {}
with open(bim_file) as f:
    for l in f:
        p = l.strip().split()
        if len(p) < 6: continue
        snp_id = p[1]
        if snp_id.startswith('rs'):
            bim_by_rsid[snp_id] = {
                'snp_id': snp_id,
                'a1': p[4].upper(),
                'a2': p[5].upper()
            }

print(f"rsID variants in .bim : {len(bim_by_rsid)}")

n_total=0; n_rsid=0; n_no=0
n_ambig=0; n_allele=0; n_written=0

with open(sumstats_file) as fi, open(out_file, 'w') as fo:
    header  = fi.readline().strip().split('\t')
    idx_snp = header.index('SNP')
    idx_a1  = header.index('A1')
    idx_a2  = header.index('A2')
    idx_beta= header.index('BETA')
    idx_se  = header.index('SE')
    idx_p   = header.index('P')
    idx_freq= header.index('FREQ')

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

        # Only SNPs (already filtered in step 3)
        if len(a1g) != 1 or len(a2g) != 1: continue

        if rsid not in bim_by_rsid:
            n_no += 1; continue
        n_rsid += 1

        bi     = bim_by_rsid[rsid]
        a1_bim = bi['a1']; a2_bim = bi['a2']

        ag = frozenset([a1g, a2g])
        ab = frozenset([a1_bim, a2_bim])
        ac = frozenset([complement.get(a,a) for a in ag])

        if ag in [frozenset(['A','T']), frozenset(['C','G'])]:
            n_ambig += 1; continue

        if ag == ab:
            a1o = a1g; a2o = a2g
        elif ac == ab:
            a1o = complement.get(a1g, a1g)
            a2o = complement.get(a2g, a2g)
        else:
            n_allele += 1; continue

        fo.write(f"{rsid}\t{a1o}\t{a2o}\t"
                 f"{beta}\t{se}\t{pval}\t{freq}\n")
        n_written += 1

print(f"Total SNPs processed         : {n_total}")
print(f"Matched via rsID             : {n_rsid}")
print(f"No rsID match in .bim        : {n_no}")
print(f"Palindromic excluded         : {n_ambig}")
print(f"Incompatible alleles         : {n_allele}")
print(f"Successfully harmonised      : {n_written}")
sys.exit(0 if n_written > 0 else 1)
PYEOF

python3 /tmp/harmonise_asian_rsid.py \
    ${TARGET_IN}.bim \
    ${SUMSTATS_QC} \
    ${SUMSTATS_HARM}

RSID_STATUS=$?
N_HARM=0
[ -f ${SUMSTATS_HARM} ] && \
    N_HARM=$(($(wc -l < ${SUMSTATS_HARM}) - 1))
echo "Harmonised SNPs (rsID): ${N_HARM}"

# ── Strategy 2: CHR:BP fallback ──────────────────────────────
if [ "${N_HARM}" -eq 0 ] || [ ${RSID_STATUS} -ne 0 ]; then
    echo ""
    echo "--- Switching to CHR:BP fallback (Strategy 2) ---"

    cat > /tmp/harmonise_asian_chrpos.py << 'PYEOF'
import sys

bim_file  = sys.argv[1]
raw_file  = sys.argv[2]
out_file  = sys.argv[3]

complement = {'A':'T','T':'A','C':'G','G':'C'}

print("Reading .bim (CHR:BP index)...")
bim_by_pos = {}
with open(bim_file) as f:
    for l in f:
        p = l.strip().split()
        if len(p) < 6: continue
        cle = f"{p[0]}:{p[3]}"
        bim_by_pos[cle] = {
            'snp_id': p[1],
            'a1': p[4].upper(),
            'a2': p[5].upper()
        }
print(f"Variants indexed by CHR:BP : {len(bim_by_pos)}")

print("Reading raw MVP ASIAN sumstats...")

n_total=0; n_match=0; n_no=0
n_indel=0; n_ambig=0; n_allele=0

with open(raw_file) as fi, open(out_file, 'w') as fo:
    cols     = fi.readline().strip().split('\t')
    idx_chr  = cols.index('chromosome')
    idx_bp   = cols.index('base_pair_location')
    idx_ea   = cols.index('effect_allele')
    idx_oa   = cols.index('other_allele')
    idx_beta = cols.index('beta')
    idx_se   = cols.index('standard_error')
    idx_p    = cols.index('p_value')
    idx_freq = cols.index('effect_allele_frequency')

    fo.write("SNP\tA1\tA2\tBETA\tSE\tP\tFREQ\n")

    for l in fi:
        l = l.strip()
        if not l: continue
        p = l.split('\t')
        if len(p) <= max(idx_chr,idx_bp,idx_ea,idx_oa,
                         idx_beta,idx_se,idx_p,idx_freq):
            continue
        if any(p[i] in ('NA','') for i in
               [idx_beta,idx_se,idx_p,idx_freq]):
            continue

        n_total += 1
        chrom = p[idx_chr]; bp = p[idx_bp]
        ea    = p[idx_ea].upper(); oa = p[idx_oa].upper()
        beta  = p[idx_beta]; se   = p[idx_se]
        pval  = p[idx_p];    freq = p[idx_freq]

        # Skip indels
        if len(ea) != 1 or len(oa) != 1:
            n_indel += 1; continue
        if ea not in 'ATCG' or oa not in 'ATCG':
            n_indel += 1; continue

        # MAF filter
        try:    af = float(freq)
        except: continue
        if af < 0.01 or af > 0.99: continue

        cle = f"{chrom}:{bp}"
        if cle not in bim_by_pos:
            n_no += 1; continue

        bi     = bim_by_pos[cle]
        snp_id = bi['snp_id']
        a1_bim = bi['a1']; a2_bim = bi['a2']

        ag = frozenset([ea, oa])
        ab = frozenset([a1_bim, a2_bim])
        ac = frozenset([complement.get(a,a) for a in ag])

        if ag in [frozenset(['A','T']), frozenset(['C','G'])]:
            maf = min(af, 1-af)
            if maf >= 0.40:
                n_ambig += 1; continue

        if ag == ab:
            a1o = ea; a2o = oa
        elif ac == ab:
            a1o = complement.get(ea, ea)
            a2o = complement.get(oa, oa)
        else:
            n_allele += 1; continue

        fo.write(f"{snp_id}\t{a1o}\t{a2o}\t"
                 f"{beta}\t{se}\t{pval}\t{freq}\n")
        n_match += 1

print(f"Total SNPs processed     : {n_total}")
print(f"Matched via CHR:BP       : {n_match}")
print(f"Indels excluded          : {n_indel}")
print(f"No position match        : {n_no}")
print(f"Palindromic excluded     : {n_ambig}")
print(f"Incompatible alleles     : {n_allele}")
PYEOF

    python3 /tmp/harmonise_asian_chrpos.py \
        ${TARGET_IN}.bim \
        ${SUMSTATS_RAW} \
        ${SUMSTATS_HARM}
fi

if [ ! -f ${SUMSTATS_HARM} ]; then
    echo "ERROR: harmonisation failed — exiting"
    exit 1
fi

N_HARM=$(($(wc -l < ${SUMSTATS_HARM}) - 1))
echo ""
echo "Total harmonised SNPs : ${N_HARM}"

if [ "${N_HARM}" -eq 0 ]; then
    echo "ERROR: 0 SNPs harmonised — check SNP ID formats"
    exit 1
fi

echo ""
echo "--- Preview of harmonised sumstats ---"
head -4 ${SUMSTATS_HARM}

# =============================================================
# STEP 8B — EXTRACT HARMONISED SNPs FROM TARGET DATA
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 8B — EXTRACT HARMONISED SNPs (PLINK --extract)"
echo "  Input  : step7_homogeneous"
echo "  Output : population_QC_final_ASIAN"
echo "============================================================="

awk 'NR>1 {print $1}' ${SUMSTATS_HARM} \
    > /tmp/asian_snps_to_extract.txt

echo "SNPs to extract : \
$(wc -l < /tmp/asian_snps_to_extract.txt)"

plink --bfile ${TARGET_IN} \
      --extract /tmp/asian_snps_to_extract.txt \
      --make-bed \
      --out ${TARGET_FINAL} \
      --allow-no-sex

if [ ! -f ${TARGET_FINAL}.fam ]; then
    echo "ERROR: PLINK extraction failed"
    exit 1
fi

echo ""
echo "--- Step 8B result ---"
echo "Individuals : $(wc -l < ${TARGET_FINAL}.fam)"
echo "Variants    : $(wc -l < ${TARGET_FINAL}.bim)"
ls -lh ${TARGET_FINAL}.bed \
       ${TARGET_FINAL}.bim \
       ${TARGET_FINAL}.fam

# =============================================================
# STEP 8C — PREPARE COVARIATES + CROSS-CHECK
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 8C — PREPARE COVARIATES + CROSS-CHECK"
echo "============================================================="

awk '{print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12}' \
    ${COV_RAW} > ${COV}

echo "Covariate file : ${COV}"
echo "Individuals    : $(wc -l < ${COV})"

python3 - <<PYEOF
fam_file = "${TARGET_FINAL}.fam"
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
print(f"Individuals in final .fam  : {len(fam)}")
print(f"Individuals in phenotype   : {len(phe)}")
print(f"Individuals in covariates  : {len(cov)}")
print(f"Common to all 3 files      : {len(common)}")
print(f"=> PRSice-2 will use {len(common)} individuals")
PYEOF

# =============================================================
# STEP 8D — RUN PRSice-2
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 8D — RUNNING PRSice-2"
echo "============================================================="

echo ""
echo "Target     : ${TARGET_FINAL}"
echo "Base       : ${SUMSTATS_HARM}"
echo "Phenotype  : ${PHENO}"
echo "Covariates : ${COV}"
echo "Output     : ${PRS_OUT}/MVP_SBP_ASIAN_PRS"
echo ""

${TOOLS}/PRSice_linux \
    --base ${SUMSTATS_HARM} \
    --target ${TARGET_FINAL} \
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
    --out ${PRS_OUT}/MVP_SBP_ASIAN_PRS \
    --thread 8 \
    --seed 12345

# =============================================================
# STEP 8E — RESULTS SUMMARY
# =============================================================
echo ""
echo "============================================================="
echo "  STEP 8E — RESULTS SUMMARY"
echo "============================================================="

echo ""
echo "--- Output files ---"
ls -lh ${PRS_OUT}/MVP_SBP_ASIAN_PRS* 2>/dev/null

echo ""
if [ -f ${PRS_OUT}/MVP_SBP_ASIAN_PRS.summary ]; then
    echo "--- PRSice-2 summary ---"
    cat ${PRS_OUT}/MVP_SBP_ASIAN_PRS.summary
fi

echo ""
if [ -f ${PRS_OUT}/MVP_SBP_ASIAN_PRS.best ]; then
    echo "--- First 5 individual PRS scores ---"
    head -6 ${PRS_OUT}/MVP_SBP_ASIAN_PRS.best
    echo "Total individuals: \
$(($(wc -l < ${PRS_OUT}/MVP_SBP_ASIAN_PRS.best) - 1))"
fi

echo ""
echo "============================================================="
echo "  COMPLETE STEP 8 SUMMARY"
echo "============================================================="
printf "%-45s %s\n" "Target input (step7_homogeneous)" \
    "$(wc -l < ${TARGET_IN}.fam) ind | \
$(wc -l < ${TARGET_IN}.bim) SNPs"
printf "%-45s %s\n" "MVP ASIAN sumstats (QC final)" \
    "$(($(wc -l < ${SUMSTATS_QC}) - 1)) SNPs"
printf "%-45s %s\n" "After harmonisation" \
    "$(($(wc -l < ${SUMSTATS_HARM}) - 1)) SNPs"
printf "%-45s %s\n" "FINAL target (population_QC_final_ASIAN)" \
    "$(wc -l < ${TARGET_FINAL}.fam) ind | \
$(wc -l < ${TARGET_FINAL}.bim) SNPs"
echo ""
echo "Files ready for analysis:"
echo "  Genotypes  : ${TARGET_FINAL}.bed/.bim/.fam"
echo "  Sumstats   : ${SUMSTATS_HARM}"
echo "  Phenotype  : ${PHENO}"
echo "  Covariates : ${COV}"
echo ""
echo "============================================================="
echo "  END SCRIPT 2 — $(date)"
echo "============================================================="
