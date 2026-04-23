#!/bin/bash
# Script_QC_sumstats
# Répertoire : /home/ouedraogo/SUPERVISED_PROJECT/GWAS_base_data/Gurdasani_D/

GWAS_DIR="/home/ouedraogo/SUPERVISED_PROJECT/GWAS_base_data/Gurdasani_D"
IN="${GWAS_DIR}/SBP_Gurdasani2019_AFR_sumstats.txt"
OUT_DIR="${GWAS_DIR}/QC"
STATS_DIR="${GWAS_DIR}/QC/stats"

mkdir -p ${OUT_DIR} ${STATS_DIR}

echo "================================================="
echo "  QC SUMMARY STATS — SBP Gurdasani 2019 AFR"
echo "  $(date)"
echo "================================================="

echo ""
echo "Fichier source : ${IN}"
echo "SNPs totaux    : $(awk 'NR>1' ${IN} | wc -l)"

# ═════════════════════════════════════════════════════
# ÉTAPE 1 — INSPECTION INITIALE
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  ÉTAPE 1 — INSPECTION INITIALE"
echo "================================================="

# Colonnes disponibles
echo ""
echo "--- Colonnes disponibles ---"
head -1 ${IN} | tr ' ' '\n' | nl

# Distribution studyno
echo ""
echo "--- Distribution studyno (nb études par SNP) ---"
awk 'NR>1 {print $10}' ${IN} | sort -n | uniq -c | \
    awk '{printf "studyno=%-3s : %s SNPs\n", $2, $1}'

# SNPs avec NA sur colonnes clés
echo ""
echo "--- Valeurs manquantes sur colonnes clés ---"
awk 'NR>1 && $11=="NA" {na_pval++}
     NR>1 && $12=="NA" {na_beta++}
     NR>1 && $13=="NA" {na_se++}
     NR>1 && $26=="NA" {na_af++}
     END {
       print "NA sur pval_fe  : " na_pval
       print "NA sur beta_fe  : " na_beta
       print "NA sur se_fe    : " na_se
       print "NA sur af_uganda: " na_af
     }' ${IN}

# ═════════════════════════════════════════════════════
# ÉTAPE 2 — FILTRE studyno >= 2 + NA
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  ÉTAPE 2 — FILTRE studyno >= 2 ET VALEURS NA"
echo "================================================="

# Garder uniquement les SNPs présents dans >= 2 études
# et sans NA sur beta_fe, se_fe, pval_fe
awk 'NR==1 {print; next}
     $10 >= 2 &&
     $11 != "NA" &&
     $12 != "NA" &&
     $13 != "NA" {print}' ${IN} \
     > ${OUT_DIR}/step2_studyno_filtered.txt

N_AVANT=$(awk 'NR>1' ${IN} | wc -l)
N_APRES=$(awk 'NR>1' ${OUT_DIR}/step2_studyno_filtered.txt | wc -l)

echo ""
echo "SNPs avant  : ${N_AVANT}"
echo "SNPs après  : ${N_APRES}"
echo "SNPs exclus : $((N_AVANT - N_APRES))"

# ═════════════════════════════════════════════════════
# ÉTAPE 3 — FILTRE MAF >= 0.01
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  ÉTAPE 3 — FILTRE MAF >= 0.01"
echo "================================================="

# Utiliser af_uganda (col 26) comme fréquence de référence
# MAF = min(af, 1-af) donc garder af entre 0.01 et 0.99
awk 'NR==1 {print; next}
     $26 != "NA" &&
     $26+0 >= 0.01 &&
     $26+0 <= 0.99 {print}' \
     ${OUT_DIR}/step2_studyno_filtered.txt \
     > ${OUT_DIR}/step3_maf_filtered.txt

N_AVANT=$(awk 'NR>1' ${OUT_DIR}/step2_studyno_filtered.txt | wc -l)
N_APRES=$(awk 'NR>1' ${OUT_DIR}/step3_maf_filtered.txt | wc -l)

echo ""
echo "SNPs avant  : ${N_AVANT}"
echo "SNPs après  : ${N_APRES}"
echo "SNPs exclus : $((N_AVANT - N_APRES)) (MAF < 0.01 ou > 0.99)"

# ═════════════════════════════════════════════════════
# ÉTAPE 4 — FILTRE beta ET se ABERRANTS
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  ÉTAPE 4 — FILTRE BETA ET SE ABERRANTS"
echo "================================================="

# Exclure : SE = 0, |beta| > 10, SE > 10
awk 'NR==1 {print; next}
     $13+0 > 0 &&
     $13+0 <= 10 &&
     ($12+0 >= -10 && $12+0 <= 10) {print}' \
     ${OUT_DIR}/step3_maf_filtered.txt \
     > ${OUT_DIR}/step4_beta_filtered.txt

N_AVANT=$(awk 'NR>1' ${OUT_DIR}/step3_maf_filtered.txt | wc -l)
N_APRES=$(awk 'NR>1' ${OUT_DIR}/step4_beta_filtered.txt | wc -l)

echo ""
echo "SNPs avant  : ${N_AVANT}"
echo "SNPs après  : ${N_APRES}"
echo "SNPs exclus : $((N_AVANT - N_APRES)) (SE=0 ou beta/SE aberrant)"

# Statistiques beta et SE
echo ""
echo "--- Statistiques beta_fe ---"
awk 'NR>1 {print $12}' ${OUT_DIR}/step4_beta_filtered.txt | \
python3 - <<EOF
import sys, math
vals = [float(x) for x in sys.stdin if x.strip() != "NA"]
n = len(vals)
moy = sum(vals)/n
sd  = math.sqrt(sum((v-moy)**2 for v in vals)/(n-1))
print(f"N     : {n}")
print(f"Min   : {min(vals):.6f}")
print(f"Max   : {max(vals):.6f}")
print(f"Moyen : {moy:.6f}")
print(f"SD    : {sd:.6f}")
EOF

# ═════════════════════════════════════════════════════
# ÉTAPE 5 — SUPPRESSION DES DOUBLONS
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  ÉTAPE 5 — SUPPRESSION DES DOUBLONS"
echo "================================================="

# Écrire script python dans fichier temporaire
cat > /tmp/dedup_sumstats.py << 'PYEOF'
import sys

in_file  = sys.argv[1]
out_file = sys.argv[2]

vus    = {}
doublons = 0

with open(in_file) as f:
    header = f.readline()
    lines  = []
    for l in f:
        parts = l.strip().split()
        snpid = parts[0]
        pval  = float(parts[10]) if parts[10] != "NA" else 1.0
        if snpid not in vus:
            vus[snpid] = (pval, l)
        else:
            doublons += 1
            # Garder le SNP avec la p-value la plus petite
            if pval < vus[snpid][0]:
                vus[snpid] = (pval, l)

with open(out_file, "w") as f:
    f.write(header)
    for snpid, (pval, l) in vus.items():
        f.write(l)

print(f"SNPs uniques   : {len(vus)}")
print(f"Doublons exclus: {doublons}")
PYEOF

python3 /tmp/dedup_sumstats.py \
    ${OUT_DIR}/step4_beta_filtered.txt \
    ${OUT_DIR}/step5_dedup.txt

N_AVANT=$(awk 'NR>1' ${OUT_DIR}/step4_beta_filtered.txt | wc -l)
N_APRES=$(awk 'NR>1' ${OUT_DIR}/step5_dedup.txt | wc -l)
echo ""
echo "SNPs avant  : ${N_AVANT}"
echo "SNPs après  : ${N_APRES}"

# ═════════════════════════════════════════════════════
# ÉTAPE 6 — EXCLUSION SNPs PALINDROMIQUES
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  ÉTAPE 6 — EXCLUSION SNPs PALINDROMIQUES"
echo "================================================="

# Le snpid est au format CHR:POS:REF:ALT
# On extrait REF et ALT depuis le snpid
# SNPs palindromiques : A/T ou C/G avec MAF entre 0.4 et 0.6

cat > /tmp/filter_palindromic.py << 'PYEOF'
import sys

in_file  = sys.argv[1]
out_file = sys.argv[2]

palindromes = {("A","T"), ("T","A"), ("C","G"), ("G","C")}
n_palindrome_exclu = 0
n_palindrome_garde = 0
n_garde = 0

with open(in_file) as f, open(out_file, "w") as out:
    header = f.readline()
    out.write(header)
    for l in f:
        parts = l.strip().split()
        snpid = parts[0]
        af    = float(parts[25]) if parts[25] != "NA" else 0.5

        # Extraire REF et ALT depuis CHR:POS:REF:ALT
        snp_parts = snpid.split(":")
        if len(snp_parts) != 4:
            out.write(l)
            n_garde += 1
            continue

        ref = snp_parts[2].upper()
        alt = snp_parts[3].upper()

        # Vérifier si palindromique
        if (ref, alt) in palindromes:
            maf = min(af, 1 - af)
            if maf >= 0.4:
                # Ambigu — exclure
                n_palindrome_exclu += 1
                continue
            else:
                # MAF suffisamment éloigné de 0.5 — garder
                n_palindrome_garde += 1
                out.write(l)
                n_garde += 1
        else:
            out.write(l)
            n_garde += 1

print(f"SNPs palindromiques exclus (MAF >= 0.4) : {n_palindrome_exclu}")
print(f"SNPs palindromiques gardés  (MAF < 0.4) : {n_palindrome_garde}")
print(f"SNPs conservés total                    : {n_garde}")
PYEOF

python3 /tmp/filter_palindromic.py \
    ${OUT_DIR}/step5_dedup.txt \
    ${OUT_DIR}/step6_no_palindromic.txt

N_AVANT=$(awk 'NR>1' ${OUT_DIR}/step5_dedup.txt | wc -l)
N_APRES=$(awk 'NR>1' ${OUT_DIR}/step6_no_palindromic.txt | wc -l)
echo ""
echo "SNPs avant  : ${N_AVANT}"
echo "SNPs après  : ${N_APRES}"
echo "SNPs exclus : $((N_AVANT - N_APRES))"

# ═════════════════════════════════════════════════════
# ÉTAPE 7 — FORMATAGE FINAL POUR PRSice-2
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  ÉTAPE 7 — FORMATAGE FINAL POUR PRSice-2"
echo "================================================="

# Format PRSice-2 attendu :
# SNP  A1  A2  BETA  SE  P  FREQ
# SNP  = identifiant (on garde CHR:POS:REF:ALT)
# A1   = allèle effet (ALT dans notre cas)
# A2   = allèle référence (REF)
# BETA = beta_fe (col 12)
# SE   = se_fe   (col 13)
# P    = pval_fe (col 11)
# FREQ = af_uganda (col 26)

awk 'NR==1 {print "SNP\tA1\tA2\tBETA\tSE\tP\tFREQ"; next}
{
    snpid = $1
    # Extraire REF et ALT depuis CHR:POS:REF:ALT
    n = split(snpid, parts, ":")
    if (n == 4) {
        ref = parts[3]
        alt = parts[4]
    } else {
        ref = "NA"
        alt = "NA"
    }
    beta = $12
    se   = $13
    pval = $11
    freq = $26
    print snpid "\t" alt "\t" ref "\t" beta "\t" se "\t" pval "\t" freq
}' ${OUT_DIR}/step6_no_palindromic.txt \
   > ${OUT_DIR}/SBP_Gurdasani2019_AFR_QC_final.txt

echo ""
echo "--- Aperçu du fichier final ---"
head -4 ${OUT_DIR}/SBP_Gurdasani2019_AFR_QC_final.txt

echo ""
echo "--- Vérification colonnes ---"
head -1 ${OUT_DIR}/SBP_Gurdasani2019_AFR_QC_final.txt | tr '\t' '\n' | nl

# ═════════════════════════════════════════════════════
# ÉTAPE 8 — RAPPORT FINAL
# ═════════════════════════════════════════════════════
echo ""
echo "================================================="
echo "  RAPPORT QC FINAL"
echo "================================================="

echo ""
printf "%-40s %12s\n" "Étape" "SNPs"
printf "%-40s %12s\n" "---------------------------------------" "----------"
printf "%-40s %12s\n" "SNPs initiaux" \
    "$(awk 'NR>1' ${IN} | wc -l)"
printf "%-40s %12s\n" "Après studyno>=2 + NA exclus" \
    "$(awk 'NR>1' ${OUT_DIR}/step2_studyno_filtered.txt | wc -l)"
printf "%-40s %12s\n" "Après MAF >= 0.01" \
    "$(awk 'NR>1' ${OUT_DIR}/step3_maf_filtered.txt | wc -l)"
printf "%-40s %12s\n" "Après filtre beta/SE aberrants" \
    "$(awk 'NR>1' ${OUT_DIR}/step4_beta_filtered.txt | wc -l)"
printf "%-40s %12s\n" "Après suppression doublons" \
    "$(awk 'NR>1' ${OUT_DIR}/step5_dedup.txt | wc -l)"
printf "%-40s %12s\n" "Après exclusion palindromiques" \
    "$(awk 'NR>1' ${OUT_DIR}/step6_no_palindromic.txt | wc -l)"
printf "%-40s %12s\n" "FINAL (formaté PRSice-2)" \
    "$(awk 'NR>1' ${OUT_DIR}/SBP_Gurdasani2019_AFR_QC_final.txt | wc -l)"

echo ""
echo "--- Distribution p-values (fichier final) ---"
awk 'NR>1 {
    p = $6+0
    if      (p < 5e-8)  gwas++
    else if (p < 1e-5)  suggestif++
    else if (p < 0.05)  nominal++
    else                non_sig++
} END {
    print "p < 5e-8  (GWAS significatif) : " gwas
    print "p < 1e-5  (suggestif)         : " suggestif
    print "p < 0.05  (nominal)           : " nominal
    print "p >= 0.05 (non significatif)  : " non_sig
}' ${OUT_DIR}/SBP_Gurdasani2019_AFR_QC_final.txt

echo ""
echo "--- Fichier de sortie ---"
ls -lh ${OUT_DIR}/SBP_Gurdasani2019_AFR_QC_final.txt
echo ""
echo "Fichier prêt pour PRSice-2 : ${OUT_DIR}/SBP_Gurdasani2019_AFR_QC_final.txt"
echo ""
echo "================================================="
echo "  FIN QC SUMMARY STATS — $(date)"
echo "================================================="
