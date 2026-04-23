#!/bin/bash
# Script_etape8_alignement

module load plink

BASE="/home/ouedraogo/SUPERVISED_PROJECT/TARGET_DATA"
GWAS="/home/ouedraogo/SUPERVISED_PROJECT/GWAS_base_data/Gurdasani_D/SBP_Gurdasani2019_AFR_sumstats.txt"
IN="${BASE}/step7_homogeneous"
OUT_STATS="${BASE}/stats"
OUT="${BASE}/population_QC_final"

mkdir -p ${OUT_STATS}

echo "======================================"
echo "  ÉTAPE 8 — ALIGNEMENT SUMMARY STATS"
echo "  $(date)"
echo "======================================"

echo ""
echo "Individus en entrée : $(wc -l < ${IN}.fam)"
echo "SNPs en entrée      : $(wc -l < ${IN}.bim)"
echo "SNPs dans sumstats  : $(awk 'NR>1' ${GWAS} | wc -l)"

if [ ! -f ${IN}.fam ]; then
    echo "ERREUR : ${IN}.fam introuvable"
    exit 1
fi

# ── Étape 8.1 : Préparer les summary stats ────────────────────
# Le format snpid est CHR:POS:REF:ALT
# On doit le convertir au format rsID ou CHR:POS
# pour faire correspondre avec le .bim

echo ""
echo "--- Aperçu du .bim ---"
echo "Format : CHR  SNP_ID  cM  BP  A1  A2"
head -3 ${IN}.bim

echo ""
echo "--- Préparation des summary stats ---"

cat > /tmp/prep_sumstats.py << 'PYEOF'
import sys

gwas_file   = sys.argv[1]
bim_file    = sys.argv[2]
out_sumstat = sys.argv[3]   # sumstats reformatés pour PRSice
out_snplist = sys.argv[4]   # liste SNPs en commun pour PLINK

# ── Lire le .bim ──────────────────────────────────────────────
# Colonnes : CHR SNP_ID cM BP A1 A2
print("Lecture du fichier .bim ...")
bim = {}
bim_by_snpid = {}

with open(bim_file) as f:
    for l in f:
        l = l.strip().split()
        chrom  = l[0]
        snpid  = l[1]
        bp     = l[3]
        a1     = l[4]   # allele mineur
        a2     = l[5]   # allele majeur
        # Clé CHR:BP pour faire correspondre avec le snpid GWAS
        cle = f"{chrom}:{bp}"
        bim[cle] = {"snpid": snpid, "a1": a1, "a2": a2,
                    "chr": chrom, "bp": bp}
        bim_by_snpid[snpid] = {"a1": a1, "a2": a2,
                                "chr": chrom, "bp": bp}

print(f"SNPs dans .bim : {len(bim)}")

# ── Lire les summary stats ────────────────────────────────────
# Format snpid : CHR:POS:REF:ALT
print("Lecture des summary stats ...")

complement = {"A": "T", "T": "A", "C": "G", "G": "C"}

n_total     = 0
n_communs   = 0
n_manquants = 0
n_ambigus   = 0
n_flip      = 0

snps_ok = []

with open(gwas_file) as f_in, \
     open(out_sumstat, "w") as f_out:

    header = f_in.readline().strip().split()

    # Indices des colonnes
    idx_snpid   = header.index("snpid")
    idx_beta    = header.index("beta_fe")
    idx_se      = header.index("se_fe")
    idx_pval    = header.index("pval_fe")
    idx_af      = header.index("af_uganda")   # fréquence allélique

    # Écrire header du fichier sumstats reformaté
    f_out.write("SNP\tA1\tA2\tBETA\tSE\tP\tFREQ\n")

    for l in f_in:
        l = l.strip().split()
        if len(l) < len(header):
            continue

        n_total += 1

        snpid = l[idx_snpid]
        beta  = l[idx_beta]
        se    = l[idx_se]
        pval  = l[idx_pval]
        af    = l[idx_af]

        # Ignorer les lignes avec valeurs manquantes sur colonnes clés
        if beta == "NA" or pval == "NA" or se == "NA":
            n_manquants += 1
            continue

        # Extraire CHR POS REF ALT depuis snpid (CHR:POS:REF:ALT)
        parts = snpid.split(":")
        if len(parts) != 4:
            continue
        chrom_g = parts[0]
        pos_g   = parts[1]
        ref     = parts[2].upper()
        alt     = parts[3].upper()

        # Chercher dans le .bim via CHR:POS
        cle = f"{chrom_g}:{pos_g}"
        if cle not in bim:
            continue

        n_communs += 1
        bim_info  = bim[cle]
        snpid_bim = bim_info["snpid"]
        a1_bim    = bim_info["a1"].upper()
        a2_bim    = bim_info["a2"].upper()

        # Vérification allèles
        # Cas 1 : correspondance directe
        # Cas 2 : flip de brin (complément)
        # Cas ambigus : A/T ou C/G — exclure

        # Détecter SNPs palindromiques
        if (ref == "A" and alt == "T") or (ref == "T" and alt == "A") or \
           (ref == "C" and alt == "G") or (ref == "G" and alt == "C"):
            n_ambigus += 1
            continue

        # Vérifier correspondance allèles
        alleles_gwas = {ref, alt}
        alleles_bim  = {a1_bim, a2_bim}
        alleles_comp = {complement.get(a, a) for a in alleles_gwas}

        if alleles_gwas == alleles_bim:
            # Correspondance directe
            a1_out = alt   # allèle effet = ALT
            a2_out = ref
        elif alleles_comp == alleles_bim:
            # Flip de brin
            n_flip += 1
            a1_out = complement.get(alt, alt)
            a2_out = complement.get(ref, ref)
        else:
            # Allèles incompatibles
            continue

        snps_ok.append(snpid_bim)
        f_out.write(f"{snpid_bim}\t{a1_out}\t{a2_out}\t"
                    f"{beta}\t{se}\t{pval}\t{af}\n")

print(f"SNPs totaux dans sumstats    : {n_total}")
print(f"Valeurs manquantes exclues   : {n_manquants}")
print(f"SNPs en commun avec .bim     : {n_communs}")
print(f"SNPs palindromiques exclus   : {n_ambigus}")
print(f"SNPs avec flip de brin       : {n_flip}")
print(f"SNPs conservés pour PRS      : {len(snps_ok)}")

# Écrire la liste des SNPs à extraire avec PLINK
with open(out_snplist, "w") as f:
    for snp in snps_ok:
        f.write(f"{snp}\n")

print(f"Fichier sumstats reformaté : {out_sumstat}")
print(f"Liste SNPs pour PLINK      : {out_snplist}")
PYEOF

python3 /tmp/prep_sumstats.py \
    ${GWAS} \
    ${IN}.bim \
    ${BASE}/sumstats_reformated.txt \
    ${BASE}/snps_communs.txt

if [ ! -f ${BASE}/snps_communs.txt ]; then
    echo "ERREUR : snps_communs.txt non créé"
    exit 1
fi

NB_COMMUNS=$(wc -l < ${BASE}/snps_communs.txt)
echo ""
echo "SNPs en commun pour filtrage : ${NB_COMMUNS}"

if [ "${NB_COMMUNS}" -eq 0 ]; then
    echo "ERREUR : aucun SNP en commun — vérifier le format du .bim et du sumstats"
    exit 1
fi

# ── Étape 8.2 : Extraire les SNPs communs avec PLINK ──────────
echo ""
echo "--- Extraction des SNPs communs ---"
plink --bfile ${IN} \
      --extract ${BASE}/snps_communs.txt \
      --make-bed \
      --out ${OUT} \
      --allow-no-sex

if [ ! -f ${OUT}.fam ]; then
    echo "ERREUR : fichiers finaux non créés"
    exit 1
fi

# ── Vérification finale ───────────────────────────────────────
echo ""
echo "======================================"
echo "--- Résultat ---"
echo "Individus          : $(wc -l < ${OUT}.fam)"
echo "SNPs finaux        : $(wc -l < ${OUT}.bim)"
echo "SNPs dans sumstats : $(awk 'NR>1' ${BASE}/sumstats_reformated.txt | wc -l)"
echo ""
echo "--- Fichiers générés ---"
ls -lh ${OUT}.bed ${OUT}.bim ${OUT}.fam
ls -lh ${BASE}/sumstats_reformated.txt
echo ""
echo "--- Fichiers prêts pour le calcul PRS ---"
echo "Génotypes   : ${OUT}.bed / .bim / .fam"
echo "Sumstats    : ${BASE}/sumstats_reformated.txt"
echo "Covariables : ${BASE}/covariables/pca_final.eigenvec"
echo ""
echo "  FIN ÉTAPE 8 — Sortie : ${OUT}"
echo "======================================"
