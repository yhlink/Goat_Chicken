# Goat_Chicken
# 1.QC：
plink \
  --bfile SMARTER-CH-CHI1-top-0.4.10 \
  --chr-set 30 \
  --allow-extra-chr \
  --allow-no-sex \
  --keep sample_list.txt \
  --maf 0.05 \
  --geno 0.1 \
  --mind 0.1 \
  --make-bed \
  --out goat_CHI1_qc

# 2.PCA
plink \
  --bfile goat_CHI1_qc \
  --chr-set 30 \
  --allow-extra-chr \
  --indep-pairwise 50 5 0.2 \
  --out goat_CHI1_prune

plink \
  --bfile goat_CHI1_qc \
  --chr-set 30 \
  --allow-extra-chr \
  --extract goat_CHI1_prune.prune.in \
  --pca 10 \
  --out goat_CHI1_pca

# 3. GWAS：
plink \
  --bfile goat_CHI1_qc \
  --chr-set 30 \
  --allow-extra-chr \
  --allow-no-sex \
  --pheno phenotypes.txt \
  --mpheno 1 \
  --covar goat_CHI1_pca.eigenvec \
  --covar-number 1-5 \
  --linear \
  --out goat_CHI1_chest_girth_gwas

plink \
  --bfile goat_CHI1_qc \
  --chr-set 30 \
  --allow-extra-chr \
  --allow-no-sex \
  --pheno phenotypes.txt \
  --mpheno 2 \
  --covar goat_CHI1_pca.eigenvec \
  --covar-number 1-5 \
  --linear \
  --out goat_CHI1_height_gwas

plink \
  --bfile goat_CHI1_qc \
  --chr-set 30 \
  --allow-extra-chr \
  --allow-no-sex \
  --pheno phenotypes.txt \
  --mpheno 3 \
  --covar goat_CHI1_pca.eigenvec \
  --covar-number 1-5 \
  --linear \
  --out goat_CHI1_length_gwas

plink \
  --bfile goat_CHI1_qc \
  --chr-set 30 \
  --allow-extra-chr \
  --allow-no-sex \
  --pheno phenotypes.txt \
  --mpheno 4 \
  --covar goat_CHI1_pca.eigenvec \
  --covar-number 1-5 \
  --linear \
  --out goat_CHI1_widthofpinbones_gwas

awk '$5=="ADD" && $9!="NA" {print $2, $9}' goat_CHI1_chest_girth_gwas.assoc.linear > chest_girth.snp_p.txt
awk '$2 < 1e-3 {print $1}' chest_girth.snp_p.txt > chest_girth.p1e-3.snps
plink \
  --bfile goat_CHI1_qc \
  --chr-set 30 \
  --allow-extra-chr \
  --extract chest_girth.p1e-3.snps \
  --recode A \
  --out chest_girth.p1e-3

'''
P < 5e-8
P < 1e-6
P < 1e-5
P < 1e-4
P < 1e-3
P < 0.01
'''
