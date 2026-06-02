#! /bin/zsh

# plink --bfile GI_update --logistic --hide-covar --covar GI_covariates.txt --allow-no-sex --adjust --ci 0.95 --out GI_class_duration

# plink2 --pfile PPMI_GI_10 --keep /Volumes/Extreme\ SSD/work_bidmc/PPMI/SCOPA-AUT/gwas/keep.id_amp.txt --make-bed --max-alleles 2 --out GI_amp

# plink2 --bfile GI_amp --glm hide-covar --covar GI_covariates_amp2.txt  --pheno GI_pheno_amp.txt --allow-no-sex --adjust --ci 0.95 --out GI_class_amp2


plink2 --pfile /Volumes/ExtremeSSD/work_bidmc/PPMI/PPMI_WGS/v4release/wgs_PPMI_12 \
    --glm hide-covar --covar covariates.txt --covar-variance-standardize \
    --pheno pheno.txt --require-pheno GI_class \
    --adjust --ci 0.95 --out GI_class