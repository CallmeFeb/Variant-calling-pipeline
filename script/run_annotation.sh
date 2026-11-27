#!/bin/bash
set -euo pipefail

#input and outputs
filtered_vcf=results/NA12878_raw_filtered.vcf.gz
pass_vcf=data/processed/NA12878_pass.vcf.gz
snpEff_stat=results/annotation/SnpEff_summary.html
snpEff_db=GRCh38.mane.1.5.refseq
snpEff_vcf=results/annotation/NA12878_SnpEff.vcf.gz
clinvar_url=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38
rename_txt=data/processed/rename.txt
clinvar_region=data/processed/clinvar_chr20.vcf.gz
clinvar_raw=data/raw/clinvar.vcf.gz
clinvar_vcf=results/annotation/NA12878_clinvar.vcf.gz
gnomad_url=https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr20.vcf.bgz
missense_vcf=data/processed/missense.vcf.gz
missense_pos=data/processed/missense_pos.txt
missense_gnomad=results/annotation/NA12878_missense_gnomad.vcf.gz

mkdir -p results/annotation

# Step 1: keep only PASS variants → $pass_vcf, then index
if [ ! -f $pass_vcf ]; then
 bcftools view -f PASS -Oz -o $pass_vcf $filtered_vcf
 bcftools index -f $pass_vcf
fi

# Step 2: SnpEff 
if [ ! -f $snpEff_vcf ]; then
 snpEff -stats $snpEff_stat $snpEff_db $pass_vcf | bgzip -c > $snpEff_vcf
 bcftools index -f $snpEff_vcf
fi

# Step 3: Clinvar annotation

for f in clinvar.vcf.gz clinvar.vcf.gz.tbi; do
 if [ ! -f data/raw/$f ]; then
  wget -c --tries=5 -P data/raw/ $clinvar_url/$f
 fi
done

# Step 4: rename chromosome in clinvar vcf

if [ ! -f $rename_txt ]; then
 echo -e "20\tchr20" > $rename_txt
fi

if [ ! -f $clinvar_region ]; then
 bcftools view -r 20:10000000-12000000 -Ou $clinvar_raw | bcftools annotate --rename-chrs $rename_txt -Oz -o $clinvar_region
 bcftools index -f $clinvar_region
fi

# Step 6: add ClinVar verdicts
if [ ! -f $clinvar_vcf ]; then
 bcftools annotate -a $clinvar_region -c INFO/CLNSIG,INFO/CLNREVSTAT,INFO/CLNDN -Oz -o $clinvar_vcf $snpEff_vcf
 bcftools index -f $clinvar_vcf
fi

# Step 7: gnomAD allele frequencies for missense variants
if [ ! -f $missense_gnomad ]; then
 bcftools view -i 'INFO/ANN~"missense"' -Oz -o $missense_vcf $snpEff_vcf
 bcftools index -f $missense_vcf
 bcftools query -f '%CHROM\t%POS\n' $missense_vcf > $missense_pos
 bcftools annotate -a $gnomad_url -c INFO/AF,INFO/nhomalt -R $missense_pos -Oz -o $missense_gnomad $missense_vcf
 bcftools index -f $missense_gnomad
fi

# Step 8: summary
{
    echo "== SnpEff impact (most severe per variant) =="
    bcftools query -f '%INFO/ANN\n' $clinvar_vcf | cut -d'|' -f3 | sort | uniq -c
    echo ""
    echo "== ClinVar verdicts =="
    bcftools query -i 'INFO/CLNSIG!="."' -f '%INFO/CLNSIG\n' $clinvar_vcf | sort | uniq -c
    echo ""
    echo "== Missense variants: gnomAD AF, homozygotes =="
    bcftools query -f '%POS\t%REF\t%ALT\t%INFO/AF\t%INFO/nhomalt\n' $missense_gnomad
    echo "BA1 (AF > 5%, Benign):"
    bcftools query -i 'INFO/AF>0.05' -f '%POS\n' $missense_gnomad | wc -l
} > results/annotation/annotation_summary.txt
cat results/annotation/annotation_summary.txt
