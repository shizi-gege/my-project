# 1. Read trimming, alignment, duplicate marking
# 1.1 Trim paired-end reads.
fastp -i sample_1.fastq.gz -o sample_1.paired.fq.gz -I sample_2.fastq.gz -O sample_2.paired.fq.gz -f 5 -t 1 -F 5 -T 1 -l 36

# 1.2 Align reads to the concatenated reference genome and convert to BAM.
bwa mem -t 18 -M ref.fa sample_1.paired.fq.gz sample_2.paired.fq.gz | samtools view -@ 2 -bS - > sample.bam

# 1.3 Sort the BAM file by genomic coordinates.
samtools sort -@ 5 -o sample.sort.bam -O bam sample.bam

# 1.4 Add read group information.
java -Xmx10G -jar picard.jar AddOrReplaceReadGroups I=sample.sort.bam O=sample.rg.sort.bam RGID=2 RGLB=lib1 RGPU=unit1 RGPL=illumina RGSM=sample

# 1.5 Mark duplicate reads.
java -Xmx6G -jar picard.jar MarkDuplicates -VALIDATION_STRINGENCY LENIENT -TMP_DIR tmp_dir -I sample.rg.sort.bam -O sample.markdu.bam -M sample.markdu.txt --MAX_FILE_HANDLES_FOR_READ_ENDS_MAP 1000 --MAX_RECORDS_IN_RAM 1000000


# 2. Low-MQ filtering, diploid calling, masking, and haploid calling
# 2.1 Filter reads by mapping quality and alignment status.
samtools view -h -@ 2 -b -q 30 -F 256 -f 2 sample.markdu.bam > sample.q30.bam

# 2.2 Diploid SNP calling
bcftools mpileup --min-BQ 20 -f ref.fa -I -E -a 'FORMAT/DP' -T panel_sites.vcf.gz -r chr1 sample.q30.bam -Ou | bcftools call -Aim -C alleles -T panel_sites.tsv.gz -Oz -o sample_chr1.vcf.gz

# 2.3 Filter heterozygous loci and retain homozygous loci.
bcftools filter -i "MAF = 0.5" sample_chr1.vcf.gz -Oz -o sample_chr1_het.vcf.gz
bcftools isec -C sample_chr1.vcf.gz sample_chr1_het.vcf.gz | awk '{print $1"\t"$2"\t"$3","$4}' | bgzip -c > sample_chr1_mask.tsv.gz
tabix -s1 -b2 -e2 sample_chr1_mask.tsv.gz

# 2.4 Haploid SNP calling
bcftools mpileup --min-BQ 20 -f ref.fa -I -E -a 'FORMAT/DP' -T sample_chr1_mask.tsv.gz -r chr1 sample.q30.bam -Ou | bcftools call -Aim -C alleles -T sample_chr1_mask.tsv.gz -Oz -o sample_chr1_haploid.vcf.gz --ploidy 1

# 2.5 Merge VCF files for the same chromosome.
bcftools merge -m none -r chr1 -Oz -o chr1_merged.vcf.gz -l chr1_vcf.list

# 2.6 Remove variants falling in masked regions.
rtg vcffilter --exclude-bed=mask.bed -i input.vcf.gz --all-samples -o output.vcf.gz


# 3. Genotype imputation
# 3.1 Retain only the sites contained in the reference panel.
bcftools view input.vcf.gz --threads 2 -T target_sites.tsv.gz -O z -o input_subset.vcf.gz

# 3.2 Merge VCF files into a single file.
bcftools merge -l input.list --threads 2 -O z -o merged.vcf.gz

# 3.3 Keep only biallelic variants.
bcftools view merged.vcf.gz -M 2 --threads 2 -O z -o merged_biallelic.vcf.gz

# 3.4 Impute genotypes in genomic chunks using GLIMPSE.
GLIMPSE_chunk_static --input ref_panel.vcf.gz  --region chr1 --window-size 20000000 --buffer-size 2000000 --output chunk_list.txt
GLIMPSE_phase_static --input merged.vcf.gz --reference ref_panel.vcf.gz --samples-file sample.list --input-region chr1:chunk1_beg-end --thread 10 --ne 20000 --main 10 --burnin 10 --pbwt-depth 2 --pbwt-modulo 8 --init-states 1000 --output-region chr1:chunk1_beg-end --output chunk_impute.vcf.gz

# 3.5 Concatenate the chunk-level imputation results.
GLIMPSE_ligate_static --input chunk_list.txt --output ligated.vcf.gz




