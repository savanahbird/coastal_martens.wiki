Using the GenErode pipeline: https://github.com/NBISweden/GenErode \
Using GenErode rules numbering

### 0.2. Repeat identification
Repeat prediction and repeat masking of the reference genome

Build repeat database:
```
BuildDatabase -engine ncbi -name {params.name} {params.ref_upper} 
```
Run RepeatModeler:
```
RepeatModeler -engine ncbi -threads {threads} -database {params.name} -quick
```
Run RepeatMasker:
```
RepeatMasker -pa {threads} -xsmall -gccalc -dir ./ -lib {params.repmo} {params.ref_upper}
```
Generate a BED file from repeatmasker out file:
```
with open(input.rep_out, "r") as f, open(output.rep_bed, "w") as b:
            for line in f:
                edited = line.strip().split()
                if len(edited) > 6 and edited[0].isdigit():
                    start = str(int(edited[5]) - 1)
                    b.write(edited[4] + "\t" + start + "\t" + edited[6] + "\n")
```
Sort BED file:
```
bedtools sort -g {input.genomefile} -i {input.rep_bed} > {output.sorted_rep_bed}
```
Make a NO repeats BED:
```
bedtools subtract -a {input.ref_bed} -b {input.sorted_rep_bed} > {output.no_rep_bed}
```

### 1. FASTQ processing
Adapter removal and quality trimming

Run fastqc on all samples:
```
fastqc -o {params.dir} -t {threads} --extract {input.fastq}
```
Summarize all fastqc results for all samples:
```
multiqc -f {params.indir} -o {params.outdir}
```
Remove adapters from samples and quality trim (phred 15). NextSeq and NovaSeq samples are automatically detected and poly-G tails are removed. Minimum read length specified in config file (30bp):
```
fastp -i {input.R1} -I {input.R2} -p -c -o {output.R1_trimmed} -O {output.R2_trimmed} \
        -h {output.html} -j {output.json} -R '{params.report}' -w {threads} -l {params.readlength}
```
Run fastqc on all samples after adapter trimming:
```
fastqc -o {params.dir} -t {threads} --extract {input}
```
Summarize all fastqc results for all trimmed samples:
```
multiqc -f {params.indir} -o {params.outdir}
```

### 2. Mapping
Mapping to reference genome

Generate read group file:
```
FULLSAMPLENAME = "{}_{}_{}".format(wildcards.sample, wildcards.index, wildcards.lane)
        shell("""
            echo '@RG\\tID:{ID}\\tSM:{SM}\\tPL:{PL}\\tLB:{LB}' > {{output.rg}} 2> {{log}}
            """.format(FULLSAMPLENAME=FULLSAMPLENAME, **mod_rg_dict[FULLSAMPLENAME]))
```

Map trimmed reads from samples to reference using BWA mem for long Illumina reads. Shorter split hits are marked as secondary for Picard. Sort BAM file:
```
bwa mem -M -t {threads} -R $(cat {input.rg}) {input.ref} {input.fastq_mod_R1} {input.fastq_mod_R2} | \
        samtools sort -@ {threads} - > {output.bam} 
```
Index sorted BAMs:
```
samtools index {input.bam} {output.index}
```
Basic and detailed statistics on mapping output:
```
samtools flagstat {input.bam} > {output.stats}
qualimap bamqc -bam {input.bam} --java-mem-size=${{mem}}G -nt {threads} -outdir {params.outdir} -outformat html
```
Summarize all stats results from all bam files after mapping:
```
multiqc -f {params.indir} -o {params.outdir}
```

### 3.1. BAM file processing
Merge samples from different lanes per PCR/index, mark duplicates, merge bam files per sample, realign indels, calculate depth

Note: BAM files already sorted at this point, and no need to merge because each sample just had 1 sequencing lane.

Mark duplicates in samples:
```
picard MarkDuplicates -Xmx${{mem}}g INPUT={input.merged} OUTPUT={output.rmdup} METRICS_FILE={output.metrix}
```
Index, basic and detailed stats, summarize all stats:
```
samtools index {input.bam} {output.index}
samtools flagstat {input.bam} > {output.stats}
qualimap bamqc -bam {input.bam} --java-mem-size=${{mem}}G -nt {threads} -outdir {params.outdir} -outformat html
multiqc -f {params.indir} -o {params.outdir}
```
Create a realignment target list to realign indels to improve alignments to reference and reduce the amount of false positive SNPs:
```
java -jar -Xmx${{mem}}g /usr/GenomeAnalysisTK.jar -T RealignerTargetCreator -R {input.ref} -I {input.bam} -o {output.target_list} -nt {threads}
```
Realign indels to improve alignments to reference and reduce the amount of false positive SNPs:
```
java -jar -Xmx${{mem}}g /usr/GenomeAnalysisTK.jar -T IndelRealigner -R {input.ref} -I {input.bam} -targetIntervals {input.target_list} -o {output.realigned}
```
Index, basic stats, run FastQC on realigned BAM files, more detailed stats:
```
samtools index {input.bam} {output.index} 
samtools flagstat {input.bam} > {output.stats}
fastqc -o {params.dir} -t {threads} --extract {input.bam}
qualimap bamqc -bam {input.bam} --java-mem-size=${{mem}}G -nt {threads} -outdir {params.outdir} -outformat html
```
Get average genome-wide depth per BAM file, excluding repeats and filtering for high quality. Will be used to filter out sites outside the estimated depth thresholds. samtools depth to get depth per site, piped into awk to get average across all sites, piped into awk to calculate 0.333-times the average and 2-times the average depth (rounded to integer). Include sites with missing data/zero coverage:
```
samtools depth -a -Q 30 -q 30 -b {input.no_rep_bed} {input.bam} > {output.tmp} &&
            awk '{{sum+=$3}} END {{ print sum/NR }}' {output.tmp} | awk -v min={params.minDP} -v max={params.maxDP} \
            '{{ printf "%.0f %.0f %.0f", $1, $1*min, $1*max }}' > {output.dp} 
```
Summarize all stats and qualimap results from all BAM files:
```
multiqc -f {params.indir} -o {params.outdir}
```

### 4. Genotyping
Variant calling and sorting VCF

Call variants in samples (each sample on its own). Minimum mapping quality for a read to be considered: 30. Minimum base quality for a base to be considered: 30. -B: Disabled probabilistic realignment for the computation of base alignment quality (BAQ). BAQ is the Phred-scaled probability of a read base being misaligned. Applying this option greatly helps to reduce false SNPs caused by misalignment. By default, duplicates and secondary alignments are ignored:
```
bcftools mpileup -Ou -Q 30 -q 30 -B -f {input.ref} {input.bam} | bcftools call -c -M -O b --threads {threads} -o {output.bcf}
```
Sort and index VCFs:
```
bcftools sort -O b -o {output.sort} {input.bcf}
bcftools index -o {output.index} {input.sort}
```
Summary stats of VCF files:
```
bcftools stats {input.sort} > {output.stats}
```
Collect all stats files from sorted VCF files:
```
multiqc -f {params.indir} -o {params.outdir}
```

Output of this step goes to mlRho

### 8.2. VCF filtering
Quality filtering and repeat filtering of VCF files per sample

Remove SNPs within 5 bp of an indel:
```
bcftools filter -g 5 -O b --threads {threads} -o {output.snps} {input.bcf}
```
Remove indels, genotypes of genotype quality < 30 and keep only sites within depth thresholds that were determined from bam files earlier in the pipeline (minDP has a hard cutoff of 3):
```
bcftools filter -i "(DP4[0]+DP4[1]+DP4[2]+DP4[3])>$minDP & (DP4[0]+DP4[1]+DP4[2]+DP4[3])<$maxDP & QUAL>=30 & INDEL=0" -O b \
 --threads {threads} -o {output.filtered} {input.bcf}
```
Remove heterozygote sites with allelic imbalance from the VCF files that could be due to contamination, sequencing or mapping errors. For example, sites where 9 reads support the reference allele and one read the alternative allele:
```
bcftools view -e 'GT="0/1" & (DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3]) < 0.2' {input.bcf} | \
bcftools view -e 'GT="0/1" & (DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3]) > 0.8' -Ob > {output.filtered}
```
Index, get stats, and collect all stats files:
```
bcftools index -o {output.index} {input.bcf}
bcftools stats {input.bcf} > {output.stats}
multiqc -f {params.indir} -o {params.outdir}
```
Convert bcf format to vcf.gz for removal of sites, remove repeat regions from VCF files, then convert back:
```
bcftools convert -O z -o {output.vcf} {input.bcf}
bedtools intersect -a {input.vcf} -b {input.bed} -header -sorted -g {input.genomefile} | bgzip -c > {output.filtered}
bcftools convert -O b -o {output.bcf} {input.filtered}
```
Index, get stats, and collect all stats files of repeat masked VCFs:
```
bcftools index -o {output.index} {input.bcf}
bcftools stats {input.bcf} > {output.stats}
multiqc -f {params.indir} -o {params.outdir}
```

### 9. Merge VCFs
Merge VCF files and filter for biallelic sites, missingness and sex-chromosomal contigs/scaffolds

Merge all samples into one VCF file, containing only SNPs:
```
bcftools merge -m snps -O b -o {output.merged} {input.bcf}
```
Index, get stats, and collect all stats files:
```
bcftools index -o {output.index} {input.bcf}
bcftools stats {input.bcf} > {output.stats}
multiqc -f {params.indir} -o {params.outdir}
```
Filter for biallelic SNPs and index:
```
bcftools view -m2 -M2 -v snps -Ob -o {output.bcf} {input.bcf} &&
bcftools index -f {output.bcf}
```
Get stats and collect all stats files:
```
bcftools stats {input.bcf} > {output.stats}
multiqc -f {params.indir} -o {params.outdir}
```
Filter for genotyping missingness (20% missingness allowed) and index:
```
bcftools view -i 'F_MISSING < {params.fmiss}' -Oz -o {output.vcf} {input.bcf} &&
bcftools index -f {output.vcf}
```
Remove sex chromosomes and index:
```
bcftools view {input.bcf} \
        -t ^{params.exclude} \
        -O z -o {output.vcf}

bcftools index -f {output.vcf}
```
Convert the VCF file after removal of missing data (and optionally sex chromosomes) to BED file containing the remaining sites:
```
gzip -cd {input.vcf} | grep -v "^#" | awk -F'\t' '{{print $1, $2-1, $2}}' OFS='\t' > {output.bed}
```
Get stats and collect all stats files from merged VCF files filtered for missing data:
```
multiqc -f {params.indir} -o {params.outdir}
```

