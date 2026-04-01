Using the GenErode pipeline: https://github.com/NBISweden/GenErode \
Using GenErode rules numbering

### 1. FASTQ processing
Adapter removal and quality trimming

Run fastqc on all samples and summarize:
```
fastqc -o {params.dir} -t {threads} --extract {input.fastq}
multiqc -f {params.indir} -o {params.outdir}
```
Remove adapters from samples and quality trim (phred 15). NextSeq and NovaSeq samples are automatically detected and poly-G tails are removed. Minimum read length specified in config file (30bp):
```
fastp -i {input.R1} -I {input.R2} -p -c -o {output.R1_trimmed} -O {output.R2_trimmed} \
        -h {output.html} -j {output.json} -R '{params.report}' -w {threads} -l {params.readlength}
```
Run fastqc on all samples and summarize:
```
fastqc -o {params.dir} -t {threads} --extract {input}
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

Map trimmed reads from samples to reference using BWA mem for long Illumina reads. Shorter split hits are marked as secondary for Picard. Sort and index BAM file:
```
bwa mem -M -t {threads} -R $(cat {input.rg}) {input.ref} {input.fastq_mod_R1} {input.fastq_mod_R2} | \
        samtools sort -@ {threads} - > {output.bam} 
samtools index {input.bam} {output.index}
```
Basic and detailed statistics on mapping output, and summarize:
```
samtools flagstat {input.bam} > {output.stats}
qualimap bamqc -bam {input.bam} --java-mem-size=${{mem}}G -nt {threads} -outdir {params.outdir} -outformat html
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
Get average genome-wide depth per BAM file, excluding sex chromosomes and filtering for high quality. samtools depth to get depth per site, piped into awk to get average across all sites. Include sites with missing data/zero coverage:
```
samtools depth -a -Q 30 -q 30 -b {input.autos_bed} {input.bam} > {output.tmp} &&
            awk '{{sum+=$3}} END {{ print sum/NR }}' {output.tmp} | awk -v min={params.minDP} -v max={params.maxDP} \
            '{{ printf "%.2f %.2f %.2f", $1, $1*min, $1*max }}' > {output.dp} 
```
Summarize all stats and qualimap results from all BAM files:
```
multiqc -f {params.indir} -o {params.outdir}
```

### 3.3. BAM file subsampling
Subsample BAM files to a common depth. I'm doing this just for the publicly available WGS samples from Colella et al 2021, as they have higher coverage than our samples. Our samples have 19X depth on average, so I'm subsampling the Colella et al samples to 19X.

Remove unmapped reads before subsampling. Keep only reads with mapping quality > 30:
```
samtools view -h -b -F 4 -q 30 -@ {threads} -o {output.filtered} {input.bam}
```

Subsample bam files to target depth per sample:
```
depth=`head -n 1 {input.dp} | cut -d' ' -f 1`
frac=`awk -v s={params.DP} -v d=$depth "BEGIN {{print s/d}}"`
if [ `awk 'BEGIN {{print ('$frac' <= 1.0)}}'` = 1 ] # awk will return 1 if the statement is true, and 0 if it is false
then
    samtools view -h -b -s $frac -@ {threads} -o {output.subsam} {input.bam} 2> {log}
else
    echo "!!!\nWarning [genome erosion workflow]: The sample {input.bam} has a lower average depth than the target depth for subsampling. \
    Remove the sample from the subsampling list in the config file or choose a lower target depth.\n!!!" >> {log}
fi
```

Index and get stats:
```
samtools index {input.bam} {output.index}
samtools flagstat {input.bam} > {output.stats}
```

Calculate average depth of subsampled BAMs:
```
samtools depth -a -Q 30 -q 30 -b {input.no_rep_bed} {input.bam} > {output.tmp} 2> {log} &&
awk '{{sum+=$3}} END {{ print sum/NR }}' {output.tmp} | awk -v min={params.minDP} -v max={params.maxDP} \
'{{ printf "%.2f %.2f %.2f", $1, $1*min, $1*max }}' > {output.dp}
```

Get detailed stats and summarize:
```
qualimap bamqc -bam {input.bam} --java-mem-size=${{mem}}G -nt {threads} -outdir {params.outdir} -outformat html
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
Summary stats of VCF files, and summarize:
```
bcftools stats {input.sort} > {output.stats}
multiqc -f {params.indir} -o {params.outdir}
```

Now, every sample has an unfiltered VCF file that I can move out of the GenErode pipeline and do manual filtering on.