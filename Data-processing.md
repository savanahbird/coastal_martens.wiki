Using the GenErode pipeline: https://github.com/NBISweden/GenErode \
Using GenErode rules numbering

### 0.2 Repeat identification
#### Repeat prediction and repeat masking of the reference genome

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

### 1. fastq processing
#### Adapter removal and quality trimming

Run fastqc on all samples:
```
fastqc -o {params.dir} -t {threads} --extract {input.fastq}
```
Summarize all fastqc results for all samples:
```
multiqc -f {params.indir} -o {params.outdir}
```
Remove adapters from samples and quality trim (phred 15), NextSeq and NovaSeq samples are automatically detected and poly-G tails are removed, Minimum read length specified in config file (30bp):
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

### 1. mapping
#### Mapping to reference genome

Generate read group file:
```
FULLSAMPLENAME = "{}_{}_{}".format(wildcards.sample, wildcards.index, wildcards.lane)
        shell("""
            echo '@RG\\tID:{ID}\\tSM:{SM}\\tPL:{PL}\\tLB:{LB}' > {{output.rg}} 2> {{log}}
            """.format(FULLSAMPLENAME=FULLSAMPLENAME, **mod_rg_dict[FULLSAMPLENAME]))
```

Map trimmed reads from samples to reference using BWA mem for long Illumina reads, Shorter split hits are marked as secondary for Picard:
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
Summarize all stats results from all modern bam files after mapping:
```
multiqc -f {params.indir} -o {params.outdir}
```






