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
Adapter removal and read merging

Run fastqc on all samples:
```
fastqc -o {params.dir} -t {threads} --extract {input.fastq}
```
Summarize all fastqc results for all samples:
```
multiqc -f {params.indir} -o {params.outdir}
```
Remove adapters from modern samples and quality trim (phred 15), NextSeq and NovaSeq samples are automatically detected and poly-G tails are removed, Minimum read length specified in config file (30bp):
```
fastp -i {input.R1} -I {input.R2} -p -c -o {output.R1_trimmed} -O {output.R2_trimmed} \
        -h {output.html} -j {output.json} -R '{params.report}' -w {threads} -l {params.readlength}
```



