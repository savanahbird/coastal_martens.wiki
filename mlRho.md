Take output BAM file from step 3.1 "BAM file processing"

Generate pro files from BAM files, autosomes only, repeats masked:
```
samtools mpileup -q 30 -Q 30 -B -l {input.bed} {input.bam[0]} | awk -v minDP="$minDP" -v maxDP="$maxDP" '$4 >=minDP && $4 <=maxDP' | \
sam2pro -c 5 > {output.pro}
```
Format the pro file and run mlRho, autosomes only, repeats masked:
```
formatPro -c $minDP -n {params.db} {input.pro} &&
mlRho -M 0 -I -n {params.db} > {output.mlRho}
```

