Using the GenErode pipeline: https://github.com/NBISweden/GenErode

### Repeat identification of reference genome

Build repeat database & run RepeatModeler:
```
BuildDatabase -engine ncbi -name {params.name} {params.ref_upper} 2> {log} &&
RepeatModeler -engine ncbi -threads {threads} -database {params.name} -quick 2>> {log} &&
```

