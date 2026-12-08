nextflow.enable.types = true

process salmonIndex{
    conda "${projectDir}/envs/powb-salmon.yml"
    cpus 8
    
    input:
        refTrans: Path
    output:
        file('indexDir')
    script:
        """salmon index --no-clip \
           --threads ${task.cpus} \
           --transcripts ${refTrans} \
           --index indexDir
        """
}

process filterReads{
    conda "${projectDir}/envs/powb-fastp.yml"
    cpus 8
    
    input:
        record( repName: String, reads1: Path, reads2: Path)
    
    output:
        record(
            repName: repName,
            freads1: file("freads/${repName}_R1.fastq.gz"),
            freads2: file("freads/${repName}_R2.fastq.gz"),
            reports: files("reports/${repName}.{html,json}")
         )
    script:
        """mkdir -p freads reports
           fastp --thread ${task.cpus} \
                 --in1 ${reads1} \
                 --in2 ${reads2} \
                 --out1 "freads/${repName}_R1.fastq.gz" \
                 --out2 "freads/${repName}_R2.fastq.gz" \
                 --html reports/${repName}.html \
                 --json reports/${repName}.json \
                 --average_qual     30  \
                 --length_required  20  \
                 --cut_mean_quality 30  \
                 --cut_front            \
                 --cut_tail
        """
}

workflow{
    main:
        indexDir_ch = salmonIndex( file(params.refTrans))
        
        reads_ch = channel.fromPath(params.reads).map { path ->
            def repName = (path.simpleName =~ params.repNameRegex)[0][1]
            record(
                repName: repName,
                reads1: file( path),
                reads2: file(path.toString().replace('_R1.', '_R2.'))
            )
        }.view()
        filtered_ch = filterReads(reads_ch)
        
        publish:
            reports = filtered_ch.flatMap{r ->r.reports}
}

output{
    reports{
        path{f-> f >> 'reports/'}
    }
}

