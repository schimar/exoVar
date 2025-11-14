ruleorder: mutect2_scatter > filtermutect2calls > gather_vcfs > bgzip > snpeff > bcftools_norm

rule split_bed:
    input:
        bed= config["bed"], #"twist_rna_exome_target_regions_hg38_annotated.srtd.bed",
        ref= config["genome"] #"resources/genome.fa",
    output:
        intervals = expand("resources/intervals/{i:04d}-scattered.interval_list", i= range(config["mutect2scatter_count"]))
    conda:
      "../envs/mutect2.yaml"
    params:
      intervals_dir= "resources/intervals",
      scatter_count= config['mutect2scatter_count']
    log:
      "logs/gatk_split_bed.log"
    shell:
        """
        gatk SplitIntervals \
            -R {input.ref} \
            -L {input.bed} \
            --scatter-count {params.scatter_count} \
            -O {params.intervals_dir} \
            --subdivision-mode BALANCING_WITHOUT_INTERVAL_SUBDIVISION 2> {log}
        """
        #split -n l/{config[chunks]} {input.bed} {config[intervals_dir]}/chunk_
        #rename 's/chunk_/chunk_/' {config[intervals_dir]}/chunk_*


rule mutect2_scatter:
    input:
      ref= config["genome"],   #"resources/genome.fa",
      bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam",
      bai= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam.bai",
      ##pon= "resources/pon/hg19/somatic-b37_Mutect2-exome-panel.vcf",
      germline= "resources/pon/somatic-hg38_af-only-gnomad.hg38.vcf.gz",
      pon= "resources/pon/somatic-hg38_1000g_pon.hg38.vcf.gz",
      gnomad= "resources/pon/somatic-hg38_af-only-gnomad.hg38.vcf.gz",
      interval="resources/intervals/{chunk}-scattered.interval_list",
    output:
      vcf= "{runid}/results/mutect2/{sample}/{sample}_{chunk}.vcf.gz",
      vcf_tbi= "{runid}/results/mutect2/{sample}/{sample}_{chunk}.vcf.gz.tbi"
    wildcard_constraints:
      sample = common_constraint,
      chunk= "00[0-1][0-9]|0020"
    conda:
      "../envs/mutect2.yaml"
    params:
      extra= "--disable-read-filter MateOnSameContigOrNoMappedMateReadFilter",  
      java_mem= lambda wildcards, resources: f"-Xmx{resources.mem_mb - resources.java_mem_overhead_mb}M"
    threads: 2
    resources:
      mem_mb= 6000,
      java_mem_overhead_mb=1000,
      #tmpdir= lambda wildcards, threads, resources: f"{runid}/results/mutect2/{wildcards.sample}/tmp/"
      tmpdir= f"{runid}/results/mutect2/tmp/"
    log:
      "{runid}/logs/mutect2/{sample}_{chunk}.log"
    shell:
        """
        gatk Mutect2 \
            --java-options "{params.java_mem}" \
            -R {input.ref} \
            -I {input.bam} \
            -tumor tumor \
            --native-pair-hmm-threads {threads} {params.extra} --tmp-dir {resources.tmpdir} \
            --intervals {input.interval} \
            --panel-of-normals {input.pon} \
            --germline-resource {input.gnomad} \
            -O {output.vcf}  2> {log}
        """



rule filtermutect2calls:
    input:
        vcf=  "{runid}/results/mutect2/{sample}/{sample}_{chunk}.vcf.gz",
        tbi=  "{runid}/results/mutect2/{sample}/{sample}_{chunk}.vcf.gz.tbi",
       #"{runid}/results/mutect2/{sample}/{sample}.vcf.gz",
        ref= config["genome"]   #"resources/genome.fa",
        #f1r2= "{runid}/results/mutect2/counts/{sample}.f1r2.tar.gz"
    output:
        vcf="{runid}/results/mutect2/{sample}/fltrd/{sample}_{chunk}_fltrd.vcf.gz",
        #stats= "{runid}/results/mutect2/fltrd/stats/{sample}.stats",
    #wildcard_constraints:
    #    sample = r""  
    conda:
        "../envs/mutect2.yaml"
    log:
        "{runid}/logs/mutect2/filter/{sample}_{chunk}.log",
    params:
        extra="--max-alt-allele-count 3",  # optional arguments, see GATK docs
        java_opts="",  # optional
    resources:
        mem_mb=1024,
        #tmpdir= lambda wildcards, threads, resources: f"{runid}/results/mutect2/{wildcards.sample}/tmp/"
        tmpdir= f"{runid}/results/mutect2/tmp/"
    wrapper:
        "v5.2.1/bio/gatk/filtermutectcalls"


rule tabix_fltrd:
    input:
      vcf= "{runid}/results/mutect2/{sample}/fltrd/{sample}_{chunk}.vcf.gz",
    output:
      tbi= touch("{runid}/results/mutect2/{sample}/fltrd/{sample}_{chunk}.vcf.gz.tbi"),
    conda:
      "../envs/hts.yaml"
    log:
      "{runid}/logs/mutect2/tabix_fltrd/{sample}_{chunk}.log"
    shell: """
      tabix -p vcf {input.vcf}
      """


rule gather_vcfs:
    input:
      vcfs= lambda wildcards: expand("{runid}/results/mutect2/{sample}/fltrd/{sample}_{chunk}_fltrd.vcf.gz",
            runid=wildcards.runid,
            sample=wildcards.sample,
            chunk=[f"{i:04d}" for i in range(20)]),
      tbis= lambda wildcards: expand("{runid}/results/mutect2/{sample}/fltrd/{sample}_{chunk}_fltrd.vcf.gz.tbi",
            runid=wildcards.runid,
            sample=wildcards.sample,
            chunk=[f"{i:04d}" for i in range(20)])

      #expand("{runid}/results/mutect2/{sample}/{sample}_{chunk}.vcf.gz", chunk= [f"{i:04d}" for i in range(20)], runid= runid, sample= idkeys)
    output:
        vcf= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf.gz"   # was temp before filterByOB
    conda:
      "../envs/hts.yaml"
    log:
      "{runid}/logs/merge_vcfs/{sample}.log"
    shell:
        """
        bcftools concat -a -Oz -o {output.vcf} {input.vcfs} 2> {log}
        tabix -p vcf {output.vcf} 2>> {log}
        """


rule bgzip:
    input:
        "{runid}/results/mutect2/{sample}/fltrOB/{sample}_fob.vcf.gz"
        #"{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf.gz"
    output:
        temp("{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf")
    conda:
        "../envs/hts.yaml"
    params:
        extra="", # optional
    threads: 1
    log:
        "{runid}/logs/bgzip/{sample}.log",
    wrapper:
        "v5.5.1/bio/bgzip"


rule snpeff_download:
    output:
        # wildcard {reference} may be anything listed in `snpeff databases`
        directory("resources/snpeff/{reference}")
    log:
        "logs/snpeff/download/{reference}.log"
    conda:
        "../envs/snpeff.yaml"
    params:
        reference=  "GRCh38.p13"  # "GRCh37.p13" #"{reference}"
    # optional specification of memory usage of the JVM that snakemake will respect with global
    # resource restrictions (https://snakemake.readthedocs.io/en/latest/snakefiles/rules.html#resources)
    # and which can be used to request RAM during cluster job submission as `{resources.mem_mb}`:
    # https://snakemake.readthedocs.io/en/latest/executing/cluster.html#job-properties
    resources:
        mem_mb=1024
    wrapper:
        "v5.5.1/bio/snpeff/download"


rule snpeff:
    input:
        calls= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf",  
        #"{runid}/results/mutect2/{sample}/fltrd/{sample}.vcf.gz", # (vcf, bcf, or vcf.gz)
        db= "resources/snpeff/GRCh38.p13"  #GRCh38.p13" # path to reference db downloaded with the snpeff download wrapper
    output:
        calls= temp("{runid}/results/mutect2/{sample}/snpeff/{sample}_snpeff.vcf.gz"),   
        stats= "{runid}/results/mutect2/{sample}/snpeff/{sample}_snpeff.html",  
        csvstats= "{runid}/results/mutect2/{sample}/snpeff/{sample}_snpeff.csv", 
        #genes= "{runid}/results/mutect2/{sample}/snpeff/{sample}.genes"
    conda:
        "../envs/snpeff.yaml"
    log:
        "{runid}/logs/snpeff/{sample}.log"
    params:
        extra= "-verbose ",
        genome= config["genome_build"],    #"GRCh38.p13",
        dataDir= "/home/schimar/smk/wes/workflow/resources/snpeff", 
        javaOpts= "-XX:ParallelGCThreads=10 -Xmx4g",
    resources:
      #java_opts="-XX:ParallelGCThreads=10",
        mem_gb=8
    shell: """
        snpEff {params.javaOpts} -dataDir {params.dataDir} -csvStats {output.csvstats} -stats {output.stats} {params.extra} {params.genome} {input.calls} 2>> {log} | bcftools view -Oz > {output.calls} 2>> {log}
        """
    #wrapper:
    #    "v5.5.1/bio/snpeff/annotate"


rule bcftools_norm:
    input: 
        vcf= "{runid}/results/mutect2/{sample}/snpeff/{sample}_snpeff.vcf.gz",
        ref= config["genome"]  #"resources/genome.fa"
        #"{runid}/results/freebayes/fltrd/{sample}.vcf"
    output: 
        "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf"
    conda:
        "../envs/mutect2.yaml"
    log:
        "{runid}/logs/bcftools/norm/{sample}.log"
    shell: """
        bcftools norm -f {input.ref} -m- -o {output} {input.vcf} 2> {log}
        """

rule bgzip_norm:
    input:
        "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf"
    output:
        temp("{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf.gz")
    conda:
        "../envs/hts.yaml"
    params:
        extra="", # optional
    threads: 1
    log:
        "{runid}/logs/bgzip/{sample}.log",
    wrapper:
        "v5.5.1/bio/bgzip"


rule tabix_norm:
    input:
      vcf= "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf.gz",
    output:
      tbi= touch("{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf.gz.tbi"),
    conda:
      "../envs/hts.yaml"
    log:
      "{runid}/logs/mutect2/tabix_norm/{sample}_.log"
    shell: """
      tabix -p vcf {input.vcf}
      """


rule filter_vcf_by_bed:
    input:
        vcf= "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf.gz",
        tbi= "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf.gz.tbi",
        bed= config['bed']
    output:
        vcf= "{runid}/results/mutect2/{sample}/inbed/{sample}_inbed.vcf.gz"
#    wildcard_constraints:
#        sample = common_constraint  #"^[a-zA-Z0-9\-]+_[a-zA-Z0-9]+$"
    conda:
        "../envs/mutect2.yaml"
    log:
        "{runid}/logs/mutect2/filter_by_bed/{sample}.log"
    shell: """
        bcftools filter -R {input.bed} {input.vcf} -Oz -o {output.vcf}  2> {log}
        """



# ---------------------------------------------------------

# do not use this, as it only applies to gatk version 4.0.1.1 
#rule collectSeqArtifactMetrics:
#    input:
#      ref= config["genome"],
#      bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam",
#      bai= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam"
#    output:
#      txt= "{runid}/results/qc/seqArtifactMetrics/{sample}/artifact_metrics.pre_adapter_detail_metrics"
#      #metrics= "{runid}/results/qc/seqArtifactMetrics/{sample}_artifact_metrics"
#    conda:
#      "../envs/hts.yaml"
#    params:
#      outDirStem= "{runid}/results/qc/seqArtifactMetrics/{sample}/artifact_metrics",
#      #java_mem= lambda wildcards, resources: f"-Xmx{resources.mem_mb - resources.java_mem_overhead_mb}M",
#      tmpdir= "{runid}/results/qc/seqArtifactMetrics/{sample}"
#    threads: 16
#    #resources: 
#      #mem_mb= 6000,
#      #java_mem_overhead_mb=1000,
#    log:
#      "{runid}/logs/qc/picard/{sample}_seqArtifact.log"
#    shell: """
#      picard -Xmx6g -XX:ParallelGCThreads=16 CollectSequencingArtifactMetrics -I {input.bam} -R {input.ref} -O {params.outDirStem} --TMP_DIR {params.tmpdir} 2> {log}
#      """
#    # -Xmx={params.mem}     -XX:ParallelGCThreads={params.nthreads} 
#
#
#rule filterByOB:
#    input: 
#      vcf= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf.gz",
#      metrics= "{runid}/results/qc/seqArtifactMetrics/{sample}/artifact_metrics.pre_adapter_detail_metrics"
#    output: 
#      vcf= "{runid}/results/mutect2/{sample}/fltrOB/{sample}_fob.vcf.gz"
#    conda:
#      "../envs/mutect2.yaml"
#    params:
#      am= "C/A,T/G",    # FFPE, for OxoG use 'G/T' 
#      tmpdir= "{runid}/results/mutect2/{sample}/fltrOB/"
#    threads: 12
#    log:
#      "{runid}/logs/mutect2/fob/{sample}.log"
#    shell: """
#      gatk FilterByOrientationBias -V {input.vcf} --AM {params.am} -P {input.metrics} -O {output.vcf} 2> {log}
#    """


