
#rule mutect2:
#    input:
#        fasta= "resources/genome.fa",
#        map= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",
#        bai= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam.bai",
#        germline= "resources/pon/somatic-hg38_af-only-gnomad.hg38.vcf.gz",
#        pon= "resources/pon/somatic-hg38_1000g_pon.hg38.vcf.gz"
#    output:
#        vcf= "{runid}/results/mutect2/{sample}/{sample}.vcf.gz",
#        #f1r2= "{runid}/results/mutect2/counts/{sample}.f1r2.tar.gz"
#    wildcard_constraints:
#        sample = r""  #r"[dedupe\/]"  #common_constraint  #"^[a-zA-Z0-9\-]+_[a-zA-Z0-9]+$"
#    conda:
#        "../envs/mutect2.yaml"
#    params:
#        extra= "",  #"native-pair-hmm-threads 8",
#        useparallelgc = True
#    threads: 16
#    resources:
#        mem_mb= 32768,
#        java_mem_overhead_mb=2048,
#        #tmpdir= lambda wildcards, threads, resources: f"{runid}/results/mutect2/{wildcards.sample}/tmp/"
#        tmpdir= f"{runid}/results/mutect2/tmp/"
#    log:
#        "{runid}/logs/mutect2/{sample}.log",
#    wrapper:
#        "v5.2.1/bio/gatk/mutect"


rule mutect2:
    input:
        ref= "resources/genome.fa",
        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",
        bai= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam.bai",
        germline= "resources/pon/somatic-hg38_af-only-gnomad.hg38.vcf.gz",
        pon= "resources/pon/somatic-hg38_1000g_pon.hg38.vcf.gz"
    output:
        vcf= "{runid}/results/mutect2/{sample}/{sample}.vcf.gz",
        #f1r2= "{runid}/results/mutect2/counts/{sample}.f1r2.tar.gz"
    wildcard_constraints:
        sample = r""  #r"[dedupe\/]"  #common_constraint  #"^[a-zA-Z0-9\-]+_[a-zA-Z0-9]+$"
    conda:
        "../envs/mutect2.yaml"
    params:
        extra= "--disable-read-filter MateOnSameContigOrNoMappedMateReadFilter",  
        java_mem=lambda wildcards, resources: f"-Xmx{resources.mem_mb - resources.java_mem_overhead_mb}M"
    threads: 16
    resources:
        mem_mb= 65536,
        java_mem_overhead_mb=8192,
        #tmpdir= lambda wildcards, threads, resources: f"{runid}/results/mutect2/{wildcards.sample}/tmp/"
        tmpdir= f"{runid}/results/mutect2/tmp/"
    log:
        "{runid}/logs/mutect2/{sample}.log",
    shell: """
        gatk --java-options "{params.java_mem}" Mutect2 --input {input.bam} --reference {input.ref}  --germline-resource {input.germline} --panel-of-normals {input.pon} --native-pair-hmm-threads {threads} {params.extra} --tmp-dir {resources.tmpdir} --output {output.vcf} 2> {log}
        """


rule gatk_filtermutect2calls:
    input:
        vcf= "{runid}/results/mutect2/{sample}/{sample}.vcf.gz",
        ref= "resources/genome.fa",
        #f1r2= "{runid}/results/mutect2/counts/{sample}.f1r2.tar.gz"
    output:
        vcf= "{runid}/results/mutect2/{sample}/fltrd/{sample}.vcf.gz",
        #stats= "{runid}/results/mutect2/fltrd/stats/{sample}.stats",
    wildcard_constraints:
        sample = r""  #r"[inbed\/]" #common_constraint  #"^[a-zA-Z0-9\-]+_[a-zA-Z0-9]+$"
    conda:
        "../envs/mutect2.yaml"
    log:
        "{runid}/logs/mutect2/filter/{sample}.log",
    params:
        extra="--max-alt-allele-count 3",  # optional arguments, see GATK docs
        java_opts="",  # optional
    resources:
        mem_mb=1024,
        #tmpdir= lambda wildcards, threads, resources: f"{runid}/results/mutect2/{wildcards.sample}/tmp/"
        tmpdir= f"{runid}/results/mutect2/tmp/"
    wrapper:
        "v5.2.1/bio/gatk/filtermutectcalls"

rule filter_vcf_by_bed:
    input:
        vcf= "{runid}/results/mutect2/{sample}/fltrd/{sample}.vcf.gz",
        bed= config['bed']
    output:
        vcf= "{runid}/results/mutect2/{sample}/fltrd/inbed/{sample}.vcf.gz"
#    wildcard_constraints:
#        sample = common_constraint  #"^[a-zA-Z0-9\-]+_[a-zA-Z0-9]+$"
    conda:
        "../envs/mutect2.yaml"
    log:
        "{runid}/logs/mutect2/filter_by_bed/{sample}.log"
    shell: """
        bcftools filter -R {input.bed} {input.vcf} -Oz -o {output.vcf}  2> {log}
        """
        #--gzvcf {input.vcf} --bed {input.bed} --recode --keep-INFO-all --stdout > {output.vcf} 2> {log}

rule bgzip:
    input:
        "{runid}/results/mutect2/{sample}/fltrd/inbed/{sample}.vcf.gz"
    output:
        "{runid}/results/mutect2/{sample}/fltrd/inbed/{sample}.vcf"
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
        reference= "GRCh38.p13"   #"{reference}"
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
        calls= "{runid}/results/mutect2/{sample}/fltrd/inbed/{sample}.vcf",  
        #"{runid}/results/mutect2/{sample}/fltrd/inbed/{sample}.vcf.gz", # (vcf, bcf, or vcf.gz)
        db= "resources/snpeff/GRCh38.p13" # path to reference db downloaded with the snpeff download wrapper
    output:
        calls= "{runid}/results/mutect2/{sample}/snpeff/{sample}.vcf.gz",   
        stats= "{runid}/results/mutect2/{sample}/snpeff/{sample}.html",  
        csvstats= "{runid}/results/mutect2/{sample}/snpeff/{sample}.csv", 
        #genes= "{runid}/results/mutect2/{sample}/snpeff/{sample}.genes"
    conda:
        "../envs/snpeff.yaml"
    log:
        "{runid}/logs/snpeff/{sample}.log"
    params:
        extra= "-verbose ",
        genome= "GRCh38.p13",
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
        vcf= "{runid}/results/mutect2/{sample}/snpeff/{sample}.vcf.gz",
        ref= "resources/genome.fa"
        #"{runid}/results/freebayes/fltrd/{sample}.vcf"
    output: 
        "{runid}/results/mutect2/{sample}/norm/{sample}.vcf"
    conda:
        "../envs/mutect2.yaml"
    log:
        "{runid}/logs/bcftools/norm/{sample}.log"
    shell: """
        bcftools norm -f {input.ref} -m- -o {output} {input.vcf} 2> {log}
        """



#### ------------------------------------------------------------------------------
#### ------------------------------------------------------------------------------
# freebayes  
rule freebayes:
    input:
        alns= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",
        idxs= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam.bai",
        #pon= "resources/pon/somatic-hg38_1000g_pon.hg38.vcf.gz",
        ref="resources/genome.fa",
        #regions= config['bed'].split('.')[0] + ".srtd.mrgd.bed"
    output:
        vcf="{runid}/results/freebayes/{sample}.vcf.gz",
    conda:
      "../envs/freebayes.yaml"
    log:
        "{runid}/logs/freebayes/{sample}.log",
    params:
      normalize = "-a",
      chunksize= 1000000,
      extra = "--genotype-qualities"  # -P resources/pon/somatic-hg38_1000g_pon.hg38.vcf.gz"
      #extra= "" #"-t " + config['bed']
    threads: 58
    resources:
        mem_gb=250,
    wrapper:
        "v4.7.2/bio/freebayes"


rule tabix_vcf:
    input: 
      "{runid}/results/freebayes/{sample}.vcf.gz"
    output:
      "{runid}/results/freebayes/{sample}.vcf.gz.tbi"
    conda:
      "../envs/freebayes.yaml"
    log:
      "{runid}/logs/tabix_vcf/{sample}.log"
    shell: """
      tabix -p vcf {input}
      """

rule bcftools_index:
    input:
        "{runid}/results/freebayes/{sample}.vcf.gz",
    output:
        "{runid}/results/freebayes/{sample}.vcf.gz.csi",
    conda:
        "../envs/freebayes.yaml"
    log:
        "{runid}/logs/bcftools/index/index/{sample}.log",
    params:
        extra="",  # optional parameters for bcftools index
    wrapper:
        "v5.5.1/bio/bcftools/index"


rule bcftools_isec:
    input:
        vcf = "{runid}/results/freebayes/{sample}.vcf.gz",
        idx = "{runid}/results/freebayes/{sample}.vcf.gz.csi",
        pon = "resources/pon/somatic-hg38_1000g_pon.hg38.vcf.gz"
    output: 
      "{runid}/results/freebayes/post_pon/{sample}.vcf.gz"
    conda:
      "../envs/freebayes.yaml"
    log:
      "{runid}/logs/bcftools/isec/{sample}.log"
    params:
      extra = ""
    threads: 1
    shell:"""
      bcftools isec -C -O z -w 1 {input.vcf} {input.pon} -o {output} 2> {log}
      """


rule vcffilter:
    input:
      "{runid}/results/freebayes/post_pon/{sample}.vcf.gz"
    output:
      "{runid}/results/freebayes/fltrd/{sample}.vcf.gz"
    conda:
      "../envs/freebayes.yaml"
    log:
      "{runid}/logs/vcflib/vcffilter/{sample}.log"
    params:
      extra = "QUAL > 20 & DP > 10 & MQM > 30"
    threads: 1
    #resources:
    shell:"""
      zcat {input} | vcffilter -f "QUAL > 20 & DP > 10 & MQM > 30" | gzip -9 > {output} 2> {log} 
      """

## AF > 3%
## SQ (somatic quality ???) > 3
## BQ > 20
## fragment length > 10000
## systematic noise (AQ) > 60

#### ------------------------------------------------------------------------------
#### ------------------------------------------------------------------------------




#rule generateFreebayesRegions:
#    input:
#        ref_idx = "resources/genome.hpylo.fa",  #reference,
#        index = "resources/genome.hpylo.fa.fai",
#        #bams = expand("resources/alignments/{sample}.bam", sample=samples)
#    output:
#        regions = expand("resources/regions/cp573_Insert_Final_sorted.bed", 
#    log:
#        "{runid}/logs/generateFreebayesRegions.log"
#    params:
#        chroms = chroms,
#        chunks = chunks
#    conda:
#        "../envs/freebayes-env.yaml"
#    script:
#        # "../scripts/GenerateFreebayesRegions.R" # This is located in the scripts/ directory of freebayes
#        "scripts/fasta_generate_regions.py --chunks --bed resources/regions/genome --chromosome {params.chroms} {input.index} {params.chunks}"

#rule freebayes:
#    input:
#        bams = expand("resources/alignments/{sample}.bam", sample=samples),
#        index = expand("resources/alignments/{sample}.bam.bai", sample=samples),
#        ref = reference,
#        samples = bamlist,
#        regions = "resources/regions/genome.{chrom}.region.{i}.bed"
#    output:
#        temp("{runid}/results/variants/vcfs/{chrom}/variants.{i}.vcf")
#    log:
#        "{runid}/logs/VariantCallingFreebayes/{chrom}.{i}.log"
#    conda:
#        "../envs/freebayes-env.yaml"
#    threads:1
#    shell:	"freebayes -f {input.ref} -t {input.regions} -L {input.samples} > {output} 2> {log}"





#rule deepvariant:
#    input:
#        bam="{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",
#        ref= "resources/genome.fa"
#    output:
#        vcf="{runid}/results/deepvariant/{sample}.vcf.gz"
#    params:
#        model="wgs",   # {wgs, wes, pacbio, hybrid}
#        sample_name=lambda w: w.sample, # optional
#        extra=""
#    conda:
#        "../envs/deepvariant.yaml"
#    threads: 2
#    log:
#        "{runid}/logs/deepvariant/{sample}/stdout.log"
#    wrapper:
#        "v4.7.2/bio/deepvariant"
