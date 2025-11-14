#ruleorder: bwa_mem2 > sambamba_markdup
#ruleorder: bed_cov > median_cov
#ruleorder: dedupe_bed_cov > dedupe_median_cov
#ruleorder: genomecov > dedupe_genomecov
#ruleorder: flagstat > flagstat_dedupe
#ruleorder: collectHs > collectHs_dedupe


# -------------------------------------------------------

#rule bwa_mem2:
#    input:
#        reads=["reads/{sample}.1.fastq", "reads/{sample}.2.fastq"],
#        # Index can be a list of (all) files created by bwa, or one of them
#        idx=multiext("genome.fasta", ".amb", ".ann", ".bwt.2bit.64", ".pac"),
#    output:
#        "mapped/{sample}.bam",
#    log:
#        "logs/bwa_mem2/{sample}.log",
#    params:
#        extra=r"-R '@RG\tID:{sample}\tSM:{sample}'",
#        sort="none",  # Can be 'none', 'samtools', or 'picard'.
#        sort_order="coordinate",  # Can be 'coordinate' (default) or 'queryname'.
#        sort_extra="",  # Extra args for samtools/picard sorts.
#    threads: 8
#    wrapper:
#        "v3.4.1/bio/bwa-mem2/mem"

rule bwa_mem2_mem:
    input:
      reads=["{runid}/results/reads/cat/{sample}_R1_cat.fq.gz", "{runid}/results/reads/cat/{sample}_R2_cat.fq.gz"],
        #reads=["{runid}/results/reads/clumpify/{sample}_R1_clumps.fq.gz", "{runid}/results/reads/clumpify/{sample}_R2_clumps.fq.gz"],
        # Index needs to be a list of all index files created by bwa
        ref= "resources/genome.fa",
        idx=multiext("resources/genome.fa", ".amb", ".ann", ".bwt.2bit.64", ".pac", ".0123"),
    output:
        "{runid}/results/reads/bwa_mem2/{sample}.bam",
    conda:
      "../envs/hts.yaml"
    wildcard_constraints:
      sample = common_constraint  
    log:
        "{runid}/logs/bwa_mem2/{sample}.log",
    params:
        extra=r"-R '@RG\tID:{sample}\tSM:{sample}'",
        sort="samtools",  # Can be 'none', 'samtools', or 'picard'.
        sort_order="coordinate",  # Can be 'coordinate' (default) or 'queryname'.
        sort_extra="",  # Extra args for samtools/picard sorts.
        #tmpdir= "{runid}/results/reads/bwa_mem2/{sample}/"
    threads: 16
    resources:
      tmpdir= f"{runid}/results/reads/bwa_mem2/tmp/",
      mem_gb=40
    wrapper:
        "v4.7.2/bio/bwa-mem2/mem"
    #shell: """
    #    mkdir {params.tmpdir} 
    #    (bwa-mem2 mem -t {threads} {params.extra} {input.ref} {input.reads} | samtools sort --threads {threads} -T {params.tmpdir} > {output} ) 2> {log} 
    #    rm -rf {params.tmpdir}
    #    """



rule sambamba_markdup:
    input:
        "{runid}/results/reads/bwa_mem2/{sample}.bam",
    output:
        "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam",
    conda:
      "../envs/hts.yaml"
    wildcard_constraints:
      sample = common_constraint
    priority: 20
    params:
        extra=""#"-r"  # optional parameters
    log:
        "{runid}/logs/sambamba-markdup/{sample}.log"
    threads: 8
    wrapper:
        "v5.5.0/bio/sambamba/markdup"


#rule crossmap:
#    input:
#      bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam",
#      chain = "resources/hg19ToHg38.over.chain.gz"
#    output:
#      "{runid}/results/reads/bwa_mem2/dedupe/{sample}_crossmap.bam"
#    conda:
#      "../envs/crossmap.yaml"
#    wildcard_constraints:
#      sample = common_constraint
#    params:
#      out_no_ending = "{runid}/results/reads/bwa_mem2/dedupe/{sample}_crossmap",
#      insertSize = ""
#    log:
#      "{runid}/logs/crossmap/{sample}.log"
#    threads: 8
#    shell: """
#      CrossMap bam -a {input.chain} {input.bam} {params.out_no_ending} > {log} 2>&1
#      """


#rule sambamba_sort: # sort & dedupe the crossmap output
#    input:
#        "{runid}/results/reads/bwa_mem2/dedupe/{sample}_crossmap.bam"
#    output:
#        srt_ddp = temp("{runid}/results/reads/bwa_mem2/dedupe/cmap/{sample}_crossmap.srtd_ddp.bam"),
#        srt = temp("{runid}/results/reads/bwa_mem2/dedupe/cmap/{sample}_crossmap.srtd.bam")
#    conda:
#        "../envs/hts.yaml"
#    params:
#      sort_out= "{runid}/results/reads/bwa_mem2/dedupe/cmap/{sample}_crossmap.srtd.bam"
#        ""  # optional parameters
#    log:
#        "{runid}/logs/sambamba-sort-dedupe/{sample}.log"
#    threads: 8
#    shell: """
#      sambamba sort -t {threads} --tmpdir={runid}/results/tmp -o {params.sort_out} {input}  >> {log} 2>&1 
#      sambamba markdup -t {threads} --tmpdir={runid}/results/tmp  {params.sort_out} {output.srt_ddp} >> {log} 2>&1
#      """
#    #wrapper:
#    #    "v5.5.0/bio/sambamba/sort"

rule sambamba_index:
    input:
      #"{runid}/results/reads/bwa_mem2/dedupe/cmap/{sample}_crossmap.srtd_ddp.bam"
      "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam"
    output:
      #"{runid}/results/reads/bwa_mem2/dedupe/cmap/{sample}_crossmap.srtd_ddp.bam.bai"
      "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam.bai"
    conda:
        "../envs/hts.yaml"
    wildcard_constraints:
      sample = common_constraint
    params:
        extra=""  # optional parameters
    log:
        "{runid}/logs/sambamba-index/{sample}.log"
    threads: 8
    wrapper:
        "v5.5.0/bio/sambamba/index"


rule flagstat_dedupe:
    input:
        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam",
    output:
        "{runid}/results/reads/bwa_mem2/dedupe/{sample}.fs.txt",
    conda:
      "../envs/hts.yaml"
    log:
        "{runid}/logs/samtools/{sample}.dedupe.fs.log",
    shell:
        """
        samtools flagstat {input} > {output}  2> {log} 
        """




# -------------------------------------------------------


#rule sambamba_index:
#    input:
#        "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",
#    output:
#        "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam.bai",
#    conda:
#      "../envs/hts.yaml"
#    #wildcard_constraints:
#    #    sample = common_constraint
#    log:
#        "{runid}/logs/sambamba_index/{sample}.log",
#    params:
#        extra="",  # optional params string
#    threads: 8  # This value - 1 will be sent to -@
#    wrapper:
#        "v4.7.2/bio/sambamba/index"



#rule samtools_index_dedupe:
#    input:
#        "{runid}/results/mapped/dedupe/{sample}.bam",
#    output:
#        "{runid}/results/mapped/dedupe/{sample}.bam.bai",
#    wildcard_constraints:
#        sample = common_constraint
#    log:
#        "{runid}/logs/samtools_index/{sample}.log",
#    params:
#        extra="",  # optional params string
#    threads: 4  # This value - 1 will be sent to -@
#    wrapper:
#        "v2.0.0/bio/samtools/index"
#
#
#
#
#rule genomecov:
#    input:
#        "{runid}/results/mapped/{sample}.bam",
#    output:
#        "{runid}/results/cov/{sample}.gcov.bed",
#    params:
#        extra = "-c"
#    log:
#        "{runid}/logs/bedtools/{sample}.genomecov.log",
#    shell:
#        """
#        bedtools genomecov -d -split -ibam {input} > {output}
#        """
#
#
#rule dedupe_genomecov:
#    input:
#        "{runid}/results/mapped/dedupe/{sample}.bam",
#    output:
#        "{runid}/results/cov/dedupe/{sample}.gcov.bed",
#    params:
#        extra = "-c"
#    log:
#        "{runid}/logs/bedtools/{sample}.dedupe.genomecov.log",
#    shell:
#        """
#        bedtools genomecov -d -split -ibam {input} > {output}
#        """
#
#
#rule bed_cov:
#    input:
#        bam= "{runid}/results/mapped/{sample}.bam",
#        bed= "resources/cp573_Insert_Final_sorted.bed",
#    output:
#        "{runid}/results/cov/{sample}.cov.bed",
#    wildcard_constraints:
#        sample = common_constraint
#    log:
#        "{runid}/logs/bedtools/{sample}.cov.log",
#    shell:
#        """
#        bedtools coverage -abam {input.bam} -b {input.bed} -counts > {output}
#        """
#
#rule dedupe_bed_cov:
#    input:
#        bam= "{runid}/results/mapped/dedupe/{sample}.bam",
#        bed= "resources/cp573_Insert_Final_sorted.bed",
#    output:
#        "{runid}/results/cov/dedupe/{sample}.cov.bed",
#    wildcard_constraints:
#        sample = common_constraint
#    log:
#        "{runid}/logs/bedtools/{sample}.cov.dedupe.log",
#    shell:
#        """
#        bedtools coverage -abam {input.bam} -b {input.bed} -counts > {output}
#        """
#
#rule median_cov:
#    input:
#        cov = "{runid}/results/cov/{sample}.cov.bed",
#        gcov = "{runid}/results/cov/{sample}.gcov.bed",
#    output:
#        cov = "{runid}/results/cov/{sample}.m
