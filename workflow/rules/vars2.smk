ruleorder: mutect2_scatter > gather_vcfs > merge_mutect_stats > learn_read_orientation > get_pileup_summaries > calculate_contamination > filtermutect2calls > bgzip > snpeff > bcftools_norm

rule split_bed:
    input:
        bed= config["bed"],
        ref= config["genome"]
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


rule mutect2_scatter:
    input:
        ref= config["genome"],
        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam",
        bai= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam.bai",
        germline= "resources/pon/somatic-hg38_af-only-gnomad.hg38.vcf.gz",
        pon= "resources/pon/somatic-hg38_1000g_pon.hg38.vcf.gz",
        gnomad= "resources/pon/somatic-hg38_af-only-gnomad.hg38.vcf.gz",
        interval="resources/intervals/{chunk}-scattered.interval_list",
    output:
        vcf= "{runid}/results/mutect2/{sample}/scatter/{sample}_{chunk}.vcf.gz",
        vcf_tbi= "{runid}/results/mutect2/{sample}/scatter/{sample}_{chunk}.vcf.gz.tbi",
        vcf_stats= "{runid}/results/mutect2/{sample}/scatter/{sample}_{chunk}.vcf.gz.stats",
        f1r2= "{runid}/results/mutect2/{sample}/scatter/{sample}_{chunk}.f1r2.tar.gz"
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
            --native-pair-hmm-threads {threads} {params.extra} \
            --tmp-dir {resources.tmpdir} \
            --intervals {input.interval} \
            --panel-of-normals {input.pon} \
            --germline-resource {input.gnomad} \
            --f1r2-tar-gz {output.f1r2} \
            -O {output.vcf} 2> {log}
        """


rule gather_vcfs:
    input:
        vcfs= lambda wildcards: expand("{runid}/results/mutect2/{sample}/scatter/{sample}_{chunk}.vcf.gz",
            runid=wildcards.runid,
            sample=wildcards.sample,
            chunk=[f"{i:04d}" for i in range(config["mutect2scatter_count"])]),
        tbis= lambda wildcards: expand("{runid}/results/mutect2/{sample}/scatter/{sample}_{chunk}.vcf.gz.tbi",
            runid=wildcards.runid,
            sample=wildcards.sample,
            chunk=[f"{i:04d}" for i in range(config["mutect2scatter_count"])])
    output:
        vcf= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf.gz",
        tbi= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf.gz.tbi"
    conda:
        "../envs/hts.yaml"
    log:
        "{runid}/logs/merge_vcfs/{sample}.log"
    shell:
        """
        bcftools concat -a -Oz -o {output.vcf} {input.vcfs} 2> {log}
        tabix -p vcf {output.vcf} 2>> {log}
        """


rule merge_mutect_stats:
    input:
        stats= lambda wildcards: expand("{runid}/results/mutect2/{sample}/scatter/{sample}_{chunk}.vcf.gz.stats",
            runid=wildcards.runid,
            sample=wildcards.sample,
            chunk=[f"{i:04d}" for i in range(config["mutect2scatter_count"])])
    output:
        stats= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.stats"
    conda:
        "../envs/mutect2.yaml"
    params:
        stats_inputs= lambda wildcards, input: " ".join([f"-stats {s}" for s in input.stats])
    log:
        "{runid}/logs/mutect2/merge_stats/{sample}.log"
    shell:
        """
        gatk MergeMutectStats \
            {params.stats_inputs} \
            -O {output.stats} 2> {log}
        """


rule learn_read_orientation:
    input:
        f1r2= lambda wildcards: expand("{runid}/results/mutect2/{sample}/scatter/{sample}_{chunk}.f1r2.tar.gz",
            runid=wildcards.runid,
            sample=wildcards.sample,
            chunk=[f"{i:04d}" for i in range(config["mutect2scatter_count"])])
    output:
        model= "{runid}/results/mutect2/{sample}/orientation/{sample}_read-orientation-model.tar.gz"
    conda:
        "../envs/mutect2.yaml"
    params:
        f1r2_inputs= lambda wildcards, input: " ".join([f"-I {f}" for f in input.f1r2])
    log:
        "{runid}/logs/mutect2/learn_orientation/{sample}.log"
    shell:
        """
        gatk LearnReadOrientationModel \
            {params.f1r2_inputs} \
            -O {output.model} 2> {log}
        """


rule get_pileup_summaries:
    input:
        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam",
        bai= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam.bai",
        variants= "resources/pon/somatic-hg38_small_exac_common_3.hg38.vcf.gz",  # You'll need this resource
        intervals= "resources/pon/somatic-hg38_small_exac_common_3.hg38.vcf.gz"  # Same file for -L
    output:
        table= "{runid}/results/mutect2/{sample}/contamination/{sample}_pileups.table"
    conda:
        "../envs/mutect2.yaml"
    params:
        java_mem= lambda wildcards, resources: f"-Xmx{resources.mem_mb - 500}M"
    resources:
        mem_mb= 4000
    log:
        "{runid}/logs/mutect2/pileup_summaries/{sample}.log"
    shell:
        """
        gatk GetPileupSummaries \
            --java-options "{params.java_mem}" \
            -I {input.bam} \
            -V {input.variants} \
            -L {input.intervals} \
            -O {output.table} 2> {log}
        """


rule calculate_contamination:
    input:
        table= "{runid}/results/mutect2/{sample}/contamination/{sample}_pileups.table"
    output:
        contamination= "{runid}/results/mutect2/{sample}/contamination/{sample}_contamination.table",
        segmentation= "{runid}/results/mutect2/{sample}/contamination/{sample}_segments.table"
    conda:
        "../envs/mutect2.yaml"
    log:
        "{runid}/logs/mutect2/calculate_contamination/{sample}.log"
    shell:
        """
        gatk CalculateContamination \
            -I {input.table} \
            -tumor-segmentation {output.segmentation} \
            -O {output.contamination} 2> {log}
        """


rule filtermutect2calls:
    input:
        vcf= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf.gz",
        tbi= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf.gz.tbi",
        ref= config["genome"],
        stats= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.stats",
        orientation_model= "{runid}/results/mutect2/{sample}/orientation/{sample}_read-orientation-model.tar.gz",
        contamination= "{runid}/results/mutect2/{sample}/contamination/{sample}_contamination.table",
        segmentation= "{runid}/results/mutect2/{sample}/contamination/{sample}_segments.table"
    output:
        vcf= "{runid}/results/mutect2/{sample}/filtered/{sample}_filtered.vcf.gz",
        tbi= "{runid}/results/mutect2/{sample}/filtered/{sample}_filtered.vcf.gz.tbi",
        stats= "{runid}/results/mutect2/{sample}/filtered/{sample}_filtered.vcf.gz.filteringStats.tsv"
    conda:
        "../envs/mutect2.yaml"
    params:
        java_mem= lambda wildcards, resources: f"-Xmx{resources.mem_mb - 500}M",
        extra= "--max-alt-allele-count 3"
    resources:
        mem_mb= 4000,
        tmpdir= f"{runid}/results/mutect2/tmp/"
    log:
        "{runid}/logs/mutect2/filter/{sample}.log"
    shell:
        """
        gatk FilterMutectCalls \
            --java-options "{params.java_mem}" \
            -R {input.ref} \
            -V {input.vcf} \
            --stats {input.stats} \
            --ob-priors {input.orientation_model} \
            --contamination-table {input.contamination} \
            --tumor-segmentation {input.segmentation} \
            {params.extra} \
            --tmp-dir {resources.tmpdir} \
            -O {output.vcf} 2> {log}
        """


rule bgzip:
    input:
        "{runid}/results/mutect2/{sample}/filtered/{sample}_filtered.vcf.gz"
    output:
        temp("{runid}/results/mutect2/{sample}/filtered/{sample}_filtered.vcf")
    conda:
        "../envs/hts.yaml"
    params:
        extra="",
    threads: 1
    log:
        "{runid}/logs/bgzip/{sample}.log",
    wrapper:
        "v5.5.1/bio/bgzip"


rule snpeff_download:
    output:
        directory("resources/snpeff/{reference}")
    log:
        "logs/snpeff/download/{reference}.log"
    conda:
        "../envs/snpeff.yaml"
    params:
        reference= "GRCh38.p13"
    resources:
        mem_mb=1024
    wrapper:
        "v5.5.1/bio/snpeff/download"


rule snpeff:
    input:
        calls= "{runid}/results/mutect2/{sample}/filtered/{sample}_filtered.vcf",  
        db= "resources/snpeff/GRCh38.p13"
    output:
        calls= temp("{runid}/results/mutect2/{sample}/snpeff/{sample}_snpeff.vcf.gz"),   
        stats= "{runid}/results/mutect2/{sample}/snpeff/{sample}_snpeff.html",  
        csvstats= "{runid}/results/mutect2/{sample}/snpeff/{sample}_snpeff.csv"
    conda:
        "../envs/snpeff.yaml"
    log:
        "{runid}/logs/snpeff/{sample}.log"
    params:
        extra= "-verbose ",
        genome= config["genome_build"],
        dataDir= "/home/schimar/smk/wes/workflow/resources/snpeff", 
        javaOpts= "-XX:ParallelGCThreads=10 -Xmx4g"
    resources:
        mem_gb=8
    shell:
        """
        snpEff {params.javaOpts} -dataDir {params.dataDir} \
            -csvStats {output.csvstats} -stats {output.stats} \
            {params.extra} {params.genome} {input.calls} 2>> {log} | \
            bcftools view -Oz > {output.calls} 2>> {log}
        """


rule bcftools_norm:
    input: 
        vcf= "{runid}/results/mutect2/{sample}/snpeff/{sample}_snpeff.vcf.gz",
        ref= config["genome"]
    output: 
        "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf"
    conda:
        "../envs/mutect2.yaml"
    log:
        "{runid}/logs/bcftools/norm/{sample}.log"
    shell:
        """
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
        extra="",
    threads: 1
    log:
        "{runid}/logs/bgzip/{sample}_norm.log",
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
        "{runid}/logs/mutect2/tabix_norm/{sample}.log"
    shell:
        """
        tabix -p vcf {input.vcf}
        """


rule filter_vcf_by_bed:
    input:
        vcf= "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf.gz",
        tbi= "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf.gz.tbi",
        bed= config['bed']
    output:
        vcf= "{runid}/results/mutect2/{sample}/inbed/{sample}_inbed.vcf.gz"
    conda:
        "../envs/mutect2.yaml"
    log:
        "{runid}/logs/mutect2/filter_by_bed/{sample}.log"
    shell:
        """
        bcftools filter -R {input.bed} {input.vcf} -Oz -o {output.vcf} 2> {log}
        """
