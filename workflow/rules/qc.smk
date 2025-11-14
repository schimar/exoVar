
rule targetcov_bed:
    input:
        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",
        bed= config["bed"].split('.')[0] + ".srtd.bed",     #"resources/twist_rna_exome_target_regions_hg38_annotated.srtd.bed",
        genord="resources/genome.txt"
    output:
        "{runid}/results/qc/bedtools/{sample}/bcov.tsv"
    conda:
      "../envs/hts.yaml"
    log: "{runid}/logs/bedtools/{sample}.cov.log"
    threads: 57
    resources:
        mem_gb = 242
    priority: 2
    shell:"""
        bedtools coverage -a {input.bed} -b {input.bam} -g {input.genord} -sorted -d > {output} 2> {log}
        #coverageBed -b {input.bam} -a {input.bed} -split -d -sorted > {output} 2> {log}
        """

rule targetcov_hist:
    input:
        "{runid}/results/qc/bedtools/{sample}/bcov.tsv"
    output:
        "{runid}/results/qc/bedtools/{sample}/bcov.hist.png"
    conda:
        "../envs/hts.yaml"
    params:
        extra= "--logy",  # one of --logy, --density or ""
        bins= 100
    log:
        "{runid}/logs/bedtools/{sample}.cov.hist.log"
    shell: """
        python scripts/cov_hist.py {input} --output {output} --bins {params.bins} {params.extra} 2> {log}
        """


rule vcf_stats:
    input:
        vcf= "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf",
        filteringStats = "{runid}/results/mutect2/{sample}/filtered/{sample}_filtered.vcf.gz.filteringStats.tsv"
    output:
        "{runid}/results/qc/vcf_stats/{sample}.tsv"
    conda:
        "../envs/pyVCFdat.yaml"
    log:
        "{runid}/logs/vcf_stats/{sample}.log"
    shell: """
        python scripts/vcfStats.py -vcf {input.vcf} -s {wildcards.sample} -f {input.filteringStats} > {output} 2> {log}
        """

rule cat_vcf_stats:
    input: expand("{runid}/results/qc/vcf_stats/{sample}.tsv", runid= runid, sample= idkeys)
    output: "{runid}/results/qc/vcf_stats.tsv"
    shell:
        "awk 'NR==1 || FNR>1' {input} > {output}"



rule vcf_artifacts_tmb:
    input:
        "{runid}/results/tmb/{sample}/nonsyn/tmb.vcf"
    output:
        "{runid}/results/qc/artifactStats/{sample}_tmb.tsv"
    conda:
        "../envs/pyVCFdat.yaml"
    log:
        "{runid}/logs/artifactStats/{sample}_tmb.log"
    shell: """
        python scripts/vcf_artifacts.py -i {input} -s {wildcards.sample} > {output} 2> {log}
        """


rule cat_artifactStats_tmb:
    input: expand("{runid}/results/qc/artifactStats/{sample}_tmb.tsv", runid= runid, sample= idkeys)
    output: "{runid}/results/qc/artifactStats_tmb.tsv"
    shell:
        "awk 'NR==1 || FNR>1' {input} > {output}"


rule cov_n10:
    input:
        cov = "{runid}/results/qc/bedtools/{sample}/bcov.tsv",
        genes = "resources/winters_and_cegat_genes.tsv"
    output:
        "{runid}/results/qc/n10_cov/{sample}.n10.tsv"
    conda:
      "../envs/hts.yaml"
    log: "{runid}/logs/bedtools/{sample}.cov_n10.log"
    threads: 6
    shell: """
        python scripts/clinFuseCov.py -c {input.cov} -d {input.genes} > {output} 2> {log}
        """

rule targetcov_perc:
    input:
        "{runid}/results/qc/bedtools/{sample}/bcov.tsv"
    output:
        "{runid}/results/qc/bedtools/{sample}/bcov.perc.tsv"
    log: "{runid}/logs/bedtools/{sample}.awk.log"
    conda:
      "../envs/hts.yaml"
    threads: 14
    priority: 0
    shell: """
        awk '{{if ($6 > 0) sum += 1}} END {{print (sum / NR) * 100}}' {input} | tr ',' '.' > {output} 2> {log}
        """


rule clumpify_opt_dup:
    input:
        r1= "{runid}/results/qc/clumpify/{sample}_R1.fq.gz",
        r2= "{runid}/results/qc/clumpify/{sample}_R2.fq.gz"
    output:
        r1= temp("{runid}/results/qc/clumpify/opt/{sample}_R1.fq.gz"),  
        r2= temp("{runid}/results/qc/clumpify/opt/{sample}_R2.fq.gz"),  
        stats= touch("{runid}/results/qc/clumpify/opt/{sample}.clump.stats.txt")
    conda:
        "../envs/hts.yaml"
    wildcard_constraints:
        sample= common_constraint
    log:
        "{runid}/logs/clumpify/opt/{sample}.log"
    params:
      extra= "optical",
      dupedist= 12000,   # for NovaSeq. If using NextSeq, then use 40
      subs= 2
    resources:
        mem_gb= 31
    threads: 12
    shell:"""
        clumpify.sh Xmx31g in1={input.r1} in2={input.r2} out1={output.r1} out2={output.r2} dupedist={params.dupedist} dedupe {params.extra} k=23 passes=2 subs={params.subs}  2> {log}
        """

rule clumpify_pcr_dup:
    input:
        r1= "{runid}/results/qc/clumpify/{sample}_R1.fq.gz",
        r2= "{runid}/results/qc/clumpify/{sample}_R2.fq.gz"
    output:
        r1= temp("{runid}/results/qc/clumpify/pcr/{sample}_R1.fq.gz"),  
        r2= temp("{runid}/results/qc/clumpify/pcr/{sample}_R2.fq.gz"),  
        stats= touch("{runid}/results/qc/clumpify/pcr/{sample}.clump.stats.txt")
    conda:
        "../envs/hts.yaml"
    wildcard_constraints:
        sample= common_constraint
    log:
        "{runid}/logs/clumpify/pcr/{sample}.log"
    params:
      extra= "",
      subs= 2
    resources:
        mem_gb= 31
    threads: 12
    shell:"""
        clumpify.sh Xmx31g in1={input.r1} in2={input.r2} out1={output.r1} out2={output.r2} dedupe {params.extra} k=23 passes=2 subs={params.subs}  2> {log}
        """



rule fastqc_bbmerged:
    input:
        "{runid}/results/bbmerge/{sample}.fq.gz"
    output:
        html="{runid}/results/qc/bbmerge/fastqc/{sample}.html",
        zip="{runid}/results/qc/bbmerge/fastqc/{sample}_fastqc.zip" # the suffix _fastqc.zip is necessary for multiqc to find the file. If not using multiqc, you are free to choose an arbitrary filename
    conda:
      "../envs/hts.yaml"
    params:
        extra = "--quiet"
    log:
        "{runid}/logs/qc/fastqc_bbmerge/{sample}.log"
    threads: 1
    resources:
        mem_mb = 1024
    wrapper:
        "v2.1.1/bio/fastqc"


rule multiqc_bbmerged:
    input:
        expand("{runid}/results/qc/bbmerge/fastqc/{sample}.html", runid= runid, sample= idkeys)
    output:
        "{runid}/results/qc/fastqc_multiqc_report.html"
    conda:
      "../envs/hts.yaml"
    params:
        extra="--zip-data-dir"
    log:
        "{runid}/logs/qc/multiqc_bbmerged.log"
    wrapper:
        "v2.12.0/bio/multiqc"



rule fastqc_cons:
    input:
        "{runid}/results/reads/consensus/{sample}.{read}.fq"
    output:
        html="{runid}/results/reads/consensus/qc/fastqc/{sample}.{read}.html",
        zip="{runid}/results/reads/consensus/qc/fastqc/{sample}.{read}_fastqc.zip" # the suffix _fastqc.zip is necessary for multiqc to find the file. If not using multiqc, you are free to choose an arbitrary filename
    conda:
      "../envs/hts.yaml"
    params:
        extra = "--quiet"
    log:
        "{runid}/logs/qc/fastqc_cons/{sample}.{read}.log"
    threads: 1
    resources:
        mem_mb = 1024
    wrapper:
        "v2.1.1/bio/fastqc"




rule multiqc_cons:
    input:
        expand("{runid}/results/reads/consensus/qc/fastqc/{sample}.{read}.html", runid= runid, sample= idkeys, read= [1,2])
    output:
        "{runid}/results/reads/consensus/qc/multiqc_report.html"
    conda:
      "../envs/hts.yaml"
    params:
        extra="--zip-data-dir"
    log:
        "{runid}/logs/qc/multiqc_umi.log"
    wrapper:
        "v2.1.1/bio/multiqc"



rule deeptools_multiBamSummary:
    input:
        bams = expand("{runid}/results/reads/star/mrkdup/{sample}.bam", runid= runid, sample= idkeys),
        bais = expand("{runid}/results/reads/star/mrkdup/{sample}.bam.bai", runid= runid, sample= idkeys),
        bed = "resources/genome.gtf"
    output:
        "{runid}/results/qc/deeptools/bamSummary.npz"
    conda:
      "../envs/hts.yaml"
    params:
        binSize = 100,
        extra = "--ignoreDuplicates --centerReads --smartLabels"    # see https://deeptools.readthedocs.io/en/develop/content/tools/multiBamSummary.html
    log: "{runid}/logs/deeptools/multiBamSummary.log"
    threads: 24
    shell: """
        multiBamSummary BED-file --BED {input.bed} -p {threads} {params.extra} --bamfiles {input.bams} -o {output} 2> {log}
        """
        # here, you can use BED-file instead of bins mode (then, you need to supply the --BED {input.bed}
        # multiBamSummary bins -bs {params.binSize} -p {threads} {params.extra} --bamfiles {input} -o {output} 2> {log}

rule deeptools_plotCor:
    input:
      "{runid}/results/qc/deeptools/bamSummary.npz"
    output:
      "{runid}/results/qc/deeptools/cor_plot.png"
    conda:
      "../envs/hts.yaml"
    params:
      extra = "-p heatmap -c pearson"   # spearman or pearson (i.e. more robust or more sensible?) see https://deeptools.readthedocs.io/en/develop/content/tools/plotCorrelation.html
    log: "{runid}/logs/deeptools/plotCor.log"
    shell: """
      plotCorrelation -in {input} {params.extra} -o {output} 2> {log}
      """

rule deeptools_plotPCA:
    input:
      "{runid}/results/qc/deeptools/bamSummary.npz"
    output:
      "{runid}/results/qc/deeptools/pca_plot.png"
    conda:
      "../envs/hts.yaml"
    params:
      extra = "--transpose"    # see https://deeptools.readthedocs.io/en/develop/content/tools/plotPCA.html
    log: "{runid}/logs/deeptools/plotPCA.log"
    shell: """
      plotPCA -in {input} {params.extra} -o {output} 2> {log}
      """
