
# ---------------------------------------------------------
### baseline samples:
# source: /mnt/routine/validation/twist_wes/220203*/Fastq/
# run written to: /mnt/routine_linux/archive/msi_normal/
# ---------------------------------------------------------



rule cnvkit_autobin:
    input:
        bams= expand("{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam", runid= runid, sample= idkeys),
        bais= expand("{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam.bai", runid= runid, sample= idkeys),
        #list= "resources/cnvkit/samples.list",  # List of normal BAM files
        targets= "resources/twist_rna_exome_target_regions_hg38_annotated.srtd.bed",
        access= "resources/cnvkit/genome_exons.bed"
    output:
        antitargets= "resources/cnvkit/antitarget.bed"
    conda:
        "../envs/cnvkit.yaml"
    log:
        "logs/cnvkit/autobin.log"
    shell:
        """
        cnvkit.py autobin --targets {input.targets} --access {input.access} --antitarget-output-bed {output.antitargets} {input.bams} 2> {log}
        """


rule cnvkit_target_cov:
    input:
        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",    #lambda wildcards: normal_samples.loc[wildcards.sample, "bam_path"],  # Path to BAM file
        targets= "resources/twist_rna_exome_target_regions_hg38_annotated.srtd.bed",  # Target regions
    output:
        "{runid}/results/cnv/ref/{sample}.targetcoverage.cnn"  # Output CNN file for target coverage
    conda:
        "../envs/cnvkit.yaml"
    log:
        "{runid}/logs/cnvkit/target_cov/{sample}.log"
    shell:
        """
        cnvkit.py coverage {input.bam} {input.targets} -o {output} 2> {log}
        """


rule cnvkit_antitarget_cov:
    input:
        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",     #,lambda wildcards: normal_samples.loc[wildcards.sample, "bam_path"],  # Path to BAM file
        antitargets= "resources/cnvkit/antitarget.bed",  # Antitarget regions
    output:
        "{runid}/results/cnv/ref/{sample}.antitargetcoverage.cnn"  # Output CNN file for antitarget coverage
    conda:
        "../envs/cnvkit.yaml"
    log:
        "{runid}/logs/cnvkit/antitarget_cov/{sample}.log"
    shell:
        """
        cnvkit.py coverage {input.bam} {input.antitargets} -o {output} 2> {log}
        """


rule cnvkit_build_ref:
    input:
        targets= expand("{runid}/results/cnv/ref/{sample}.targetcoverage.cnn", runid= runid, sample=idkeys),
        antitargets= expand("{runid}/results/cnv/ref/{sample}.antitargetcoverage.cnn", runid= runid, sample=idkeys),
    output:
        reference="resources/cnvkit/ref.cnn",  # CNVkit reference output
    log:
        "logs/cnvkit/build_ref.log"
    conda:
        "../envs/cnvkit.yaml"
    shell:
        """
        cnvkit.py reference {input.targets} {input.antitargets} -o {output.reference} 2> {log}
        """

# ----------------------------------------------------------------------------

#rule cnvkit_batch_build_ref_cnn:
#    input:
#        bam_list= "{runid}/results/cnv/samples.list",  
#        #bai= ["mapped/a.bam.bai"],
#        fasta= "resources/genome.fa",
#        antitarget= "resources/cnvkit/antitarget.bed",
#        access_bed= "resources/cnvkit/genome_exons.bed",
#        target= "resources/twist_rna_exome.srtd.noannot.bed",
#    output:
#        reference= "resources/cnvkit/reference.cnn",
#    conda:
#        "../envs/cnvkit.yaml"
#    log:
#        "{runid}/logs/cnvkit/reference.cnn.log",
#    params:
#        method='hybrid',  # optional
#        extra="--target-avg-size 10",  # optional
#    resources:
#        mem_mb=1024,
#    wrapper:
#        "v5.5.0/bio/cnvkit/batch"

# from cnvkit docs, "build a new reference, but no analysis"
#cnvkit.py batch -n *Normal.bam --output-reference new_reference.cnn \
    #    -t my_targets.bed -a my_antitargets.bed \
    #    -f hg19.fasta -g data/access-5kb-mappable.hg19.bed

# ----------------------------------------------------------------------------------------------
# msisensor-pro - baseline prep

rule scan:
    input:
        "resources/genome.fa"
    output:
        "resources/msisensor/ref/GRCh38.msisensor.scan.list"
    conda:
      "../envs/msisensor.yaml"
    log:
        "logs/msisensor/GRCh38.msisensor.scan.log"
    shell: """
        msisensor-pro scan -d {input} -o {output} 2> {log} 1> {log}
        """

rule pro_pre:
    input:
        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",
        ms= "resources/msisensor/ref/GRCh38.msisensor.scan.list",
        ref= "resources/genome.fa",
    output:
        "{runid}/results/msisensor/pro_pre/details/{sample}.GRCh38.baseline.out"
    conda:
      "../envs/msisensor.yaml"
    log:
      "{runid}/logs/msisensor/{sample}.pro_pre.log"
    threads: 2
    shell: """
    msisensor-pro pro -d {input.ms} -t {input.bam} -g {input.ref} -o {output} 2> {log} 1> {log}
        """

rule merge:
    input:
        expand("{runid}/results/msisensor/pro_pre/details/{sample}.GRCh38.baseline.out", runid= runid, sample= idkeys) #, baseline_samples.index)
    output:
        "{runid}/results/msisensor/pro_pre/GRCh38.baseline.samples.list"
    #conda:
    #  "../envs/msisensor.yaml"
    log:
      "{runid}/logs/msisensor/GRCh38.merge.log"
    run:
        with open(f"{output}","w") as f:
            for i in input:
                f.write(f"{i.split('/')[-1]} \t{i}_all\n")

rule baseline:
    input:
        conf= "{runid}/results/msisensor/pro_pre/GRCh38.baseline.samples.list",
        ms= "resources/msisensor/ref/GRCh38.msisensor.scan.list",
    output:
        "{runid}/results/msisensor/GRCh38.baseline.tsv"
        #"resources/msisensor/GRCh38.baseline.tsv"
    conda:
      "../envs/msisensor.yaml"
    log:
      "{runid}/logs/msisensor/baseline/GRCh38.baseline.log"
    shell:"""
        msisensor-pro baseline  -d {input.ms} -i {input.conf} -o {output} -s 1 2> {log} 1> {log}
        """

