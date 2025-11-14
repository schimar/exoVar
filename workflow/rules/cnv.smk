rule generate_access_bed:
    input:
        gtf= "resources/genome.gtf"  # Path to the Gencode GTF file for GRCh38
    output:
        access_bed= "resources/cnvkit/genome_exons.bed"  # The generated access BED file
    conda:
        "../envs/hts.yaml"  # Conda environment with bedtools
    log: 
        "logs/gen_access_file.log"
    shell:
        """
        # Convert the GTF to BED format for exons or other regions, focusing on exons
        gffread {input.gtf} -T -o- | \
        awk '$3 == "exon" {{print $1"\t"$4-1"\t"$5}}' > {output.access_bed} 2> {log}
        """

# ----------------------------------------------------------------------------
# NOTE: the following rules (prep_bam_list, cnvkit_batch_build_ref_cnn

#rule prep_bam_list:
#    input:
#        expand("{runid}/results/reads/bwa_mem2/dedupe/{sample}.sorted.bam", runid= runid, sample= idkeys),
#        expand("{runid}/results/reads/bwa_mem2/dedupe/{sample}.sorted.bam.bai", runid= runid, sample= idkeys),
#    output:
#        "resources/cnvkit/samples.list"
#    conda:
#        "../envs/hts.yaml"
#    log:
#        "logs/cnvkit/prep_bam_list.log"
#    shell: """
#        ls {runid}/results/reads/bwa_mem2/dedupe/*.sorted.bam > {output} 2> {log}
#        """



# --------------------------------------



rule cnvkit_batch:
    input:
        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam", 
        bai= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam.bai",
        #access_bed= "resources/cnvkit/genome_exons.bed",
        #targets= "resources/twist_rna_exome_target_regions_hg38_annotated.srtd.bed",
        ref= "resources/cnvkit/ref.cnn",
    output:
      segments = "{runid}/results/cnv/{sample}/{sample}_dedupe.cns",
      regions = "{runid}/results/cnv/{sample}/{sample}_dedupe.cnr",
    conda:
        "../envs/cnvkit.yaml"
    log:
        "{runid}/logs/cnvkit/batch/{sample}.log",
    params:
        outdir= "{runid}/results/cnv/{sample}/",
        method='hybrid',  # optional
        extra="--drop-low-coverage",  # optional
    resources:
        mem_mb=1024,
    shell: """
        cnvkit.py batch {input.bam} --output-dir {params.outdir} {params.extra} --reference {input.ref} 2> {log}
        """
        # --targets {input.targets} --access {input.access_bed} 




rule cnvkit_call:
    input:
        segment= "{runid}/results/cnv/{sample}/{sample}_dedupe.cns",
        vcf= "{runid}/results/mutect2/{sample}/merged/{sample}_merged.vcf",
    output:
        segment= "{runid}/results/cnv/{sample}/{sample}.call.cns",
    conda:
        "../envs/cnvkit.yaml"
    log:
        "{runid}/logs/cnvkit/call/{sample}.call.cns.log",
    params:
        extra = "" # optional
    wrapper:
        "v5.5.1/bio/cnvkit/call"


rule cnvkit_export_seg:
    input:
        "{runid}/results/cnv/{sample}/{sample}.call.cns"   #["test1.cns","test2.cns"],
    output:
        "{runid}/results/cnv/{sample}/{sample}.call.cns.seg"   #"test.cns.seg",
    conda:
        "../envs/cnvkit.yaml"
    log:
        "{runid}/logs/cnvkit/call/{sample}.export.cns.log"  
    params:
        extra = "" # optional
    wrapper:
        "v5.5.2/bio/cnvkit/export"



rule cnvkit_diagram:
    input:
        ["{runid}/results/cnv/{sample}/{sample}.call.cns", "{runid}/results/cnv/{sample}/{sample}.cnr"]
    output:
        "{runid}/results/cnv/{sample}/{sample}.diagram.pdf",
    conda:
        "../envs/cnvkit.yaml"
    log:
        "{runid}/logs/cnvkit/diagram/{sample}.log",
    params:
        extra = "" # optional
    wrapper:
        "v5.5.0/bio/cnvkit/diagram"


#rule cnvkit_batch:
#    input:
#        bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}.bam",
#        reference= "resources/genome.fa",
#        pon= "resources/pon/somatic-hg38_1000g_pon.hg38.vcf.gz",
#        refFlat= "resources/genome.refFlat.txt",
#        access_regions= "resources/genome_exons.bed"
#    output:
#        cnr= "{runid}/results/cnv/{sample}.cnr",
#        cns= "{runid}/results/cnv/{sample}.cns"
#    params:
#        bed_regions= "resources/twist_rna_exone.srtd.annot.bed",
#        threads=4
#    conda:
#        "../envs/cnvkit.yaml"
#    log:
#        "{runid}/logs/cnvkit/{sample}.log"
#    shell:
#        """
#        cnvkit.py batch {input.bam} --fasta {input.reference} --targets {params.bed_regions} \
#            --access {input.access_regions} --annotate {input.refFlat} \
#            --output-dir cnv/ --reference {input.pon} --diagram --scatter 2> {log}
#        """


