
rule bwa_mem2_index:
    input:
        "{genome}",
    output:
        "{genome}.0123",
        "{genome}.amb",
        "{genome}.ann",
        "{genome}.bwt.2bit.64",
        "{genome}.pac",
    log:
        "logs/bwa-mem2_index/{genome}.log",
    conda:
        "../envs/hts.yaml"
    wrapper:
        "v3.4.1/bio/bwa-mem2/index"

rule samtools_index:
    input:
        "{sample}.fa",
    output:
        "{sample}.fa.fai",
    log:
        "{sample}.log",
    conda:
        "../envs/hts.yaml"
    params:
        extra="",  # optional params string
    wrapper:
        "v3.4.1/bio/samtools/faidx"


rule sort_bed:
  input:
    bed = config["bed"],
    chroms = "resources/genome.txt"
  output:
    "resources/{bed_file_stem}.srtd.bed"
  conda:
    "../envs/hts.yaml"
  log: "logs/sort_bed/{bed_file_stem}.log"
  shell:"""
    bedtools sort -faidx {input.chroms} -i {input.bed} > {output} 2> {log}
    """
    #sort -k1,1V -k2,2n -k3,3n {input} > {output}

rule merge_bed_regions:
  input:
    bed = "{bed_file_stem}.srtd.bed",
    #bed = config["bed"],
    #chroms = "resources/genome.txt"
  output:
    "{bed_file_stem}.srtd.mrgd.bed"
  params:
    dist = 2000000
  conda:
    "../envs/hts.yaml"
  log: "logs/merge_bed/{bed_file_stem}.log"
  shell:"""
    bedtools merge -i {input.bed}  -d {params.dist} > {output} 2> {log}
    """
    #sort -k1,1V -k2,2n -k3,3n {input} > {output}


rule gatk_createSeqDict:
    input:
      "resources/genome.fa"
    output:
      "resources/genome.dict"
    conda:
      "../envs/mutect2.yaml"
    log:
      "logs/gatk_createSeqDict.log"
    shell:"""
      gatk CreateSequenceDict -R {input}
      """

rule generate_refFlat:
    input:
        gtf="resources/genome.gtf"  # Path to the input GTF file
    output:
        refflat= "resources/cnvkit/genome.refFlat.txt"  # Path to the output refFlat.txt file
    conda:
        "../envs/hts.yaml"  # Conda environment for gffread
    log: "logs/gen_refFlat.log"
    shell:
        """
        gffread -T {input.gtf} -o {output.refflat} 2> {log}
        """

