

rule bbduk:
    input:
      sample= ["{runid}/results/bcl2fq/{sample}_{lane}_R1_001.fastq.gz", "{runid}/results/bcl2fq/{sample}_{lane}_R2_001.fastq.gz"],
        #sample= ["{runid}/results/reads/cons/{sample}.fq", "{runid}/results/reads/cons/{sample}.fq"],
        #expand("reads/raw/{{sample}}_{fraction}.fastq.gz", fraction=get_fractions()),
      adapters = "resources/adapters.fa" 
    output:
      out= temp(["{runid}/results/reads/trim/{sample}_{lane}_R1_trim.fq.gz", "{runid}/results/reads/trim/{sample}_{lane}_R2_trim.fq.gz"]),
      stats = "{runid}/results/reads/trim/{sample}_{lane}.stats.txt",
      #refstats = "{runid}/results/reads/trim/{sample}_{lane}.refstats.txt",
      #expand("reads/discarded/{{sample}}_{fraction}.fastq.gz", fraction=get_fractions()),
      #outsingle="reads/discarded/{sample}_singletons.fastq.gz", # only for paired reads
      #stats="{runid}/results/stats/trimming_stats/{sample}.txt",
    conda:
      "../envs/hts.yaml"
    wildcard_constraints:
      sample = common_constraint
    log:
      "{runid}/logs/bbduk/{sample}_{lane}.log",
    threads: 7
    params:
        command="bbduk.sh",
        extra="tpe tbo ",
        ktrim="r ",
        ref=lambda w, input: [input.adapters, "adapters", "artifacts"],
        k=23,
        mink=11,
        hdist=1,
        trimpolygright=10,
        minlen=25,
        maxns=30,
        entropy=0.5,
        entropywindow=50,
        entropyk=5,
        qtrim='rl ',
        trimq=10
    resources:
      mem_mb=4000,
      #tmpdir= lambda wildcards, threads, resources: f"{runid}/results/reads/trim/{wildcards.sample}/tmp/",
    log:
        "logs/trim/{sample}.log",
    wrapper:
        "v3.5.0/bio/bbtools"






# Combine Fastq files of different lanes
rule cat_lanes:
    input:
        fq = expand("{runid}/results/reads/trim/{{sample}}_{lane}_R{{read}}_trim.fq.gz", lane= config["lanes"], runid= runid)
    output:
        fq = temp("{runid}/results/reads/cat/{sample}_R{read}_cat.fq.gz")
    wildcard_constraints:
      sample = common_constraint
    conda:
      "../envs/hts.yaml"
    threads: 1#
    resources:
        mem_mb=100,
        #slurm_extra="--nodelist=" + config["nodelist"]
    #benchmark:
    #    "{runid}/benchmarks/cat_lanes/{sample}_{read}.tsv"
    log:
        "{runid}/logs/cat_lanes/{sample}_{read}.log"
    conda:
      "../envs/hts.yaml"
      #  "biotools"
    wildcard_constraints:
      #sample = "^[a-zA-Z0-9\-]+_[a-zA-Z0-9]+$"
        sample = common_constraint #"^[a-zA-Z0-9\-]+_[a-zA-Z0-9]+$"
    shell:
        """
        cat {input.fq} > {output.fq} 2> {log}
        """


rule clumpify:
    input:
        #sample = lambda wildcards: get_sample_lane_fastqs(wildcards.sample_lane)[["Read1File", "Read2File"]],
        ##fq1 = "{runid}/results/cat/{sample}_R1.fq.gz",
        ##fq2 = "{runid}/results/cat/{sample}_R2.fq.gz"
        fq1 = "{runid}/results/reads/cat/{sample}_R1_cat.fq.gz",
        fq2 = "{runid}/results/reads/cat/{sample}_R2_cat.fq.gz"
    output:
        fq1 = temp("{runid}/results/reads/clumpify/{sample}_R1_clumps.fq.gz"),
        fq2 = temp("{runid}/results/reads/clumpify/{sample}_R2_clumps.fq.gz")
        #fq1 = "{runid}/results/clumpify/{sample_lane}_R1.fq.gz", 
        #fq2 = "{runid}/results/clumpify/{sample_lane}_R2.fq.gz",
    conda:
      "../envs/hts.yaml"
      #"biotools"
    wildcard_constraints:
      sample = common_constraint
    params:
        extra="reorder dedupe=t optical=f dupedist=12000" 
    #benchmark:
    #    "{runid}/benchmarks/clumpify/{sample}.tsv" #_{sample_lane}.tsv"
    log: "{runid}/logs/clumpify/{sample}.log"  #_{sample_lane}.log"
    resources:
      #tmpdir= lambda wildcards, threads, resources=None: print(wildcards), #f"{runid}/results/clumpify/{wildcards.sample}/tmp/",
      mem_gb=56
    threads: 12
    shell:"""
        clumpify.sh Xmx56g in1={input.fq1} in2={input.fq2} out1={output.fq1} out2={output.fq2} {params.extra} 2> {log}
        """



rule bbmerge_fqs:
    input:
        fq1 = "{runid}/results/clumpify/{sample}_R1.fq.gz",
        fq2 = "{runid}/results/clumpify/{sample}_R2.fq.gz"
        #fq1 = "/mnt/sda/rnaSeq/runs/231025/results/bcl2fq/cat/{sample}_R1.fq.gz",
        #fq2 = "/mnt/sda/rnaSeq/runs/231025/results/bcl2fq/cat/{sample}_R2.fq.gz"
    output:
        out = temp("{runid}/results/bbmerge/{sample}.fq.gz"),
        outu1 = temp("{runid}/results/bbmerge/outu/{sample}.1.fq.gz"),
        outu2 = temp("{runid}/results/bbmerge/outu/{sample}.2.fq.gz"),
        hist = "{runid}/results/bbmerge/{sample}.hist.txt"
    conda:
      "../envs/hts.yaml"
    log: "{runid}/logs/bbmerge/{sample}.log"
    conda:
        "../envs/hts.yaml"
    wildcard_constraints:
        sample = common_constraint  #"^[a-zA-Z0-9\-]+_[a-zA-Z0-9]+$"
    priority: 1
    resources:
        mem_gb=56
    threads: 12
    shell:"""
        bbmerge-auto.sh -Xmx56g in1={input.fq1} in2={input.fq2} outm={output.out} outu1={output.outu1} outu2={output.outu2} ihist={output.hist} ecct extend2=20 iterations=5 > {log} 2>&1
        """

