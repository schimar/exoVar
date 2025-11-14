ruleorder: pytmb_syn > pytmb_nonsyn 


rule pyEffGenomeSize:
    input:
      bam= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam",
      bai= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam.bai",       
      #bam= "{runid}/results/reads/bwa_mem2/dedupe/cmap/{sample}_crossmap.srtd_ddp.bam",
      #bai= "{runid}/results/reads/bwa_mem2/dedupe/cmap/{sample}_crossmap.srtd_ddp.bam.bai",       
      gtf= "resources/genome.gtf",
      bed= config["bed"],   #"resources/twist_rna_exome_target_regions_hg38_annotated.srtd.bed",  #
    output:
        size= "{runid}/results/tmb/{sample}/effGenomeSize_out.txt"
    conda:
        "../envs/pytmb.yaml"  
    log:
        "{runid}/logs/pytmb/{sample}.effGenomeSize.log"
    params:
        outdir= "{runid}/results/tmb/{sample}",
        extra= "--mosdepth --minCoverage 20 --minMapq 20 --filterNonCoding --verbose"
    shell: """
        scripts/pyEffGenomeSize.py --bam {input.bam} --gtf {input.gtf} --bed {input.bed} {params.extra} --outdir {params.outdir} > {output.size} 2> {log}
        """
 

rule extract_effGenomeSize:
    input:
        "{runid}/results/tmb/{sample}/effGenomeSize_out.txt"
    output:
        "{runid}/results/tmb/{sample}/effGenomeSize.txt"
    shell:
        r"""
        grep "## Callable region" {input} | \
        awk -F'=' '{{print $2}}' | awk '{{print $1}}' > {output}
        """


rule pytmb_syn:
    input:
        vcf= "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf",
        bed= config["bed"],   #"resources/twist_rna_exome_target_regions_hg38_annotated.srtd.sh.bed",   #config["bed"],
        dbConfig= "resources/pytmb/snpeff.yml",
        varConfig= "resources/pytmb/mutect2.yml",
        effGenomeSize= "{runid}/results/tmb/{sample}/effGenomeSize.txt"
    output:
        res= "{runid}/results/tmb/{sample}/syn/tmb.txt",
    wildcard_constraints:
      sample= common_constraint
    conda:
        "../envs/pytmb.yaml"
    resources:
      tmpdir= f"{runid}/results/tmb/syn/"
    log:
        "{runid}/logs/pytmb/syn/{sample}.log"
    params:
        effGenomeSize= lambda wildcards, input: open(input.effGenomeSize).read().strip(),
        extra= "--vaf 0.05 --maf 0.01 --minDepth 20 --minAltDepth 2 --filterLowQual --filterNonCoding --filterNonSyn --filterCancerHotspot --filterPolym --polymDb 1k,gnomad --verbose", # --debug",
        resDir= "{runid}/results/tmb/{sample}/syn/",
    shell: """
      workflowDir=$(pwd)
	  mkdir -p {resources.tmpdir} && cd {resources.tmpdir}
      pyTMB.py -i {input.vcf} --dbConfig $workflowDir/{input.dbConfig} --varConfig $workflowDir/{input.varConfig} --bed $workflowDir/{input.bed} {params.extra} --effGenomeSize {params.effGenomeSize} --export > {output.res} 2> {log} 
      mv {wildcards.sample}_norm_export.vcf {params.resDir}tmb.vcf 2>> {log}
      """


rule pytmb_nonsyn:
    input:
        vcf= "{runid}/results/mutect2/{sample}/norm/{sample}_norm.vcf",
        bed= config["bed"], #"resources/twist_rna_exome_target_regions_hg38_annotated.srtd.sh.bed",   #config["bed"],
        dbConfig= "resources/pytmb/snpeff.yml",
        varConfig= "resources/pytmb/mutect2.yml",
        effGenomeSize= "{runid}/results/tmb/{sample}/effGenomeSize.txt"
    output:
        res= "{runid}/results/tmb/{sample}/nonsyn/tmb.txt",
    conda:
        "../envs/pytmb.yaml"
    resources:
      tmpdir= f"{runid}/results/tmb/nonsyn/"
    log:
        "{runid}/logs/pytmb/nonsyn/{sample}.log"
    params:
        effGenomeSize= lambda wildcards, input: open(input.effGenomeSize).read().strip(),
        #a
        extra= "--vaf 0.1 --maf 0.001 --minDepth 20 --minAltDepth 2 --filterLowQual --filterNonCoding --filterSyn --filterCancerHotspot --filterPolym --polymDb 1k,gnomad --verbose", # --debug",
        #b 
        #extra= "--vaf 0.05 --maf 0.01 --minDepth 20 --minAltDepth 2 --filterLowQual --filterNonCoding --filterSyn --filterCancerHotspot --filterPolym --polymDb 1k,gnomad --verbose", # --debug",
        #c 
        #extra= "--vaf 0.05 --maf 0.001 --minDepth 20 --minAltDepth 2 --filterLowQual --filterSplice --filterCoding --filterNonCoding --filterIndels --filterSyn --filterCancerHotspot --filterPolym --polymDb 1k,gnomad --verbose", # --debug",
        #d 
        #extra= "--vaf 0.01 --maf 0.001 --minDepth 20 --minAltDepth 2 --filterLowQual --filterNonCoding --filterSyn --filterCancerHotspot --filterPolym --filterSplice --filterCoding  --filterIndels --polymDb 1k,gnomad --verbose", # --debug",


        resDir= "{runid}/results/tmb/{sample}/nonsyn/",
    shell: """
      workflowDir=$(pwd)
	  mkdir -p {resources.tmpdir} && cd {resources.tmpdir}
      pyTMB.py -i {input.vcf} --dbConfig $workflowDir/{input.dbConfig} --varConfig $workflowDir/{input.varConfig} --bed $workflowDir/{input.bed} {params.extra} --effGenomeSize {params.effGenomeSize} --export > {output.res} 2> {log} 
      mv {wildcards.sample}_norm_export.vcf {params.resDir}tmb.vcf 2>> {log}
      """


#       pyTMB.py -i {input.vcf} --dbConfig {input.dbConfig} --varConfig {input.varConfig} --bed {input.bed} {params.extra} --effGenomeSize {params.effGenomeSize} --export > {output.res} 2> {log} 
#        mv {wildcards.sample}_export.vcf {params.resDir}tmb.vcf 2>> {log}









