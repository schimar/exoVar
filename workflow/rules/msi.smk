
# ---------------------------------------------------------
### baseline samples:
# source: /mnt/routine/validation/twist_wes/220203*/Fastq/
# run written to: /mnt/routine_linux/archive/msi_normal/
# ---------------------------------------------------------


# ----------------------------------------------------------------------------------------------
# actual run 


rule run_pro:
    input:
        baseline= "resources/msisensor/GRCh38.baseline_TCGA-v1.3.tsv", #"resources/msisensor/GRCh38.baseline.tsv",
        tumor= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam",
        idx= "{runid}/results/reads/bwa_mem2/dedupe/{sample}_dedupe.bam.bai",
        #t=lambda wildcards: samples.loc[wildcards.case, "tumor_path"],
        ref= "resources/genome.fa"
        #lambda wildcards: genome_reference[wildcards.genome_version]
    output:
        "{runid}/results/msisensor/{sample}.GRCh38.msisensor-pro"
    conda:
      "../envs/msisensor.yaml"
    log:
        "{runid}/logs/msisensor/{sample}.GRCh38.msisensor-pro.log"
    params:
        extra=r"-c 80 -p 12 -m 40 -b 4"
    threads: 4
    shell: """
        msisensor-pro pro -d {input.baseline} -t {input.tumor} -g {input.ref}  {params.extra} -o {output} 2> {log} 1> {log}
        """

rule merge_msi_result:
    input:
        expand("{runid}/results/msisensor/{sample}.GRCh38.msisensor-pro", runid= runid, sample= idkeys)
    output:
        "{runid}/results/msisensor/msi.GRCh38.merge.tsv"
    log:
        "{runid}/logs/merge_msi.log"
    shell: """
      scripts/merge_msi.sh {output} {input} 2> {log}
      """



    #run:
      #output_info = pd.DataFrame(columns=["Total_number_of_sites", "Number_of_unstable_sites", "MSI_score"])
      #  output_info.index.name="case_name"
      #  for case in idkeys:
      #      value_info = [i.split() for i in open(f"{input}")]
      #                                            #tumor_only_output/{case}/{case}.{wildcards.genome_version}.msisensor-pro")]
      #      output_info.loc[case] = value_info[1]
      #  output_info.to_csv(f"{output}",sep="\t")
