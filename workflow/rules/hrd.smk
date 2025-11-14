rule hrd:
    input:
      cns= "{runid}/results/cnv/{sample}/{sample}.call.cns"
    output:
      "{runid}/results/hrd/{sample}.txt"
    conda:
      "../envs/hts.yaml"
    log:
      "{runid}/logs/hrd/{sample}.log"
    shell: """
      python scripts/hrd.py {input} -o {output} -v 2> {log} 
      """




# not used anymore

#rule seg2scarhrd:
#    input:
#      "{runid}/results/cnv/{sample}/{sample}.call.cns.seg",
#    output:
#      "{runid}/results/cnv/{sample}/{sample}.call.scarhrd.seg",
#    conda:
#      "../envs/hts.yaml" 
#    log: "{runid}/logs/scarhrd/{sample}.pre.log"
#    shell: """
#      scripts/seg2scar.sh {input} > {output} 2> {log}
#      """
##      awk '{{ print $1, $2, $3, $5 }}' {input} > {output} 2> {log}
#
#
#rule scarhrd:
#    input:
#        cnv = "{runid}/results/cnv/{sample}/{sample}.call.scarhrd.seg",
#        ref = "resources/genome.fa"
#    output:
#        "{runid}/results/hrd/{sample}.hrd.txt"
#    params:
#        genome= "GRCh38"  # Specify your genome version
#    conda:
#        "../envs/scarhrd.yaml"
#    log:
#        "{runid}/logs/scarhrd/{sample}.log"
#    shell: """
#        Rscript scripts/scarHRD.r {input.cnv} {input.ref} {output} 2> {log}
#        """


