

rule xtract_tmb:
    input:
        tmb = expand("{runid}/results/tmb/{sample}/nonsyn/tmb.txt", runid= runid, sample= idkeys)
    output:
        cat_tmb = "{runid}/results/tmb/cat_tmb.tsv"
    conda:
        "../envs/hts.yaml"      
    log:
        "{runid}/logs/xtract_tmb/cat_tmb.log"
    shell: """
        python scripts/cat_tmb.py {input.tmb} {output.cat_tmb} 2> {log}
        """




rule cat_hrd_tmb:
    input:
      hrd= expand("{runid}/results/hrd/{sample}.txt", runid= runid, sample= idkeys),
      tmb= "{runid}/results/tmb/cat_tmb.tsv"
    output:
      cat= "{runid}/results/tumor_interm_metrics.tsv"
    params:
      script= "scripts/cat_results.py"
    log:
      "{runid}/logs/cat_interm_res.log"
    conda:
      "../envs/hts.yaml"
    shell: """
        # Create HRD file with proper header and concatenate data
        echo -e "sample\thrd\ttai\tlst\tloh" > temp_hrd.tsv
        for f in {input.hrd}; do
            awk 'NR>1' $f >> temp_hrd.tsv
        done

        # Merge TMB and HRD data
        python scripts/cat_results.py \
            --tmb_file {input.tmb} \
            --hrd_file temp_hrd.tsv \
            --output {output.cat} \
            --verbose \
            2> {log}

        rm temp_hrd.tsv
        """

rule cat_tumor:
    input:
      hrd_tmb = "{runid}/results/tumor_interm_metrics.tsv",
      msi = "{runid}/results/msisensor/msi.GRCh38.merge.tsv"
    output:
      "{runid}/results/tumor_metrics.tsv"
    conda:
      "../envs/hts.yaml"
    log:
      "{runid}/logs/cat_tumor_res.log"
    shell: """
      paste <( cat {input.hrd_tmb} ) <( cut -f2- {input.msi}) > {output} 2> {log}
      """
