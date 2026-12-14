
def get_trim_fastq1(wildcards):
    layout = units.loc[(wildcards.sample, wildcards.unit), "layout"]
    src = "sortmerna" if runsortmerna else "trimmed"
    return f"{src}/{wildcards.trimmer}_{layout}/{wildcards.sample}.{wildcards.unit}.1.fastq.gz"

def get_trim_fastq2(wildcards):
    src = "sortmerna" if runsortmerna else "trimmed"
    return f"{src}/{wildcards.trimmer}_pe/{wildcards.sample}.{wildcards.unit}.2.fastq.gz"

##Star align
rule star_index:
    input:
        fasta = config["ref"]["genomefa"],
        gtf = config["ref"]["annotation"]
    output:
        directory(config["ref"]["index"] + "_star")
    params:
        extra = config["params"]["starindex"],
    threads: config["params"]["starcpu"]
    resources: runtime=480, mem_mb=config["params"]["starindexram"], cpus=config["params"]["starcpu"]
    log:
        "logs/star_index_genome.log"
    wrapper:
        f"{wrappers_version}/bio/star/index"
            

rule star_align_pe:
    input:
        fq1=get_trim_fastq1,
        fq2=get_trim_fastq2,
        genomedir=config["ref"]["index"] + "_star"
    output:
        # see STAR manual for additional output files
        aln="star/{trimmer}_pe/{sample}.{unit}/Aligned.sortedByCoord.out.bam",
        log="star/{trimmer}_pe/{sample}.{unit}/Log.out",
        sj="star/{trimmer}_pe/{sample}.{unit}/ReadsPerGene.out.tab"
    log:
        "logs/star/{trimmer}_pe/{sample}.{unit}.log"
    params:
        # path to STAR reference genome index
        idx=config["ref"]["index"] + "_star",
        # optional parameters
        # --sjdbGTFfile is already embedded in the STAR index by rule star_index
        extra="--outSAMtype BAM SortedByCoordinate --outSAMunmapped Within --quantMode GeneCounts --outSAMattrRGline ID:{{sample}} SM:{{sample}} PL:ILLUMINA {}".format(config["params"]["star"])
    threads: config["params"]["starcpu"]
    resources: runtime=480, mem_mb=config["params"]["starram"], cpus=config["params"]["starcpu"]
    wrapper:
        f"{wrappers_version}/bio/star/align"

rule symlink_bam_pe:
    input:
        "star/{trimmer}_pe/{sample}.{unit}/Aligned.sortedByCoord.out.bam" 
    output:
        "star/{trimmer}_pe/{sample}.{unit}/{sample}.{unit}_Aligned.sortedByCoord.out.bam" 
    threads: 1
    shell:
        """
        ln -s Aligned.sortedByCoord.out.bam {output}
        """

rule samtools_index_star_pe:
    input:
        "star/{trimmer}_pe/{sample}.{unit}/{sample}.{unit}_Aligned.sortedByCoord.out.bam"
    output:
        f"star/{{trimmer}}_pe/{{sample}}.{{unit}}/{{sample}}.{{unit}}_Aligned.sortedByCoord.out.bam{bam_index_ext}"
    params:
        extra="-c" if bam_index == "csi" else ""
    threads: 1
    resources: runtime=320, mem_mb=2000, cpus=1
    wrapper:
        f"{wrappers_version}/bio/samtools/index"

rule star_align_se:
    input:
        fq1=get_trim_fastq1,
        genomedir=config["ref"]["index"] + "_star"
    output:
        # see STAR manual for additional output files
        aln="star/{trimmer}_se/{sample}.{unit}/Aligned.sortedByCoord.out.bam",
        log="star/{trimmer}_se/{sample}.{unit}/Log.out",
        sj="star/{trimmer}_se/{sample}.{unit}/ReadsPerGene.out.tab"
    log:
        "logs/star/{trimmer}_se/{sample}.{unit}.log"
    params:
        idx=config["ref"]["index"] + "_star",
        # --sjdbGTFfile is already embedded in the STAR index by rule star_index
        extra="--outSAMtype BAM SortedByCoordinate --outSAMunmapped Within --quantMode GeneCounts --outSAMattrRGline ID:{{sample}} SM:{{sample}} PL:ILLUMINA {}".format(config["params"]["star"])

    threads: config["params"]["starcpu"]
    resources: runtime=480, mem_mb=config["params"]["starram"], cpus=config["params"]["starcpu"]
    wrapper:
        f"{wrappers_version}/bio/star/align"

rule symlink_bam_se:
    input:
        "star/{trimmer}_se/{sample}.{unit}/Aligned.sortedByCoord.out.bam" 
    output:
        "star/{trimmer}_se/{sample}.{unit}/{sample}.{unit}_Aligned.sortedByCoord.out.bam" 
    threads: 1
    shell:
        """
        ln -s Aligned.sortedByCoord.out.bam {output}
        """

rule samtools_index_star_se:
    input:
        "star/{trimmer}_se/{sample}.{unit}/{sample}.{unit}_Aligned.sortedByCoord.out.bam"
    output:
        f"star/{{trimmer}}_se/{{sample}}.{{unit}}/{{sample}}.{{unit}}_Aligned.sortedByCoord.out.bam{bam_index_ext}"
    params:
        extra="-c" if bam_index == "csi" else ""
    threads: 1
    resources: runtime=320, mem_mb=2000, cpus=1
    wrapper:
        f"{wrappers_version}/bio/samtools/index"

##################
##Hisat2 align
##################
rule hisat2_extractexons:
    input:
        gtf = config["ref"]["annotation"]
    output:
        "hisat2_prep/genome.exons"
    log:
        "logs/hisat2_extract_exons.log"
    threads: 1
    resources: runtime=480, mem_mb=2000, cpus=1
    conda:
        "../envs/hisat2.yaml"
    shell:
        "hisat2_extract_exons.py {input.gtf} > {output} 2> {log}"

rule hisat2_extractsplicesites:
    input:
        gtf = config["ref"]["annotation"]
    output:
        "hisat2_prep/genome.ss"
    log:
        "logs/hisat2_extract_ss.log"
    threads: 1
    resources: runtime=480, mem_mb=2000, cpus=1
    conda:
        "../envs/hisat2.yaml"
    shell:
        "hisat2_extract_splice_sites.py {input.gtf} > {output} 2> {log}"

#rule hisat2_index_noexons:
#    input:
#        fasta = config["ref"]["genomefa"],
#    output:
#        directory(config["ref"]["index"] + "_hisat2"),
#        config["ref"]["index"] + "_hisat2/genome.1.ht2"
#    params:
#        prefix = config["ref"]["index"] + "_hisat2/genome",
#        odir=config["ref"]["index"] + "_hisat2"
#    log:
#        "logs/hisat2_index_genome.log"
#    threads: config["params"]["hisat2cpu"]
#    resources: runtime=480, mem_mb=200000, cpus=config["params"]["hisat2cpu"]
#    conda:
#        "../envs/hisat2.yaml"
#    shell:
#        "hisat2-build -p {threads} {input.fasta} {params.prefix} 2> {log}"

if hisat2_index_splice:
    rule hisat2_index:
        input:
            fasta = config["ref"]["genomefa"],
            exons = "hisat2_prep/genome.exons",
            ss = "hisat2_prep/genome.ss"
        output:
            directory(config["ref"]["index"] + "_hisat2")
        params:
            prefix = config["ref"]["index"] + "_hisat2/genome"
        log:
            "logs/hisat2_index_genome.log"
        threads: config["params"]["hisat2cpu"]
        resources: runtime=480, mem_mb=config["params"]["hisat2indexram"], cpus=config["params"]["hisat2cpu"]
        conda:
            "../envs/hisat2.yaml"
        shell:
            "mkdir -p {output} && hisat2-build -p {threads} --ss {input.ss} --exon {input.exons} {input.fasta} {params.prefix} 2> {log}"
else:
    rule hisat2_index:
        input:
            fasta = config["ref"]["genomefa"]
        output:
            directory(config["ref"]["index"] + "_hisat2")
        params:
            prefix = config["ref"]["index"] + "_hisat2/genome"
        log:
            "logs/hisat2_index_genome.log"
        threads: config["params"]["hisat2cpu"]
        resources: runtime=480, mem_mb=config["params"]["hisat2indexram"], cpus=config["params"]["hisat2cpu"]
        conda:
            "../envs/hisat2.yaml"
        shell:
            "mkdir -p {output} && hisat2-build -p {threads} {input.fasta} {params.prefix} 2> {log}"


rule hisat2_align_pe:
    input:
        r1=get_trim_fastq1,
        r2=get_trim_fastq2,
        idx=config["ref"]["index"] + "_hisat2/",
        ss=[] if hisat2_index_splice else "hisat2_prep/genome.ss",
    output:
        "hisat2/{trimmer}_pe/{sample}.{unit}.bam"
    log:
        "logs/hisat2/{trimmer}_pe/{sample}.{unit}.log"
    params:
      ## --new summary to allow multiqc parsing and 
      ## --dta to use XS BAM alignment information for stringtie downstream
        #extra="--new-summary --dta",
        extra="{}".format(config["params"]["hisat2"]),
        ss_arg="" if hisat2_index_splice else "--known-splicesite-infile hisat2_prep/genome.ss",
        idx=config["ref"]["index"] + "_hisat2/genome",
    threads: config["params"]["hisat2cpu"]
    wildcard_constraints:
        unit=r"rep\d+"
    resources: runtime=480, mem_mb=config["params"]["hisat2ram"], cpus=config["params"]["hisat2cpu"]
    conda:
        "../envs/hisat2.yaml"
    shell:
        "(hisat2 --threads {threads} -x {params.idx} {params.ss_arg} {params.extra} "
        "--rg-id {wildcards.sample} --rg SM:{wildcards.sample} --rg PL:ILLUMINA "
        "-1 {input.r1} -2 {input.r2} | samtools view -Sbh -o {output}) 2> {log}"

rule hisat2_align_se:
    input:
        r1=get_trim_fastq1,
        idx=config["ref"]["index"] + "_hisat2/",
        ss=[] if hisat2_index_splice else "hisat2_prep/genome.ss",
    output:
        "hisat2/{trimmer}_se/{sample}.{unit}.bam"
    log:
        "logs/hisat2/{trimmer}_se/{sample}.{unit}.log"
    params:
      ## --new summary to allow multiqc parsing and 
      ## --dta to use XS BAM alignment information for stringtie downstream
        #extra="--new-summary --dta",
        extra="{}".format(config["params"]["hisat2"]),
        ss_arg="" if hisat2_index_splice else "--known-splicesite-infile hisat2_prep/genome.ss",
        idx=config["ref"]["index"] + "_hisat2/genome",
    threads: config["params"]["hisat2cpu"]
    wildcard_constraints:
        unit=r"rep\d+"
    resources: runtime=480, mem_mb=config["params"]["hisat2ram"], cpus=config["params"]["hisat2cpu"]
    conda:
        "../envs/hisat2.yaml"
    shell:
        "(hisat2 --threads {threads} -x {params.idx} {params.ss_arg} {params.extra} "
        "--rg-id {wildcards.sample} --rg SM:{wildcards.sample} --rg PL:ILLUMINA "
        "-U {input.r1} | samtools view -Sbh -o {output}) 2> {log}"

rule sambamba_sort_se:
    input:
        "hisat2/{trimmer}_se/{sample}.{unit}.bam"
    output:
        "hisat2/{trimmer}_se/{sample}.{unit}.sorted.bam"
    log:
        "logs/hisat2/{trimmer}_se/sambamba-sort/{sample}.{unit}.log"
    params: ""
    threads: config["params"]["sambambacpu"]
    wildcard_constraints:
        unit=r"rep\d+"
    resources: runtime=480, mem_mb=config["params"]["sambambaram"], cpus=config["params"]["sambambacpu"]
    wrapper:
        f"{wrappers_version}/bio/sambamba/sort"

rule sambamba_sort_pe:
    input:
        "hisat2/{trimmer}_pe/{sample}.{unit}.bam"
    output:
        "hisat2/{trimmer}_pe/{sample}.{unit}.sorted.bam"
    log:
        "logs/hisat2/{trimmer}_pe/sambamba-sort/{sample}.{unit}.log"
    params: ""
    threads: config["params"]["sambambacpu"]
    wildcard_constraints:
        unit=r"rep\d+"
    resources: runtime=480, mem_mb=config["params"]["sambambaram"], cpus=config["params"]["sambambacpu"]
    wrapper:
        f"{wrappers_version}/bio/sambamba/sort"

rule samtools_index_hisat2:
    input:
        "hisat2/{trimmer}_{pese}/{sample}.{unit}.sorted.bam"
    output:
        f"hisat2/{{trimmer}}_{{pese}}/{{sample}}.{{unit}}.sorted.bam{bam_index_ext}"
    params:
        extra="-c" if bam_index == "csi" else "",
        # sambamba sort automatically writes a .bai alongside sorted.bam, which is invalid for
        # chromosomes >512 Mb; remove it when indexing as .csi so tools never load a corrupt .bai.
        rm_bai=lambda wc, input: f"rm -f '{input[0]}.bai' && " if bam_index == "csi" else ""
    threads: 1
    resources: runtime=480, mem_mb=2000, cpus=1
    conda:
        "../envs/hisat2.yaml"
    shell:
        "{params.rm_bai}samtools index {params.extra} {input} {output}"

##Salmon Section
rule salmon_index:
    input:
        sequences=config["ref"]["transcriptomefa"] or [],
    output:
        multiext(
            "salmon/transcriptome_index/",
            "complete_ref_lens.bin",
            "ctable.bin",
            "ctg_offsets.bin",
            "duplicate_clusters.tsv",
            "info.json",
            "mphf.bin",
            "pos.bin",
            "pre_indexing.log",
            "rank.bin",
            "refAccumLengths.bin",
            "ref_indexing.log",
            "reflengths.bin",
            "refseq.bin",
            "seq.bin",
            "versionInfo.json",
        ),
        idxdir=directory("salmon/transcriptome_index"),
    log:
        "logs/salmon/transcriptome_index.log",
    threads: config["params"]["salmoncpu"]
    resources: runtime=480, mem_mb=config["params"]["salmonram"], cpus=config["params"]["salmoncpu"]
    params:
        # optional parameters
        extra="",
    wrapper:
        f"{wrappers_version}/bio/salmon/index"


if runmosdepth:
    rule salmon_quant_reads_pe:
        input:
            r1=get_trim_fastq1,
            r2=get_trim_fastq2,
            index="salmon/transcriptome_index",
        output:
            quant="salmon/{trimmer}_pe/{sample}.{unit}/quant.sf",
            lib="salmon/{trimmer}_pe/{sample}.{unit}/lib_format_counts.json",
            bam=temp("salmon/{trimmer}_pe/{sample}.{unit}.sorted.bam"),
            idx=temp(f"salmon/{{trimmer}}_pe/{{sample}}.{{unit}}.sorted.bam{bam_index_ext}"),
        log:
            "logs/salmon/{trimmer}_pe/{sample}.{unit}.log",
        params:
            libtype="A",
            extra="--gcBias",
            outdir=lambda wc, output: os.path.dirname(output.quant),
            sort_threads=lambda wc, threads: min(4, max(1, threads // 4)),
            salmon_threads=lambda wc, threads: max(1, threads - min(4, max(1, threads // 4))),
            index_extra="-c" if bam_index == "csi" else "",
        threads: config["params"]["salmoncpu"]
        resources: runtime=480, mem_mb=config["params"]["salmonram"], cpus=config["params"]["salmoncpu"]
        conda:
            "../envs/salmon.yaml"
        shell:
            """
            tmpdir=$(mktemp -d)
            trap 'rm -rf "$tmpdir"' EXIT
            salmon quant --index {input.index} --libType {params.libtype} \
                -1 {input.r1} -2 {input.r2} --output {params.outdir} \
                --threads {params.salmon_threads} {params.extra} --writeMappings=- 2> {log} \
                | samtools sort -@ {params.sort_threads} -T "$tmpdir/sort" -o {output.bam} - 2>> {log}
            samtools index -@ {params.sort_threads} {params.index_extra} {output.bam} {output.idx} 2>> {log}
            """

    rule salmon_quant_reads_se:
        input:
            r=get_trim_fastq1,
            index="salmon/transcriptome_index",
        output:
            quant="salmon/{trimmer}_se/{sample}.{unit}/quant.sf",
            lib="salmon/{trimmer}_se/{sample}.{unit}/lib_format_counts.json",
            bam=temp("salmon/{trimmer}_se/{sample}.{unit}.sorted.bam"),
            idx=temp(f"salmon/{{trimmer}}_se/{{sample}}.{{unit}}.sorted.bam{bam_index_ext}"),
        log:
            "logs/salmon/{trimmer}_se/{sample}.{unit}.log",
        params:
            libtype="A",
            extra="--gcBias",
            outdir=lambda wc, output: os.path.dirname(output.quant),
            sort_threads=lambda wc, threads: min(4, max(1, threads // 4)),
            salmon_threads=lambda wc, threads: max(1, threads - min(4, max(1, threads // 4))),
            index_extra="-c" if bam_index == "csi" else "",
        threads: config["params"]["salmoncpu"]
        resources: runtime=480, mem_mb=config["params"]["salmonram"], cpus=config["params"]["salmoncpu"]
        conda:
            "../envs/salmon.yaml"
        shell:
            """
            tmpdir=$(mktemp -d)
            trap 'rm -rf "$tmpdir"' EXIT
            salmon quant --index {input.index} --libType {params.libtype} \
                -r {input.r} --output {params.outdir} \
                --threads {params.salmon_threads} {params.extra} --writeMappings=- 2> {log} \
                | samtools sort -@ {params.sort_threads} -T "$tmpdir/sort" -o {output.bam} - 2>> {log}
            samtools index -@ {params.sort_threads} {params.index_extra} {output.bam} {output.idx} 2>> {log}
            """
else:
    rule salmon_quant_reads_pe:
        input:
            r1=get_trim_fastq1,
            r2=get_trim_fastq2,
            index="salmon/transcriptome_index",
        output:
            quant="salmon/{trimmer}_pe/{sample}.{unit}/quant.sf",
            lib="salmon/{trimmer}_pe/{sample}.{unit}/lib_format_counts.json",
            dirout=directory("salmon/{trimmer}_pe/{sample}.{unit}/"),
        log:
            "logs/salmon/{trimmer}_pe/{sample}.{unit}.log",
        params:
            # optional parameters
            libtype="A",
            extra="--gcBias",
        threads: config["params"]["salmoncpu"]
        resources: runtime=480, mem_mb=config["params"]["salmonram"], cpus=config["params"]["salmoncpu"]
        wrapper:
            f"{wrappers_version}/bio/salmon/quant"

    rule salmon_quant_reads_se:
        input:
            r=get_trim_fastq1,
            index="salmon/transcriptome_index/",
        output:
            quant="salmon/{trimmer}_se/{sample}.{unit}/quant.sf",
            lib="salmon/{trimmer}_se/{sample}.{unit}/lib_format_counts.json",
            dirout=directory("salmon/{trimmer}_se/{sample}.{unit}/"),
        log:
            "logs/salmon/{trimmer}_se/{sample}.{unit}.log",
        params:
            # optional parameters
            libtype="A",
            extra="--gcBias",
        threads: config["params"]["salmoncpu"]
        resources: runtime=480, mem_mb=config["params"]["salmonram"], cpus=config["params"]["salmoncpu"]
        wrapper:
            f"{wrappers_version}/bio/salmon/quant"

rule samtools_flagstat_star:
    input:
        "star/{trimmer}_{pese}/{sample}.{unit}/{sample}.{unit}_Aligned.sortedByCoord.out.bam" 
    output:
        "star/{trimmer}_{pese}/{sample}.{unit}/{sample}.{unit}_Aligned.sortedByCoord.out.bam.flagstat" 
    params:
        "" # optional params string
    threads: 1
    resources: runtime=320, mem_mb=16000, cpus=1
    wrapper:
        f"{wrappers_version}/bio/samtools/flagstat"

rule samtools_flagstat_hisat2:
    input:
        "hisat2/{trimmer}_{pese}/{sample}.{unit}.sorted.bam" 
    output:
        "hisat2/{trimmer}_{pese}/{sample}.{unit}.sorted.bam.flagstat" 
    params:
        "" # optional params string
    threads: 1
    resources: runtime=320, mem_mb=16000, cpus=1
    wrapper:
        f"{wrappers_version}/bio/samtools/flagstat"

