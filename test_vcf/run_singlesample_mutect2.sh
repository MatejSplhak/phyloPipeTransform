mkdir -p /tmp/gatk_tmp

python3 /opt/gatk-4.4.0.0/gatk --java-options "-Xmx64g -Djava.io.tmpdir=/tmp/gatk_tmp" \
    Mutect2 \
    -R ../../../space.and.time.monika/helper_files/hg38.fa \
    -I ../../../phylogeny.sample/tracerx/CRUK0001_BS_GL.bam \
    -I ../../../phylogeny.sample/tracerx/CRUK0001_SU_T1-R3.bam \
    -normal CRUK0001_BS_GL \
    --germline-resource ../../../COLO829/af-only-gnomad.hg38.vcf.gz \
    --native-pair-hmm-threads 10 \
    -O TRACERX_mutec_CRUK0001-R3.vcf.gz
