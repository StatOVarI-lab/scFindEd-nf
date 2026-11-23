process MERGE_READS {

  tag "${sample_id}"
  publishDir "${params.outdir}/merge", mode: 'copy', pattern: "*.fastp.{json,html}"

  conda "$projectDir/envs/merge.yml"

  cpus params.threads ?: 4

  input:
    tuple val(sample_id), path(r1), path(r2)

  output:
    tuple val(sample_id), path("${sample_id}.merged.fastq.gz"), emit: merged
    path("${sample_id}.fastp.json"), emit: json
    path("${sample_id}.fastp.html"), emit: html

  script:
"""
set -euo pipefail

# Merge overlapping paired-end reads into single consensus fragments.
# Only merged reads are written (--merged_out); non-overlapping / unmerged
# pairs are discarded, giving a merged-only single-end FASTQ downstream.
# fastp's default adapter and quality trimming is applied.
fastp \\
  -i ${r1} -I ${r2} \\
  --merge --merged_out ${sample_id}.merged.fastq.gz \\
  --json ${sample_id}.fastp.json \\
  --html ${sample_id}.fastp.html \\
  --thread ${task.cpus}

test -f ${sample_id}.merged.fastq.gz
"""
}
