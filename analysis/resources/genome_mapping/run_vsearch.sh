#!/bin/bash
#SBATCH --job-name=function_predict
#SBATCH -N 1
#SBATCH -n 28
#SBATCH -p cu
#SBATCH --mem=250G
#SBATCH -o out.out
#SBATCH -e out.err

set -euo pipefail

# Optional conda activation when running in a cluster job
if [[ -n "${CONDA_ENV:-}" ]]; then
    set +u
    eval "$(conda shell.bash hook)"
    conda activate "${CONDA_ENV}"
    set -u
fi

queries="data/feces_seq_16S_SLIVA.fasta"
database="data/barrnap.fna"

# If GENOME_DIR is provided (containing *.fasta/*.fna isolate assemblies), predict
# 16S rRNA genes with barrnap; otherwise fetch pre-extracted barrnap.fna from Release.
if [[ -n "${GENOME_DIR:-}" ]]; then
    tmp_dir=$(mktemp -d)
    trap 'rm -rf "${tmp_dir}"' EXIT
    : > "${database}"
    shopt -s nullglob
    for genome_fa in "${GENOME_DIR}"/*.fasta "${GENOME_DIR}"/*.fna; do
        genome_id=$(basename "${genome_fa}")
        genome_id=${genome_id%.*}
        barrnap --quiet --threads "${CPUS:-4}" --outseq "${tmp_dir}/16S_${genome_id}.fasta" "${genome_fa}"
        cat "${tmp_dir}/16S_${genome_id}.fasta" >> "${database}"
    done
else
    bash ../../../download_release_data.sh genome_mapping
fi

vsearch --usearch_global "${queries}" --db "${database}" --id 0.99 --blast6out data/vsearch_blast.out
