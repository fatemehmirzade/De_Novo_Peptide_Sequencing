#!/bin/bash

module load BLAST+

files=(Input_fastas/masked_fastas/*.fasta)
total=${#files[@]}
max_jobs=16   # one blastp process per allocated CPU
start_time=$SECONDS

mkdir -p Output_files
echo "Starting BLAST on $total files (up to $max_jobs in parallel)..."
echo "---------------------------------------------------"

count=0
for fasta in "${files[@]}"; do
    base=$(basename "$fasta" .fasta)
    outfile="Output_files/${base}_blast.txt"
    count=$((count + 1))

    if [ -s "$outfile" ]; then
        echo "[${count}/${total}] Skipping $base (already done)"
        continue
    fi

    # cap concurrency at $max_jobs
    while [ "$(jobs -rp | wc -l)" -ge "$max_jobs" ]; do
        sleep 1
    done

    (
        blastp \
            -task blastp-short \
            -query "$fasta" \
            -db Databases/human_masked_db/human_reference \
            -outfmt "6 qseqid sseqid qseq sseq pident evalue bitscore qcovs stitle" \
            -qcov_hsp_perc 100 \
            -num_threads 1 \
            -out "$outfile"
        if [ $? -eq 0 ]; then
            echo "ok [${count}/${total}] Finished $base"
        else
            echo "x [${count}/${total}] Failed $base"
        fi
    ) &
done

wait
echo "---------------------------------------------------"
elapsed=$((SECONDS - start_time))
echo "All $total files finished in ${elapsed}s."