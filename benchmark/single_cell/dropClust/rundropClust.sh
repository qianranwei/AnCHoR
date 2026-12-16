#!/bin/bash

DATA_DIR="/data/coding/DATASETS"
LOG_DIR="/data/coding/results/dropClust/logs"
OUT_FILE="/data/coding/results/dropClust/max_memory.txt"

mkdir -p "$LOG_DIR"

# 写表头
if [ ! -f "$OUT_FILE" ]; then
    echo -e "Dataset\tMaxMemory_KB\tElapsed_Time_s" > "$OUT_FILE"
fi

for dataset_path in "$DATA_DIR"/*; do
    if [ -d "$dataset_path" ]; then
        
        dataset=$(basename "$dataset_path")

        if grep -q "^${dataset}[[:space:]]" "$OUT_FILE"; then
            echo "Skip (already done): $dataset"
            continue
        fi
        
        log_file="$LOG_DIR/${dataset}.log"

        echo "Running dataset: $dataset"

        # 运行并记录 time 输出
        /data/coding/micromamba/envs/dropClust/bin/time -v \
        Rscript results/dropClust/rundropClust.R "$dataset" \
        > "$log_file" 2>&1

        # 提取最大内存
        max_mem=$(grep "Maximum resident set size" "$log_file" | awk '{print $6}')

        # 提取运行时间（Elapsed）
        elapsed=$(grep "Elapsed (wall clock) time" "$log_file" | awk '{print $8}')

        # 将时间转换为秒（格式可能是 h:mm:ss 或 m:ss）
        elapsed_sec=$(echo "$elapsed" | awk -F: '{
            if (NF==3) {print $1*3600 + $2*60 + $3}
            else if (NF==2) {print $1*60 + $2}
            else {print $1}
        }')

        # 写入汇总文件
        echo -e "${dataset}\t${max_mem}\t${elapsed_sec}" >> "$OUT_FILE"

    fi
done

echo "All jobs finished."
