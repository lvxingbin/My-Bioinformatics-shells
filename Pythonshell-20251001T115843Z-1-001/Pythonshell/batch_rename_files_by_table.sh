#!/bin/bash
# set -euo pipefail # Uncomment this line for stricter error handling (optional)

# --- 配置 ---
RENAME_TABLE="advanced_rename_table.txt" # 你的重命名表文件名
FILE_SUFFIX=".fq.gz"                     # 你的文件后缀

# --- 脚本参数 (可选) ---
DRY_RUN=false           # 设置为 true 时，只打印将要执行的操作，而不实际重命名
FORCE_OVERWRITE=false   # 设置为 true 时，如果目标文件已存在，则强制覆盖 (不推荐，请谨慎使用!)

# --- 帮助信息 ---
function show_help() {
    echo "用法: $0 [-t <表文件>] [-s <后缀>] [-d] [-f]"
    echo "根据指定的表重命名文件。表文件每行包含 '旧前缀 新前缀'。"
    echo "脚本会查找所有以 '旧前缀' 开头，以 '后缀' 结尾的文件，并用 '新前缀' 替换 '旧前缀'。"
    echo "例如: 如果表是 'SRR123 NewSample'，文件是 'SRR123_R1.fq.gz'，它会被重命名为 'NewSample_R1.fq.gz'。"
    echo ""
    echo "选项:"
    echo "  -t <表文件>  指定重命名表文件 (默认: $RENAME_TABLE)"
    echo "  -s <后缀>    指定文件后缀 (默认: $FILE_SUFFIX)"
    echo "  -d           干运行模式 (Dry Run)，只显示操作，不实际执行。"
    echo "  -f           强制覆盖模式，如果目标文件已存在，则覆盖 (危险，请谨慎使用!)。"
    echo "  -h           显示此帮助信息。"
    echo ""
    echo "示例:"
    echo "  $0"
    echo "  $0 -t my_adv_table.txt"
    echo "  $0 -d  # 干运行模式，检查将要重命名的文件"
}

# --- 解析命令行参数 ---
while getopts "t:s:dfh" opt; do
    case "$opt" in
        t) RENAME_TABLE="$OPTARG" ;;
        s) FILE_SUFFIX="$OPTARG" ;;
        d) DRY_RUN=true ;;
        f) FORCE_OVERWRITE=true ;;
        h) show_help; exit 0 ;;
        \?) echo "无效选项: -$OPTARG" >&2; show_help; exit 1 ;;
    esac
done
shift $((OPTIND-1))

# --- 检查表文件是否存在 ---
if [[ ! -f "$RENAME_TABLE" ]]; then
    echo "错误: 重命名表文件 '$RENAME_TABLE' 不存在。" >&2
    show_help
    exit 1
fi

echo "--- 高级文件重命名脚本 ---"
echo "正在使用重命名表: '$RENAME_TABLE'"
echo "文件后缀: '$FILE_SUFFIX'"
if $DRY_RUN; then
    echo "警告: 处于干运行模式 (Dry Run)，不会实际修改文件！"
fi
if $FORCE_OVERWRITE; then
    echo "警告: 处于强制覆盖模式，目标文件若存在将被覆盖！请谨慎！"
fi
echo "----------------------"

# 启用 nullglob 选项，以便在没有匹配文件时，glob 模式扩展为空
shopt -s nullglob

# 逐行读取重命名表
while IFS=$' \t' read -r old_prefix new_prefix; do
    # 跳过空行和以 # 开头的注释行
    [[ -z "$old_prefix" || "$old_prefix" =~ ^# ]] && continue

    echo "处理前缀: '$old_prefix' -> '$new_prefix'"

    # 查找所有匹配的文件
    # 使用数组来存储匹配的文件名，以处理包含空格的文件名
    matched_files=("${old_prefix}"*${FILE_SUFFIX})

    # 检查是否有文件匹配
    if [[ ${#matched_files[@]} -eq 0 || "${matched_files[0]}" == "${old_prefix}*${FILE_SUFFIX}" ]]; then
        echo "  - 警告: 未找到任何以 '$old_prefix' 开头并以 '$FILE_SUFFIX' 结尾的文件。跳过此条目。"
        continue
    fi

    for original_file in "${matched_files[@]}"; do
        # 提取不带后缀的原始文件名 (例如: SRR1234567_R1)
        base_original=$(basename "$original_file" "$FILE_SUFFIX")

        # 检查 old_prefix 是否是 base_original 的前缀
        if [[ "$base_original" != "$old_prefix"* ]]; then
            echo "  - 错误: 文件 '$original_file' 不符合预期前缀 '$old_prefix'。跳过此文件。"
            continue
        fi

        # 提取 old_prefix 之后的部分 (例如: _R1)
        # ${variable#pattern} 从字符串开头删除最短匹配的pattern
        unique_part="${base_original#"$old_prefix"}"

        # 构造新的文件名
        target_file="${new_prefix}${unique_part}${FILE_SUFFIX}"

        echo "  - 计划重命名: '$original_file' -> '$target_file'"

        # 检查目标文件是否已存在 (如果不是强制覆盖模式)
        if [[ -f "$target_file" ]]; then
            if $FORCE_OVERWRITE; then
                echo "    - 警告: 目标文件 '$target_file' 已存在，将强制覆盖。"
            else
                echo "    - 错误: 目标文件 '$target_file' 已存在。为防止意外覆盖，跳过此文件。请手动处理或使用 -f 选项。"
                continue
            fi
        fi

        # 执行重命名操作 (或模拟干运行)
        if $DRY_RUN; then
            echo "    - 干运行: 将把 '$original_file' 重命名为 '$target_file'"
        else
            echo "    - 执行重命名: '$original_file' -> '$target_file'"
            mv "$original_file" "$target_file"
            if [[ $? -eq 0 ]]; then
                echo "    - 成功重命名。"
            else
                echo "    - 失败重命名！请检查权限或文件名。"
            fi
        fi
    done

done < "$RENAME_TABLE"

# 禁用 nullglob，恢复默认行为
shopt -u nullglob

echo "----------------------"
echo "文件重命名过程完成。"