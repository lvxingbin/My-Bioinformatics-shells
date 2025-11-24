import sys
import os
import argparse
from collections import defaultdict # Use defaultdict for easier dictionary building

def parse_attributes(attr_string):
    """
    解析GFF3文件的第9列（attributes）。
    返回一个字典，键是属性名（如ID, Name, Parent），值是属性值。
    处理可能存在的多个父级（Parent=rna1,rna2,...）的情况，返回父级列表。
    """
    attributes = {}
    if attr_string == ".":
        return attributes
    parts = attr_string.strip().split(';')
    for part in parts:
        if not part: continue
        if '=' not in part: continue
        key, value = part.split('=', 1)
        if key == 'Parent':
            attributes[key] = [p.strip() for p in value.strip().split(',')]
        else:
            attributes[key] = value.strip()
    return attributes

def get_gene_exon_intron_details(gff_file_path, target_gene_name):
    """
    解析GFF3文件，根据基因名查找基因长度、外显子/内含子总长度和数目。

    Args:
        gff_file_path (str): GFF3文件的路径。
        target_gene_name (str): 要查询的基因名（可以是ID或Name）。

    Returns:
        tuple: (gene_length, total_exon_length, exon_count, 
                total_intron_length, total_intron_count)
               如果找不到基因，则返回 (None, None, None, None, None)。
    """
    target_gene_id = None
    gene_start = None
    gene_end = None
    relevant_mrna_ids = set()

    # --- Pass 1: 查找目标基因及其相关的mRNA ID ---
    f_gff_pass1 = None
    try:
        f_gff_pass1 = open(gff_file_path, 'r')
        for line in f_gff_pass1:
            if line.startswith('#') or not line.strip(): continue
            fields = line.strip().split('\t')
            if len(fields) != 9: continue

            feature_type = fields[2]
            attributes = parse_attributes(fields[8])

            if feature_type == 'gene':
                gene_id_attr = attributes.get('ID')
                gene_name_attr = attributes.get('Name')
                if (gene_id_attr == target_gene_name) or \
                   (gene_name_attr == target_gene_name):
                    if target_gene_id is None: # Take the first match
                        if gene_id_attr:
                            target_gene_id = gene_id_attr
                            try:
                                gene_start = int(fields[3])
                                gene_end = int(fields[4])
                            except ValueError:
                                print(f"警告 (基因 {target_gene_name}): 基因坐标无效。", file=sys.stderr)
                                target_gene_id = None # Invalidate
                        else:
                             print(f"警告 (基因 {target_gene_name}): 匹配的基因缺少ID属性。", file=sys.stderr)
                    else:
                         print(f"警告 (基因 {target_gene_name}): 找到多个匹配基因，使用第一个 (ID={target_gene_id})。", file=sys.stderr)

            elif feature_type in ('mRNA', 'transcript') and target_gene_id:
                parents = attributes.get('Parent', [])
                if target_gene_id in parents:
                    mrna_id = attributes.get('ID')
                    if mrna_id:
                        relevant_mrna_ids.add(mrna_id)
    except Exception as e:
        print(f"错误：处理GFF文件Pass 1时出错: {e}", file=sys.stderr)
        return None, None, None, None, None
    finally:
        if f_gff_pass1: f_gff_pass1.close()

    if target_gene_id is None or gene_start is None or gene_end is None:
        return None, None, None, None, None # Gene not found or invalid

    gene_length = gene_end - gene_start + 1

    if not relevant_mrna_ids:
        # Gene found, but no mRNAs listed. Assume 0 exons/introns.
        return gene_length, 0, 0, 0, 0

    # --- Pass 2: 收集所有相关外显子，按mRNA分组 ---
    # 使用defaultdict简化代码：如果键不存在，自动创建空列表
    exons_by_mrna = defaultdict(list)
    all_relevant_exon_coords = set() # 用于计算总外显子长度和计数（处理跨mRNA共享）

    f_gff_pass2 = None
    try:
        f_gff_pass2 = open(gff_file_path, 'r')
        for line in f_gff_pass2:
            if line.startswith('#') or not line.strip(): continue
            fields = line.strip().split('\t')
            if len(fields) != 9: continue

            feature_type = fields[2]
            if feature_type == 'exon':
                attributes = parse_attributes(fields[8])
                parents = attributes.get('Parent', [])
                
                is_relevant_exon = False
                current_exon_parents = []
                for p_id in parents:
                    if p_id in relevant_mrna_ids:
                        is_relevant_exon = True
                        current_exon_parents.append(p_id)
                
                if is_relevant_exon:
                    try:
                        exon_start = int(fields[3])
                        exon_end = int(fields[4])
                        exon_coords = (exon_start, exon_end)
                        
                        # 添加到按mRNA分组的字典
                        for mrna_id in current_exon_parents:
                            exons_by_mrna[mrna_id].append(exon_coords)
                            
                        # 添加到总外显子集合（使用坐标元组作为键去重）
                        all_relevant_exon_coords.add(exon_coords)
                            
                    except ValueError:
                         print(f"警告 (基因 {target_gene_id}): 外显子坐标无效。行: {line.strip()}", file=sys.stderr)

    except Exception as e:
        print(f"错误：处理GFF文件Pass 2时出错: {e}", file=sys.stderr)
        # 可能只收集了部分外显子，结果不完整
        return gene_length, None, None, None, None # Indicate failure
    finally:
        if f_gff_pass2: f_gff_pass2.close()

    # --- 计算总的外显子数和长度 (基于去重后的坐标) ---
    total_exon_count = len(all_relevant_exon_coords)
    total_exon_length = sum(end - start + 1 for start, end in all_relevant_exon_coords)

    # --- 计算内含子 ---
    total_intron_count = 0
    total_intron_length = 0

    for mrna_id in exons_by_mrna:
        exons = exons_by_mrna[mrna_id]
        if len(exons) < 2:
            continue # 需要至少2个外显子才能有内含子

        # 按起始坐标排序外显子
        exons.sort()

        # 计算此mRNA的内含子
        num_introns_this_mrna = len(exons) - 1
        total_intron_count += num_introns_this_mrna

        # 计算内含子长度
        for i in range(num_introns_this_mrna):
            end_prev_exon = exons[i][1]
            start_next_exon = exons[i+1][0]
            
            # 确保外显子不重叠或接触
            if start_next_exon > end_prev_exon + 1:
                intron_len = start_next_exon - end_prev_exon - 1
                total_intron_length += intron_len
            # else: gap is 0 or negative (overlap/touching), ignore

    return gene_length, total_exon_length, total_exon_count, total_intron_length, total_intron_count

# --- 主程序入口 ---
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="从GFF3文件中提取基因列表中指定基因的长度、外显子和内含子的总长度与数目。")
    parser.add_argument("gff_file", help="输入的GFF3文件路径")
    parser.add_argument("gene_list_file", help="包含要查询的基因名称列表的文件路径（每行一个基因名/ID）")
    parser.add_argument("-o", "--output", help="将结果输出到指定文件，而不是标准输出（可选）")

    args = parser.parse_args()

    if not os.path.exists(args.gff_file):
        print(f"错误：GFF文件 '{args.gff_file}' 不存在。", file=sys.stderr)
        sys.exit(1)

    gene_names_to_query = []
    try:
        with open(args.gene_list_file, 'r') as f_genes:
            gene_names_to_query = [line.strip() for line in f_genes if line.strip()]
    except FileNotFoundError:
        print(f"错误：基因列表文件 '{args.gene_list_file}' 不存在。", file=sys.stderr)
        sys.exit(1)
    except IOError as e:
        print(f"错误：无法读取基因列表文件 '{args.gene_list_file}': {e}", file=sys.stderr)
        sys.exit(1)

    if not gene_names_to_query:
        print(f"信息：基因列表文件 '{args.gene_list_file}' 为空。", file=sys.stderr)
        sys.exit(0)

    output_lines = []
    # 更新表头
    output_lines.append("Gene_Name\tGene_Length\tExon_Count\tTotal_Exon_Length\tIntron_Count\tTotal_Intron_Length")

    total_genes = len(gene_names_to_query)
    processed_count = 0
    found_count = 0

    print(f"开始处理 {total_genes} 个基因...")

    for target_gene in gene_names_to_query:
        processed_count += 1
        if processed_count % 100 == 0 or processed_count == total_genes:
             print(f"  处理中: {processed_count}/{total_genes}...", file=sys.stderr)

        results = get_gene_exon_intron_details(args.gff_file, target_gene)

        if results[0] is not None: # Check if gene_length is not None (means gene was found)
            found_count += 1
            gene_len, exon_len, exon_num, intron_len, intron_num = results
             # Use str() to handle potential None values if calculation failed mid-way (though None should only happen if gene not found)
            output_lines.append(f"{target_gene}\t{gene_len}\t{exon_num}\t{exon_len}\t{intron_num}\t{intron_len}")
        else:
            # Gene not found or error during processing
            output_lines.append(f"{target_gene}\tNot_Found\tNot_Found\tNot_Found\tNot_Found\tNot_Found")

    print(f"处理完成。在 {total_genes} 个查询基因中，找到了 {found_count} 个基因的信息。")

    output_string = "\n".join(output_lines)

    if args.output:
        try:
            with open(args.output, 'w') as f_out:
                f_out.write(output_string + "\n")
            print(f"结果已写入文件: {args.output}")
        except IOError as e:
            print(f"错误：无法写入输出文件 '{args.output}': {e}", file=sys.stderr)
            print("\n--- 输出结果 (因写入文件失败) ---\n")
            print(output_string)
            sys.exit(1)
    else:
        print("\n--- 输出结果 ---\n")
        print(output_string)

    sys.exit(0)