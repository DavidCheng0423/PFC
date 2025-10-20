import openpyxl
from openpyxl import Workbook
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter
import pandas as pd
import numpy as np


input_filename = "Eta2with_ET_0.0to10KeV_MT_0.0to5.0withEcutjdispersion.txt"
output_filename = "Eta2.xlsx"

def TranToXlsxEta2():

    # 读取文本文件所有行
    with open(input_filename, 'r') as f:
        lines = f.readlines()

    # 计算最大行数需求
    max_n = 16
    max_m = 201
    max_lines_needed = 206 * max_n  # 最大需要206*100行
    if len(lines) < max_lines_needed:
        print(f"警告: 文本文件只有 {len(lines)} 行，但需要至少 {max_lines_needed} 行")
        # 调整最大n值以避免越界
        max_n = len(lines) // 206
        print(f"将自动调整n的最大值为 {max_n}")

    # 创建空DataFrame (730行 x 100列)
    df = pd.DataFrame(np.nan, index=range(1, 206), columns=range(1, 101))

    # 填充数据
    for n in range(1, max_n + 1):
        base_index = 206 * n - 206  # 206*n - 206 = 206*(n-1) (0-based索引)
        
        for m in range(1, max_m + 1):
            line_index = base_index + (m - 1)  # 206n-730 + m - 1 (0-based索引)
            
            if line_index >= len(lines):
                break
            
            try:
                # 处理行数据：分割并获取第二列
                parts = lines[line_index].split()
                if len(parts) >= 2:
                    value = float(parts[1])
                    # 写入Excel位置 (m, n)
                    df.at[m, n] = value
            except Exception as e:
                print(f"错误处理行 {line_index+1} (n={n}, m={m}): {str(e)}")
                df.at[m, n] = np.nan

    # 保存到Excel
    df.to_excel(output_filename, sheet_name='Eta2', index=True, index_label='m')

    print(f"数据处理完成! 结果已保存到 {output_filename}")
    print(f"数据范围: m=1-{max_m}, n=1-{max_n}")
    print(f"Excel中的位置: 行=m, 列=n (B列为n=1, C列为n=2, 以此类推)")

def TranToXlsx():
    wb = Workbook()
    ws = wb.active
    ws.title = "整理数据"

    # 设置列标题
    ws['A1'] = "第一列"
    ws['B1'] = "第二列"

    row_num = 2  # Excel数据起始行
    processed_count = 0  # 实际处理的数据行计数器

    with open(input_filename, 'r', encoding='utf-8') as file:
        for line_num, line in enumerate(file, start=1):  # 文件行号从1开始
            if 2 <= line_num <= 101:  # 只处理第2-101行
                cleaned_line = line.strip()
                if cleaned_line:
                    data = cleaned_line.split()
                    if len(data) >= 2:
                        # 写入Excel并更新行号
                        ws.cell(row=row_num, column=1, value=data[0])
                        ws.cell(row=row_num, column=2, value=data[1])
                        row_num += 1
                        processed_count += 1
                    else:
                        print(f"警告: 文件第 {line_num} 行数据不完整: {line.strip()}")

    wb.save(output_filename)
    print(f"数据已成功写入 {output_filename}")
    print(f"共转换了 {processed_count} 行有效数据（原始文件第2-101行）")

def TranToNormal():
    # 加载现有工作簿
    wb = load_workbook(output_filename)
    ws = wb.active

    # 设置数值格式（保留7位小数）
    number_format = '0.0000000'

    # 循环处理A2:B101区域
    for row in range(2, 102):  # 行号范围2-101
        for src_col in [1, 2]:  # A列和B列
            # 获取原始值并确保转换为float
            cell_value = ws.cell(row=row, column=src_col).value
            try:
                num = float(cell_value) if not isinstance(cell_value, (int, float)) else cell_value
            except ValueError:
                print(f"行{row}列{get_column_letter(src_col)} 数据格式错误: {cell_value}")
                continue
            
            # 计算目标列（D列对应4，E列对应5）
            dst_col = src_col + 3
            # 写入转换后的值并设置格式
            ws.cell(row=row, column=dst_col, value=num).number_format = number_format

    # 添加结果列标题
    ws['D1'] = "自然计数D列"
    ws['E1'] = "自然计数E列"

    # 保存修改后的文件
    wb.save(output_filename)
    print("科学计数法转换完成，结果保存在Eta2_with_conversion.xlsx的D2:E101区域")

TranToXlsxEta2()