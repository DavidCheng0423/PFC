import openpyxl
from openpyxl import Workbook

input_filename = "Eta2with_ET_0.0to10KeV_MT_0.0to5.0withEcutjdispersion.txt"
output_filename = "Eta2.xlsx"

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
