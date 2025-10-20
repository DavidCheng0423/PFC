from openpyxl import load_workbook

# 加载Excel文件
wb = load_workbook('数据集.xlsx')
ws = wb.active

# 读取C5:C84和E5:G84范围的数据
data = []
for row in range(5, 85):  # 5到84行
    row_data = []
    # 读取C列
    row_data.append(ws[f'C{row}'].value)
    # 读取E、F、G列
    for col in ['E', 'F', 'G']:
        row_data.append(ws[f'{col}{row}'].value)
    data.append(row_data)

# 写入文本文件
with open('Hayashi2015.txt', 'w', encoding='utf-8') as f:
    for row in data:
        # 将每行数据转换为字符串，用制表符分隔
        line = '\t'.join(str(cell) if cell is not None else '' for cell in row)
        f.write(line + '\n')

print("数据已成功写入 Hayashi2015.txt 文件")
