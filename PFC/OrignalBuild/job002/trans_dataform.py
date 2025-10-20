'''
import openpyxl
from openpyxl.utils import get_column_letter

# 加载Excel文件
input_filename = "数据整理.xlsx"
output_filename = "数据整理.xlsx"  # 同一文件，直接覆盖

# 打开工作簿
wb = openpyxl.load_workbook(input_filename)
ws = wb.active

# 处理B2到B101的数据
for row in range(2, 102):  # 2到101行
    # 读取B列单元格值
    cell_value = ws[f'B{row}'].value
    
    # 处理不同数据类型
    if cell_value is None:
        # 空值处理
        converted_value = 0.0
    elif isinstance(cell_value, (int, float)):
        # 已经是数值类型
        converted_value = float(cell_value)
    elif isinstance(cell_value, str):
        # 处理科学计数法字符串
        try:
            # 尝试直接转换
            converted_value = float(cell_value)
        except ValueError:
            # 处理带"e"的科学计数法
            if 'e' in cell_value.lower():
                try:
                    base, exponent = cell_value.lower().split('e')
                    converted_value = float(base) * (10 ** float(exponent))
                except:
                    converted_value = 0.0  # 转换失败处理
            else:
                converted_value = 0.0  # 非科学计数法字符串
    else:
        converted_value = 0.0  # 其他类型处理
    
    # 将转换后的值写入C列
    ws[f'C{row}'] = converted_value

# 设置C列格式为数字格式（保留6位小数）
for row in range(2, 102):
    ws[f'C{row}'].number_format = '0.000000'

# 添加标题
ws['C1'] = "标准形式"

# 保存文件
wb.save(output_filename)
print(f"数据转换完成！已将B2:B101的科学计数法转换为标准形式并写入C2:C101")
'''

import openpyxl
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

# 加载现有工作簿
wb = load_workbook('Eta2.xlsx')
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
wb.save('Eta2_with_conversion.xlsx')
print("科学计数法转换完成，结果保存在Eta2_with_conversion.xlsx的D2:E101区域")
