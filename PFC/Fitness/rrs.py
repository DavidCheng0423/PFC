import numpy as np

def calculate_relative_residual_square_sum_numpy(line_exp, line_fit):
    # 读取Hayashi2015.txt文件的第二列数据
    # eta2 1,3 eps1 2,1 eps_2 3,2
    exp_data = np.loadtxt('Hayashi2015.txt', usecols=line_exp)
    
    # 读取Fit.txt文件的第二列数据
    fit_data = np.loadtxt('Fit0000.txt', usecols=line_fit)
    
    # 确保两个数据集长度相同
    min_length = min(len(exp_data), len(fit_data))
    exp_data = exp_data[:min_length]
    fit_data = fit_data[:min_length]
    
    # 避免除零错误
    mask = fit_data != 0
    exp_data = exp_data[mask]
    fit_data = fit_data[mask]
    
    # 计算相对残差平方和
    relative_residuals = (exp_data - fit_data) / fit_data
    N = np.sum(abs(relative_residuals))
    N = N/min_length
    
    print(f"相对残差平方和 N = {N:.6f}")
    print(f"使用的数据点数: {len(exp_data)}/{min_length}")
    
    return N

# 运行计算
print(f"Eta2")
N = calculate_relative_residual_square_sum_numpy(1,3)
print(f"Eps_1")
N = calculate_relative_residual_square_sum_numpy(2,1)
print(f"Eps_2")
N = calculate_relative_residual_square_sum_numpy(3,2)
