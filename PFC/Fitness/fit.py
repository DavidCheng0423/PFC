import numpy as np

def fitness(x, k=1000):
    """
    计算个体 x 的适应度。
    :param x: 个体（决策变量）
    :param k: 罚函数系数，默认1000，控制“尽快消亡”的严格度
    :return: 适应度值
    """
    # 计算 f(x) 和 g(x)，这里假设已有定义
    f1 = f1(x)  # 假设 f1 是已知函数
    f2 = f2(x)  # 假设 f2 是已知函数
    err1 = err1(x)  # 假设 err1 是已知函数
    err2 = err2(x)  # 假设 err2 是已知函数
    
    # 检查约束
    if abs(f1 - 1) < 0.05 and abs(f2 - 1) < 0.05 and abs(err1) < 0.05 and abs(err2) < 0.05:
        return 1.0  # 满足约束，高适应度
    else:
        # 计算约束违反程度
        violation = max(0, abs(f1 - 1) - 0.05) + max(0, abs(f2 - 1) - 0.05) + max(0, abs(err1) - 0.05) + max(0, abs(err2) - 0.05)
        return np.exp(-k * violation)  # 违反约束，适应度接近0

# 示例生存选择（轮盘赌）
def roulette_wheel_selection(population, fitness_func):
    """
    轮盘赌选择，基于适应度选择幸存个体。
    :param population: 种群列表
    :param fitness_func: 适应度函数
    :return: 选中的个体列表
    """
    fitnesses = [fitness_func(ind) for ind in population]
    total_fitness = sum(fitnesses)
    if total_fitness == 0:  # 所有适应度为0时处理
        # 策略：随机选择部分个体或重新生成
        selected = np.random.choice(population, size=len(population)//2, replace=False)  # 示例：随机减半
    else:
        probs = [f / total_fitness for f in fitnesses]
        selected_indices = np.random.choice(len(population), size=len(population), p=probs, replace=True)
        selected = [population[i] for i in selected_indices]
    return selected

# 假设的 f(x) 和 g(x) 函数定义（需根据实际问题实现）
def f1(x):
    # 示例函数，实际替换为具体问题
    return np.sin(x) + 1  # 示例

def f2(x):
    # 示例函数，实际替换为具体问题
    return np.cos(x)  # 示例

def err1(x):
    # 示例函数，实际替换为具体问题
    return np.sin(x) + 1  # 示例

def err2(x):
    # 示例函数，实际替换为具体问题
    return np.cos(x)  # 示例

# 主算法循环中调用
population = [...]  # 初始种群
selected_population = roulette_wheel_selection(population, fitness)

