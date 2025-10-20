import numpy as np

# 假设有4个个体，适应度分别为
population = ['A', 'B', 'C', 'D']
fitnesses = [20, 20, 20, 40]  # 总适应度 = 100
total_fitness = sum(fitnesses)

probs = [f/total_fitness for f in fitnesses]  # [0.1, 0.2, 0.3, 0.4]
print(f"个体选择概率: {probs}")

for i in range(10):
 # 按概率选择4个个体（可能重复）
 selected_indices = np.random.choice(4, size=4, p=probs, replace=True)
 #print(f"选中的索引: {selected_indices}")  # 可能结果: [3, 1, 3, 2] （个体D被选2次，因为概率最高）
 selected = [population[i] for i in selected_indices]  # ['D', 'B', 'D', 'C']
 print(f"第{i}次输出，最终选中的个体: {selected}")