% 读取Excel文件
filename = 'SP.xlsx'; % 请替换为实际文件名
sheet = 1; % 工作表索引或名称

% 读取共同横坐标 (Y2:Y66)
x = xlsread(filename, sheet, 'Z2:Z66');

% 读取各列数据
% data_labels = {'\widetilde{A}^1 B_1', '\widetilde{B}^1 A_1', 'Ryd A+B', 'Ryd C+D', 'Diffuse bands','激发部分总宏观截面'};
% data_columns = {'Z', 'AA', 'AB', 'AC', 'AD', 'AJ'}; % 6列数据
% data_labels = {'^1b_1', '^3a_1', '^1b_2', '^2a_1', '氧原子的k壳层','电离部分总宏观截面'};
% data_columns = {'AE', 'AF', 'AG', 'AH', 'AI', 'AK'}; % 6列数据
data_labels = {'拟合计算结果'};
data_columns = {'Y'}; % 6列数据

colors = lines(length(data_columns)); % 生成不同颜色

% 创建图形
figure('Position', [100, 100, 800, 600]);
hold on; % 保持当前图形，允许多条线

% 循环读取并绘制每条线
for i = 1:length(data_columns)
    % 构建列范围字符串 (如 'Z2:Z66')
    col_range = sprintf('%s2:%s66', data_columns{i}, data_columns{i});
    
    % 读取数据
    y_data = xlsread(filename, sheet, col_range);
    
    % 绘制线图
    plot(x, y_data, ...
        'LineWidth', 2, ...
        'Color', colors(i,:), ...
        'DisplayName', data_labels{min(i, length(data_labels))}); % 使用前5个标签
end

% 添加图例
legend('show', 'Location', 'best');
title('液态水对电子的阻止本领');
xlabel('log_{10}E, E为入射能量(eV)');
ylabel('log_{10}{SP}，SP为阻止本领(MeV/cm)');
grid on;

% 美化图形
set(gca, 'FontSize', 12, 'FontWeight', 'bold');
box on;

% 可选：保存图形
saveas(gcf, 'multi_data_plot.png');