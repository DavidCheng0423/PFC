% 读取Excel文件
filename = 'Eta2.xlsx';

% 读取x轴坐标 (第2行, 第2列到第17列) - m=1-16
x_data1 = xlsread(filename, 1, 'B2:Q2');

% 读取y轴坐标 (第3行到第202列, 第1列) - n=1-200
y_data1 = xlsread(filename, 1, 'A3:A202');

% 读取z轴数据 (第3行到第202行, 第2列到第17列) - n=1-200, m=1-16
z_data1 = xlsread(filename, 1, 'B3:Q202');

% % 创建网格
% [X1, Y1] = meshgrid(x_data1, y_data1);
% 
% % 读取x轴坐标 (第2行, 第2列到第17列) - m=1-16
% x_data2 = xlsread(filename, 2, 'E2:T2');
% 
% % 读取y轴坐标 (第3行到第202列, 第1列) - n=1-200
% y_data2 = xlsread(filename, 2, 'A3:A102');
% 
% % 读取z轴数据 (第3行到第202行, 第2列到第17列) - n=1-200, m=1-16
% z_data2 = xlsread(filename, 2, 'E3:T102');

% 读取x轴坐标 (第2行, 第2列到第17列) - m=1-16
x_data2 = xlsread(filename, 3, 'B2:Q2');

% 读取y轴坐标 (第3行到第202列, 第1列) - n=1-200
y_data2 = xlsread(filename, 3, 'A3:A202');

% 读取z轴数据 (第3行到第202行, 第2列到第17列) - n=1-200, m=1-16
z_data2 = xlsread(filename, 3, 'B3:Q202');

% 创建网格
[X2, Y2] = meshgrid(x_data2, y_data2);

% 绘制三维曲面图
figure;
subplot(1, 2, 1); % 1行2列的第1个位置
surf(X2, Y2, z_data2);
shading interp; % 平滑着色
colormap jet;   % 使用jet颜色映射
colorbar;       % 显示颜色条

% 添加标签和标题
xlabel('动量转移(a.u.)');
ylabel('能量转移(eV)');
zlabel('能量损失函数Im(-1/epsilon)');
title('拟合数据');
grid on;

% 设置视角
view(3); % 默认三维视角
rotate3d on; % 启用旋转功能

subplot(1, 2, 2); % 1行2列的第1个位置
surf(X1, Y1, z_data1);
shading interp; % 平滑着色
colormap jet;   % 使用jet颜色映射
colorbar;       % 显示颜色条

% 添加标签和标题
xlabel('动量转移(a.u.)');
ylabel('能量转移(eV)');
zlabel('能量损失函数Im(-1/epsilon)');
title('Hayashi数据2015');
grid on;

% 设置视角
view(3); % 默认三维视角
rotate3d on; % 启用旋转功能



% 可选：保存图形
saveas(gcf, 'Eta2_3D_Plot.png');