% 多模态单边分析 (x>0区域)
param_sets = {
    [8.27,   0.012,  2.0],     % Case 1
    [10.55,  0.0243, 2.7],     % Case 2
    [12.65,  0.0255, 3.35],    % Case 3
    [14.4,   0.024,  3.4],     % Case 4
    [16.7,   0.0235, 3.6]      % Case 5
};

% 单边x范围配置
a_max = max(cellfun(@(x) x(1), param_sets));
x = linspace(0, 2.1*a_max, 3000);  % 单边扩展范围并加密采样
f_matrix = zeros(length(param_sets), length(x));
F_total = zeros(1, length(x));

figure('Position', [200, 200, 900, 500]);
hold on;

% 半波色系映射
colors = [
    0.12 0.56 0.89    % 深天蓝
    0.93 0.29 0.18    % 火焰红 
    0.49 0.72 0.27    % 苹果绿
    0.76 0.32 0.88    % 品紫色
    1.00 0.65 0.00    % 琥珀黄
];

% 单边波形生成
for k = 1:length(param_sets)
    a = param_sets{k}(1); b = param_sets{k}(2); c = param_sets{k}(3);
    
    % 半波计算模块
    denominator = (a^2 - x.^2).^2 + (c*x).^2;
    f = 2*b*c^3 * x.^3 ./ (denominator.^2 + eps);
    
    % 零点修正（消除微震荡）
    f(x==0) = 0;  % 强制设置零点
    
    f_matrix(k,:) = f;
    F_total = F_total + f;
    
    semilogx(x, f, 'Color', colors(k,:), 'LineWidth', 1.8,...  % 半对数坐标
        'DisplayName', sprintf('a=%.1f', a));
end

% 叠加特征提取
[~, peak_idx] = max(F_total); 
peak_x = x(peak_idx);

% 合成曲线绘制
semilogx(x, F_total, 'k-', 'LineWidth', 2.5,...
    'DisplayName', '合成场强 F=Σf_i');

% 双坐标轴标注
yyaxis right
semilogx(x, cumtrapz(x, abs(F_total)), '--', 'Color', [0.5 0.5 0.5],...
    'LineWidth', 1.2, 'DisplayName', '累计能量'); 
ylabel('能量积分 ∫|F(x)|dx', 'FontSize', 10);

% 峰值标注系统
text(peak_x, 0.95*max(F_total), sprintf('主峰@x=%.1fλ', peak_x),...
    'HorizontalAlignment', 'center', 'BackgroundColor', 'w');

% 专业格式设定
set(gca, 'FontSize', 10, 'XScale', 'log',...
    'XMinorGrid', 'off', 'YTickLabelRotation', 45);
xlim([0.1, 2.1*a_max]);
grid on;

legend('Position', [0.78, 0.65, 0.2, 0.25],...
    'Box', 'off', 'FontSize', 8);
