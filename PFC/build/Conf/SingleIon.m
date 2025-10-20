% 参数设置
%a=10.79; b=0.176; c=27.5; d=4.48; g=1.1; h=100;
%a=13.40; b=0.315; c=29.0; d=4.48; g=0.6; h=100;
%a=16.85; b=0.150; c=15.0; d=4.48; g=0.8; h=100;
a=30.80; b=0.078; c=120; d=3.80; g=1.0; h=500;
% 生成采样点（包含 x=h 的精确位置）
x1 = linspace(0, a+g, 500);         % 积分有效区密集采样
x2 = linspace(a+g, h, 100);         % x > a+g 时积分为0的区域
x3 = linspace(h, 1.5*h, 50);        % x > h 的幂律衰减区
x = [x1, x2(2:end), x3(2:end)];     % 合并采样点，确保包含 h

% 初始化结果数组
f = zeros(size(x));

% 计算积分部分 (x ≤ h)
for i = 1:length(x1)
    xi = x1(i);
    k_lower = max(a - g, xi);       % 积分下限受 Z(k-x) 约束
    k_upper = a + g;
    if k_lower < k_upper
        integrand = @(k) (b*c*xi) ./ ((k.^2 - xi.^2).^2 + (c^2*xi.^2)) .* ...
                        exp(-(k - a).^2/(2*g^2));
        f(i) = integral(integrand, k_lower, k_upper, 'AbsTol', 1e-6);
    end
end

% 处理 x ∈ (a+g, h] 的零点区
f(length(x1)+1:length(x1)+length(x2)-1) = 0;

% 计算幂律衰减部分 (x > h)
[~, h_idx] = min(abs(x - h));       % 精确匹配 h 的位置
t = f(h_idx) / (h^-d);              % 通过索引获取对应 f 值
f(length(x1)+length(x2):end) = t * x3(2:end).^(-d);

% 绘图
figure;
semilogy(x, f, 'LineWidth', 1.5);
xlabel('x');
ylabel('f(x)');
title('f(x) for x > 0');
grid on;

