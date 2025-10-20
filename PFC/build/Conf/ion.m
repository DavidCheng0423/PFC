% 定义参数组
params = [
    struct('a',10.79, 'b',0.176, 'c',27.5, 'd',4.48, 'g',1.1,  'h',100)
    struct('a',13.40, 'b',0.315, 'c',29.0, 'd',4.48, 'g',0.6,  'h',100) 
    struct('a',16.85, 'b',0.15,  'c',15.0, 'd',4.48, 'g',0.8,  'h',100)
    struct('a',30.80, 'b',0.078, 'c',120,  'd',3.80, 'g',1.0,  'h',500)
];

% 预处理设置
x_dense = unique([linspace(0,50,1000), linspace(50,600,500)]);
F_total = zeros(size(x_dense));
x_local_all = cell(4,1);    % 初始化分量采样存储
f_all = cell(4,1);          % 初始化分量值存储

% 进度条初始化
hWait = waitbar(0,'Processing functions...');

% 主计算循环
for n = 1:4
    % 参数解包
    p = params(n);
    a = p.a; b = p.b; c = p.c; d = p.d; g = p.g; h = p.h;
    
    % 智能区域采样
    peak_center = a;
    x1 = linspace(max(0, peak_center-3*g), peak_center+3*g, 300);
    x2 = linspace(peak_center+3*g, h, 100);
    x3 = linspace(h, 1.2*max([params.h]), 50);
    x_local = unique([x1, x2, x3]);
    x_local_all{n} = x_local;  % 存储当前分量采样
    
    % 初始化函数值
    f = zeros(size(x_local));
    
    % 并行积分计算
    parfor (i = 1:length(x1), 4)
        xi = x1(i);
        k_min = max(a-g, xi);
        k_max = a + g;
        
        if k_min < k_max
            integrand = @(k) (b*c*xi) ./ ((k.^2 - xi.^2).^2 + (c*xi).^2) .* ...
                            exp(-(k-a).^2/(2*g^2));
            f(i) = integral(integrand, k_min, k_max, 'RelTol',1e-3, 'AbsTol',1e-6);
        end
    end
    
    % 幂律衰减区处理
    [~, h_idx] = min(abs(x_local - h));
    t = f(h_idx) / (h^-d);
    f(x_local > h) = t * x_local(x_local > h).^(-d);
    f_all{n} = f;  % 存储当前分量值
    
    % 对齐到统一坐标
    F_total = F_total + interp1(x_local, f, x_dense, 'linear', 0);
    
    % 进度更新
    waitbar(n/4, hWait, sprintf('完成 %d/4...',n));
end

close(hWait);

% 可视化输出
figure('Position',[200,200,1200,600])
semilogy(x_dense, F_total, 'k', 'LineWidth', 2)
hold on
colors = lines(4);
for n = 1:4
    semilogy(x_dense, interp1(x_local_all{n}, f_all{n}, x_dense, 'linear',0), ...
             '--', 'Color',colors(n,:), 'LineWidth',1.2)
end
xlabel('x','FontSize',12)
ylabel('F(x)','FontSize',12)
legend({'总和 F(x)','f_1(x)','f_2(x)','f_3(x)','f_4(x)'},...
       'Location','southwest','FontSize',10)
grid on
set(gca,'XMinorGrid','off','YMinorGrid','on','YLim',[1e-6 1e-2])
xlim([5 35])
title('多分量函数叠加分析','FontSize',14)

% 添加平滑参考线
F_smooth = movmedian(log10(F_total),10);
F_smooth = 10.^F_smooth;
semilogy(x_dense, F_smooth, 'r:', 'LineWidth',1.2)
