% 脚本名称：多通道 SRS TIFF 图像 ROI/全图平均谱计算与可视化脚本
% 功能概述：在给定文件夹中批量读取多通道 SRS TIFF 图像（同一视野不同波数），对指定 ROI（或全图）进行逐像素平均，得到一条代表该区域的平均拉曼谱线，并进行纵轴常数平移后作图展示
% 输入数据：folder_path 指定目录下的多张 .tif/.tiff 图像（数量由 num_channels 给定，假定同一视野、同一尺寸，不同通道），以及由 linspace(1252,1552,num_channels) 生成的波数轴向量 wavenumbers
% ROI 设置：通过 use_roi、row_range、col_range 指定是否启用 ROI 及其行列范围，启用时仅在 ROI 内像素上计算平均谱，不启用或变量不存在时自动退回为整幅图像全像素平均
% 关键参数：num_channels 控制读取的通道数，wavenumbers 定义光谱横坐标，use_indexed_names 决定优先按 0.tif~(num_channels-1).tif 方式读取还是按文件名排序，row_range/col_range 控制 ROI 空间范围，32768 为当前用于纵轴整体平移的常数偏置值
% 输出内容：在命令行输出当前读取目录及实际使用的图像数量，在 MATLAB 图窗中生成 2:1 宽高比的平均光谱图（横坐标为 Raman Shift(cm^{-1})，纵坐标为 Intensity - 32768，带主/次刻度、主网格线及底部文字说明“Full average spectrum”），用于快速检查该视野/ROI 的总体光谱形状和信噪情况
% 适用场景：用于 SRS 多通道成像数据的快速质检与探索性分析，特别适合在选择背景区域或细胞群体区域时，通过 ROI 平均谱快速比较不同样品、不同处理或不同区域的整体拉曼响应趋势

clear; clc;

%% ===== 参数区 =====
folder_path  = '/Volumes/Public/Zhan Zhihao/20251015 SRS Algae/03PA';  % ← 改成你的文件夹路径
num_channels = 92;                                                  % 通道数
wavenumbers  = linspace(1314.45, 1614.45, num_channels);            % 波数轴 (cm^-1)
use_indexed_names = true;                                             % 0.tif~91.tif 优先

% ===== ROI（可选）=====
% 注释掉整个块，或设 use_roi=false，即默认全图平均谱
use_roi   = true;             % ← 不需要 ROI 时可注释/改为 false
row_range = 192:375;            % ROI: 行(Y)
col_range = 302:485;            % ROI: 列(X)

%% ===== 收集文件列表 =====
files = {};
if use_indexed_names
    ok = true;
    for ch = 0:num_channels-1
        f = fullfile(folder_path, sprintf('%d.tif', ch));
        if ~isfile(f), ok = false; break; end
        files{end+1} = f; %#ok<SAGROW>
    end
    if ~ok, files = {}; end
end
if isempty(files)
    L = [dir(fullfile(folder_path, '*.tif')); dir(fullfile(folder_path, '*.tiff'))];
    assert(~isempty(L), '该目录下未找到 .tif/.tiff 文件');
    try
        if exist('natsortfiles','file')==2
            names = natsortfiles({L.name});
        else
            names = sort({L.name});
        end
    catch
        names = sort({L.name});
    end
    assert(numel(names) >= num_channels, '找到的图像不足 %d 张', num_channels);
    files = fullfile(folder_path, names(1:num_channels));
end

fprintf('读取目录：%s\n共计使用 %d 张图像。\n', folder_path, numel(files));

%% ===== 尺寸检查并确定 ROI（若未启用 ROI 则使用全图）=====
I1 = imread(files{1});
[H, W] = size(I1);
if ~(exist('use_roi','var') && use_roi)
    row_range = 1:H;
    col_range = 1:W;
end
% 边界保护
row_range = max(1, min(H, row_range));
col_range = max(1, min(W, col_range));

%% ===== 计算（ROI内）全像素平均谱（不去背景）=====
full_mean = zeros(1, num_channels);
for k = 1:num_channels
    Ik = double(imread(files{k}));
    roi = Ik(row_range, col_range);
    full_mean(k) = mean(roi(:));
end
full_mean_shifted = full_mean - 32768;  % 纵轴整体减去 32768

%% ===== 绘图（2:1 图幅 + 底部标题 + 主网格&次刻度）=====
fig = figure('Color','w', 'Units','inches', 'Position',[2, 2, 8, 4]); % 2:1
plot(wavenumbers, full_mean_shifted, 'k-', 'LineWidth', 0.1);   % 细黑线 0.1 pt
xlim([1252 1552]);
xlabel('Raman Shift (cm^{-1})');
ylabel('Intensity - 32768');

ax = gca;
set(ax, 'Box','on', 'FontName','Arial', 'Layer','top');

% —— 主网格 —— 
grid(ax, 'on');
ax.GridAlpha = 0.25;
ax.GridLineStyle = '-';

% —— 次刻度（小短线）——
ax.XMinorTick = 'on';
ax.YMinorTick = 'on';
xticks(1250:50:1550);  % 主刻度：每 50 cm^-1
if isprop(ax,'XAxis') && isprop(ax.XAxis,'MinorTickValues')
    ax.XAxis.MinorTickValues = 1250:10:1550;  % 次刻度：每 10 cm^-1
end

% 为底部标题留空间
ax.Position(2) = 0.2;
ax.Position(4) = 0.7;

% —— 底部标题 —— 
annotation('textbox', [0, 0.03, 1, 0.05], 'String', 'Full average spectrum', ...
    'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
    'EdgeColor','none', 'FontName', ax.FontName, 'FontSize', ax.FontSize + 1);