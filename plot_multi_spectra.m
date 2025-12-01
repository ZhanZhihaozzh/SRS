% 脚本名称：plot_multi_spectra_from_folders.m —— 多样品平均谱/保存谱线叠加展示脚本
% 功能概述：对一组指定的样品文件夹，优先从 *_mean_spectra_cell_bg_full.mat 中读取指定类型的平均谱线；若该 MAT 不存在，则回退为直接从原始多通道 TIFF 堆栈计算全像素平均谱。所有谱线共用同一波数轴，在一张图中按读取顺序叠加绘制，并使用由浅至深的颜色渐变，同时使用统一的线型和线宽，方便不同处理条件/样品之间的直观对比。
% 使用算法：对每个样品文件夹，先通过 fileparts 提取文件夹名，构造 mean_spectra MAT 文件名（folder_name_mean_spectra_cell_bg_full.mat）；若存在则根据 spectrum_source 字段名从 MAT 中取出对应谱线；若不存在则按 0.tif~(num_channels-1).tif 的命名读取所有通道图像，对每个通道在全图范围内做 mean 得到全像素平均谱。最后在统一的 wavenumbers 轴上使用渐变颜色（由浅到深）依次 plot。
% 输入数据：spectra_sources 为 N×2 的 cell 数组，第 1 列为样品文件夹的完整路径（可直接 Copy+Paste Finder 中的路径），第 2 列为该谱线在图例中的名称；num_channels 与 wavenumbers 定义通道数与对应波数轴；spectrum_source 指定从已保存 MAT 中读取哪一种谱线（例如 'cell_corrected_mean'、'background_spectrum'、'full_mean_spectrum' 或 'cell_mean_raw'）。
% 关键参数：num_channels 控制回退为原始 TIFF 计算平均谱时的通道数，wavenumbers 为全局共享的波数向量（长度应等于 num_channels），spectrum_source 指定优先读取的谱线字段名；spectra_sources 中每一行的 {folder_path, legend_name} 将被依次处理并在图中绘制。
% 输出内容：在命令行中报告每个文件夹的处理方式（使用已保存平均谱或回退为 TIFF 计算），在 MATLAB 图窗中生成一张叠加光谱图（横坐标为 Raman Shift(cm^{-1})，纵坐标为 Intensity (a.u.)），所有谱线使用由浅到深的颜色渐变，并带有对应图例；图像为 2:1 宽高比、带主/次刻度和网格，以便直接用于后续拷贝到 PPT 或论文草稿中。
% 适用场景：适合在一张图中对多个样品的代表性光谱进行比较（如不同 NaHCO3 浓度、不同时间点或不同处理条件），支持与前述 “*_mean_spectra_cell_bg_full.mat” 保存格式无缝衔接，也兼容尚未生成该 MAT 文件但已有原始 0.tif~(num_channels-1).tif 文件的旧数据。

clear; clc;

%% ===== 参数区：样品列表、谱线类型、通道与波数 =====

% 每行一个样品：{样品文件夹完整路径, 图例名称}
% 可以像引用一样 Copy+Paste，并按需注释/新增
spectra_sources = { ...
    '/Volumes/Public/Zhan Zhihao/20251113 Algae/03PA', '0mM cell'; ...
    '/Volumes/Public/Zhan Zhihao/20251113 Algae/14PA', '50mM cell'; ...
        '/Volumes/Public/Zhan Zhihao/20251113 Algae/23PA', '100mM cell'; ...
            '/Volumes/Public/Zhan Zhihao/20251113 Algae/31PA', '200mM cell'; ...
    % '/Volumes/.../xxPA', 'your label'; ...
};

% 指定从 *_mean_spectra_cell_bg_full.mat 中优先读取哪条谱线：
% 典型选项：
%   'cell_corrected_mean'  -> 细胞背景扣除平均谱
%   'background_spectrum'  -> 背景平均谱
%   'full_mean_spectrum'   -> 全安全像素平均谱
%   'cell_mean_raw'        -> 细胞原始平均谱（未扣背景）
spectrum_source = 'background_spectrum';

% 通道数与波数轴（需与实际数据一致）
num_channels = 92;
wavenumbers  = linspace(1314.45, 1614.45, num_channels);   % 横坐标 (cm^-1)

% 波数轴一致性检查
assert(numel(wavenumbers) == num_channels, ...
    'wavenumbers 长度 (%d) 与 num_channels (%d) 不一致。', numel(wavenumbers), num_channels);

%% ===== 预分配与基础信息 =====
num_specs = size(spectra_sources, 1);
assert(num_specs >= 1, 'spectra_sources 为空，请至少指定一条谱线。');

all_spectra   = zeros(num_specs, num_channels);
legend_labels = cell(num_specs, 1);

%% ===== 主循环：逐个样品读取/生成谱线 =====
for i = 1:num_specs
    folder_path = strtrim(spectra_sources{i,1});
    legend_name = spectra_sources{i,2};
    legend_labels{i} = legend_name;

    if ~isfolder(folder_path)
        warning('样品 %d：文件夹不存在，已跳过：%s', i, folder_path);
        all_spectra(i,:) = NaN;
        continue;
    end

    % 根据路径提取 folder_name，用于构造 MAT 文件名
    [~, folder_name] = fileparts(folder_path);
    mat_file = fullfile(folder_path, sprintf('%s_mean_spectra_cell_bg_full.mat', folder_name));

    if isfile(mat_file)
        % ===== 情况 1：存在 mean_spectra MAT，优先使用指定谱线 =====
        S = load(mat_file);
        if isfield(S, spectrum_source)
            spec = S.(spectrum_source);
            spec = spec(:).';   % 转为行向量
            if numel(spec) ~= num_channels
                warning(['样品 %s：字段 %s 长度为 %d，与 num_channels=%d 不符，' ...
                         '将尝试截断/补零以匹配。'], ...
                         folder_name, spectrum_source, numel(spec), num_channels);
                spec = reshape(spec, 1, []);           %#ok<NASGU>
                tmp = zeros(1, num_channels);
                n_copy = min(numel(spec), num_channels);
                tmp(1:n_copy) = spec(1:n_copy);
                spec = tmp;
            end
            all_spectra(i,:) = spec;
            fprintf('样品 %s：使用 MAT 中的谱线字段 "%s".\n', folder_name, spectrum_source);
        else
            warning('样品 %s：MAT 文件中缺少字段 "%s"，将回退为直接从 TIFF 计算平均谱。', ...
                folder_name, spectrum_source);
            
            % 回退：从 TIFF 计算全像素平均谱
            all_spectra(i,:) = local_compute_mean_from_tiff(folder_path, num_channels);
        end

    else
        % ===== 情况 2：不存在 mean_spectra MAT，直接从 TIFF 计算 =====
        fprintf('样品 %s：未找到 mean_spectra MAT，直接从 TIFF 计算平均谱。\n', folder_name);
        all_spectra(i,:) = local_compute_mean_from_tiff(folder_path, num_channels);
    end
end

%% ===== 去除完全失败的谱线（全 NaN 的不画）=====
valid_idx = ~all(isnan(all_spectra), 2);
if ~any(valid_idx)
    error('全部样品都未成功生成谱线，请检查路径/数据文件。');
end
all_spectra   = all_spectra(valid_idx, :);
legend_labels = legend_labels(valid_idx);
num_specs_valid = sum(valid_idx);

%% ===== 绘图：统一波数轴、由浅到深的颜色 =====
minW = floor(min(wavenumbers)/10)*10;
maxW = ceil(max(wavenumbers)/10)*10;

fig = figure('Color','w', 'Units','inches', 'Position',[2, 2, 8, 4]); % 2:1 图幅
hold on;

% ===== 深绿色 → 深红色渐变（高对比、适合多条谱线）=====
num_specs_valid = size(all_spectra,1);

% 深绿色 (0.00, 0.45, 0.00) → 深红色 (0.75, 0.00, 0.00)
color_start = [0.00, 0.45, 0.00];
color_end   = [0.75, 0.00, 0.00];

% 生成渐变矩阵 N×3，每行一个 RGB
color_map = zeros(num_specs_valid, 3);
for i = 1:3
    color_map(:, i) = linspace(color_start(i), color_end(i), num_specs_valid);
end

% 绘制所有谱线
for i = 1:num_specs_valid
    plot(wavenumbers, all_spectra(i,:), '-', ...
        'Color', color_map(i,:), ...
        'LineWidth', 1.2);       % 建议稍微粗一点以便色差更明显
end

xlim([minW maxW]);
xlabel('Raman Shift (cm^{-1})');
ylabel('Intensity (a.u.)');

legend(legend_labels, 'Interpreter','none', 'Location','best');
title('Overlay of Mean Spectra');

ax = gca;
set(ax, 'Box','on', 'FontName','Arial', 'Layer','top');
grid(ax, 'on');
ax.GridAlpha = 0.25;
ax.GridLineStyle = '-';
ax.XMinorTick = 'on';
ax.YMinorTick = 'on';
xticks(minW:50:maxW);
if isprop(ax,'XAxis') && isprop(ax.XAxis,'MinorTickValues')
    ax.XAxis.MinorTickValues = minW:10:maxW;
end
ax.Position(2) = 0.2;
ax.Position(4) = 0.7;

annotation('textbox', [0, 0.03, 1, 0.05], 'String', 'Overlay of selected spectra', ...
    'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
    'EdgeColor','none', 'FontName', ax.FontName, 'FontSize', ax.FontSize + 1);

fprintf('完成：共绘制 %d 条有效谱线。\n', num_specs_valid);

%% ===== 本地函数：从 TIFF 计算全像素平均谱 =====
function mean_spec = local_compute_mean_from_tiff(folder_path, num_channels)
    mean_spec = NaN(1, num_channels);
    for ch = 0:num_channels-1
        tif_name = fullfile(folder_path, sprintf('%d.tif', ch));
        if ~isfile(tif_name)
            warning('  通道 %d：缺失文件 %s，已用 NaN 填充。', ch, tif_name);
            continue;
        end
        img = imread(tif_name);
        img = double(img);
        mean_spec(ch+1) = mean(img(:));
    end
end
