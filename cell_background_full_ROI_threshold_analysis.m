% 脚本名称：cell_background_full_ROI_threshold_analysis.m —— 基于阈值分割的 SRS 多通道堆栈 ROI/全图细胞、背景与全像素平均谱计算、可视化与结果保存脚本
% 功能概述：从给定文件夹中批量读取多通道 SRS TIFF 图像并裁剪 ROI，通过参考通道的局部邻域平均+阈值分割得到藻细胞掩膜，经过形态学后处理与边界收缩后分别计算细胞平均谱、背景平均谱与全像素平均谱，绘制统一风格的光谱图，并将三种谱线及 ROI 掩膜信息保存到原路径；可选批量模式下，可在一个根目录中对从 xxPA 到 yyPA 的多个样品按同一标准自动处理，并且只保存谱线和掩膜而不生成图像
% 使用算法：多通道图像堆栈重建（将 N 张 2D 图像裁剪后组合为 H×W×Nch）+ 参考通道 5 像素邻域平均强度估计（中心+上下左右）+ 全局阈值分割得到粗 cell_mask + 形态学开运算/填洞/去小连通域得到 cell_mask_clean + 形态学腐蚀与膨胀构建细胞/背景“安全区域”（远离边界约 2 像素）+ 三维堆栈展平为 Npix×Nch 并在对应掩膜下做多像素平均谱计算 + 统一 2:1 图幅与细黑线绘制三类平均谱（单样本模式）
% 输入数据：单样本模式下，folder_path 指定目录下按 0.tif~(num_channels-1).tif 命名的多通道 SRS 图像序列（同一视野、同一尺寸）；批量模式下，batch_root_path 为根目录，按编号自动生成子文件夹名（如 10PA~50PA）；裁剪范围 row_range/col_range 指定 ROI，wavenumbers 为对应波数轴向量，threshold 为参考通道阈值，ref_channel 为用于分割的通道索引（1-based）
% 关键参数：num_channels 控制读取通道数，row_range/col_range 定义 ROI 空间范围，threshold 控制细胞和背景的强度分界，ref_channel 指定用于分割的通道，形态学结构元半径（disk(2)）决定边界后退约 2 像素的安全带宽度，inner_cell_mask/safe_bg_mask 用于实际平均谱计算和绘图；批量模式通过 use_batch、batch_root_path、batch_start、batch_end 等控制
% 输出内容：命令行报告 ROI 尺寸和细胞/背景像素数量；单样本模式下显示阈值分割后的二值掩膜图（背景黑、细胞白），生成三幅 2:1 宽高比且采用细黑线的平均光谱图（顺序为：细胞背景扣除平均谱、背景平均谱、全像素平均谱），并在原路径保存三种平均谱（MAT：*_mean_spectra_cell_bg_full.mat，保存顺序为 cell→background→full）、ROI 掩膜信息（*_ROI_mask_info.mat，包括原始和安全掩膜及行列范围）、以及对应的三张 PNG 光谱图（文件名按 cell、background、full 顺序）；批量模式下不生成图像与 PNG，仅为每个样品保存谱线与掩膜 MAT
% 适用场景：适用于尚未生成 cell_mask 的微藻或其他生物样品 SRS 成像数据的快速阈值分割与光谱分析，特别是在指定 ROI/全视野内需要比较细胞与背景 Raman 响应、构建背景扣除后的代表性细胞谱，并将结果标准化保存以供后续建模和绘图调用；批量模式适合对同一实验批次多个样品（如 10PA~50PA）进行统一参数的自动处理

clear; clc;

%% ===== 参数区：单样本模式 & 批量模式开关 =====

% —— 单样本模式：直接指定一个文件夹路径（保持你原来的用法）——
folder_path  = '/Volumes/Public/Zhan Zhihao/20251112 Algae/42PA';   % ← 单个样本路径

% —— 批量模式（可选）：在一个根目录中，从 xxPA 到 yyPA 统一处理 —— 
use_batch        = true;                      % ← 想批量处理时改为 true
batch_root_path  = '/Volumes/Public/Zhan Zhihao/20251104 Algae';  % 根目录（不含 PA 子文件夹）
batch_prefix     = '';                         % 子文件夹名前缀（如 'S'，一般留空）
batch_suffix     = 'PA';                       % 子文件夹名后缀（如 'PA'）
batch_start      = 01;                         % 起始编号（如 10 -> '10PA'）
batch_end        = 40;                         % 结束编号（如 50 -> '50PA'）
batch_step       = 1;                          % 步长

% 批量模式下是否生成图像：
%   false：只保存谱线和掩膜 MAT（你要求的批量模式默认行为）
%   true ：批量模式也画图（一般不需要）
make_plots_in_batch = false;

%% ===== 通道数、波数轴、ROI 与阈值等统一参数 =====
num_channels = 92;                                                      % 通道数
wavenumbers  = linspace(1314.45, 1614.45, num_channels);                % 波数轴 (cm^-1)

% ===== ROI（可选）=====
% 注释掉整个块，或设 use_roi=false，即默认全图分析
use_roi   = true;           % ← 不需要 ROI 时可注释/改为 false
row_range = 1:500;          % ROI: 行(Y)
col_range = 1:500;          % ROI: 列(X)

% 手动设定阈值（可调）
threshold    = 33100;       % 阈值：细胞 33000/32870，若仅想要全谱可单独使用全谱脚本
ref_channel  = 39;          % 用于分割的参考通道（1-based，对应 39 通道）

%% ===== 生成待处理文件夹列表 =====
if use_batch
    % 生成编号序列（例如 8,9,10）
    nums = batch_start:batch_step:batch_end;

    % 防止起点/终点/步长设置错误导致空序列
    if isempty(nums)
        error(['批量范围无效：batch_start = %g, batch_end = %g, batch_step = %g 产生了空序列。\n' ...
               '请检查：如果步长为正，batch_start 应 ≤ batch_end；如果步长为负，batch_start 应 ≥ batch_end。'], ...
               batch_start, batch_end, batch_step);
    end

    % 补零：两位数编号 → 05PA, 08PA, 10PA ...
    batch_num_width = 2;                              % 固定两位：01–99
    fmt = sprintf('%%0%dd%%s', batch_num_width);      % 生成类似 '%02d%s' 的格式串

    folder_list = cell(numel(nums),1);
    for i = 1:numel(nums)
        k = nums(i);
        sub_id = sprintf(fmt, k, batch_suffix);       % 例如 '05PA', '10PA'
        folder_list{i} = fullfile(batch_root_path, [batch_prefix, sub_id]);
    end

    make_plots = make_plots_in_batch;
    fprintf('批量模式启用：共 %d 个样本，将按统一参数处理。\n', numel(folder_list));
else
    folder_list = {folder_path};
    make_plots = true;   % 单样本：默认画图
    fprintf('单样本模式：处理文件夹 %s\n', folder_path);
end
%% ===== 主循环：对列表中的每个 folder_path 逐一处理 =====
for idx_folder = 1:numel(folder_list)
    folder_path = folder_list{idx_folder};
    fprintf('\n===== 处理第 %d/%d 个样本：%s =====\n', idx_folder, numel(folder_list), folder_path);

    %% ===== 读取与裁剪多通道堆栈 =====
    if ~isfolder(folder_path)
        warning('文件夹不存在，跳过：%s', folder_path);
        continue;
    end

    % 取一张图确认尺寸
    sample_img_path = fullfile(folder_path, '0.tif');
    if ~isfile(sample_img_path)
        warning('在文件夹中未找到 0.tif，跳过：%s', folder_path);
        continue;
    end

    sample_img = imread(sample_img_path);
    [H0, W0] = size(sample_img);

    if ~(exist('use_roi','var') && use_roi)
        row_range = 1:H0;
        col_range = 1:W0;
    end

    % 边界保护
    row_range = max(1, min(H0, row_range));
    col_range = max(1, min(W0, col_range));

    roi_img   = sample_img(row_range, col_range);
    height    = numel(row_range);
    width     = numel(col_range);

    stack = zeros(height, width, num_channels, 'like', sample_img);
    stack = double(stack);

    for ch = 0:num_channels-1
        filename = fullfile(folder_path, sprintf('%d.tif', ch));
        if isfile(filename)
            img = imread(filename);
            roi_img = img(row_range, col_range);
            stack(:,:,ch+1) = double(roi_img);
        else
            warning('缺失文件: %s', filename);
        end
    end

    fprintf('已载入堆栈：%s\nROI 大小: %d x %d, 通道数: %d\n', ...
        folder_path, height, width, num_channels);

    %% ===== 阈值分割及后处理（得到 cell_mask_clean）=====
    if ref_channel < 1 || ref_channel > num_channels
        error('ref_channel (%d) 必须在 [1, %d] 范围内', ref_channel, num_channels);
    end

    ref_img = stack(:, :, ref_channel);  % double 类型

    % 计算 5 像素邻域平均（中心 + 上下左右）
    [H, W] = size(ref_img);
    avg_img = zeros(H, W);
    ref_padded = padarray(ref_img, [1, 1], 'replicate');

    for i = 2:H+1
        for j = 2:W+1
            neighborhood = [ ...
                ref_padded(i, j), ...
                ref_padded(i-1, j), ...
                ref_padded(i+1, j), ...
                ref_padded(i, j-1), ...
                ref_padded(i, j+1) ...
            ];
            avg_img(i-1, j-1) = mean(neighborhood);
        end
    end

    % 阈值分割：平均强度高于阈值认为是细胞区域
    cell_mask = avg_img > threshold;

    % 形态学后处理：平滑形状、填充孔洞、去小噪声
    se = strel('disk', 2);
    cell_mask_clean = imopen(cell_mask, se);
    cell_mask_clean = imfill(cell_mask_clean, 'holes');
    cell_mask_clean = bwareaopen(cell_mask_clean, 50);

    % （单样本模式才显示阈值分割结果）
    if make_plots
        figure; 
        imshow(cell_mask_clean, [], 'InitialMagnification', 500);
        colormap(gca, gray);
        title(sprintf('Refined Cell Mask (threshold = %.0f, ref channel = %d)', threshold, ref_channel));
    end

    %% ===== 边界安全带：细胞/背景边界后退 ~2 像素 =====
    se_border = strel('disk', 2);

    % 细胞内部掩膜（向内腐蚀，去掉边界 2 像素）
    inner_cell_mask = imerode(cell_mask_clean, se_border);

    % 背景安全掩膜：在细胞膨胀 2 像素之外的背景区域
    dilated_cells = imdilate(cell_mask_clean, se_border);
    safe_bg_mask  = ~dilated_cells;

    % 安全区域统计
    n_cell_safe = nnz(inner_cell_mask);
    n_bg_safe   = nnz(safe_bg_mask);
    assert(n_cell_safe > 0, '边界收缩后无安全细胞像素，请尝试降低阈值或调整 ROI。');
    assert(n_bg_safe   > 0, '边界收缩后无安全背景像素，请尝试调整阈值或 ROI。');

    % 用于全像素平均谱的安全掩膜（细胞安全区 ∪ 背景安全区）
    full_safe_mask = inner_cell_mask | safe_bg_mask;
    n_full_safe    = nnz(full_safe_mask);

    fprintf('安全像素统计 -> 细胞: %d, 背景: %d, 总计(并集): %d\n', ...
        n_cell_safe, n_bg_safe, n_full_safe);

    %% ===== 展平并计算三类平均谱（基于安全掩膜）=====
    stack_reshaped = reshape(stack, [], num_channels);           % [H*W × N_ch]
    cell_mask_flat = inner_cell_mask(:);                         % 安全细胞
    bg_mask_flat   = safe_bg_mask(:);                            % 安全背景
    full_mask_flat = full_safe_mask(:);                          % 安全全像素

    % 全像素平均谱（安全区域）
    full_safe_spectra    = stack_reshaped(full_mask_flat, :);
    full_mean_spectrum   = mean(full_safe_spectra, 1);           % [1 × N_ch]

    % 背景平均谱（安全背景区域）
    bg_spectra           = stack_reshaped(bg_mask_flat, :);      % [N_bg_safe × N_ch]
    background_spectrum  = mean(bg_spectra, 1);                  % [1 × N_ch]

    % 细胞平均谱（安全细胞区域，原始）与背景扣除后平均谱
    cell_spectra_safe    = stack_reshaped(cell_mask_flat, :);    % [N_cell_safe × N_ch]
    cell_mean_raw        = mean(cell_spectra_safe, 1);           % [1 × N_ch]
    cell_corrected_safe  = cell_spectra_safe - background_spectrum;      % [N_cell_safe × N_ch]
    cell_corrected_mean  = mean(cell_corrected_safe, 1);         % [1 × N_ch]

    %% ===== 通用绘图参数 =====
    minW = floor(min(wavenumbers)/10)*10;
    maxW = ceil(max(wavenumbers)/10)*10;

    %% ===== 图像绘制（仅在 make_plots=true 时执行）=====
    if make_plots
        % 图 1：细胞背景扣除平均谱（安全区域）
        fig1 = figure('Color','w', 'Units','inches', 'Position',[2, 2, 8, 4]); % 2:1 aspect
        plot(wavenumbers, cell_corrected_mean, 'k-', 'LineWidth', 0.1);       % thin black line
        xlim([minW maxW]);
        xlabel('Raman Shift (cm^{-1})');
        ylabel('Intensity (Background-subtracted)');
        title(sprintf('Mean Spectrum of Microalgae Cells (Background Subtracted) (n=%d)', n_cell_safe));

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

        annotation('textbox', [0, 0.03, 1, 0.05], 'String', 'Cell mean spectrum (background-subtracted, safe inner region)', ...
            'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
            'EdgeColor','none', 'FontName', ax.FontName, 'FontSize', ax.FontSize + 1);

        % 图 2：背景平均谱（安全背景区域）
        fig2 = figure('Color','w', 'Units','inches', 'Position',[2, 2, 8, 4]); % 2:1 aspect
        plot(wavenumbers, background_spectrum, 'k-', 'LineWidth', 0.1);
        xlim([minW maxW]);
        xlabel('Raman Shift (cm^{-1})');
        ylabel('Intensity');
        title(sprintf('Mean Spectrum of Background (safe region, n=%d)', n_bg_safe));

        ax2 = gca;
        set(ax2, 'Box','on', 'FontName','Arial', 'Layer','top');
        grid(ax2, 'on');
        ax2.GridAlpha = 0.25;
        ax2.GridLineStyle = '-';
        ax2.XMinorTick = 'on';
        ax2.YMinorTick = 'on';
        xticks(ax2, minW:50:maxW);
        if isprop(ax2,'XAxis') && isprop(ax2.XAxis,'MinorTickValues')
            ax2.XAxis.MinorTickValues = minW:10:maxW;
        end
        ax2.Position(2) = 0.2;
        ax2.Position(4) = 0.7;

        annotation('textbox', [0, 0.03, 1, 0.05], 'String', 'Background mean spectrum (safe region)', ...
            'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
            'EdgeColor','none', 'FontName', ax2.FontName, 'FontSize', ax2.FontSize + 1);

        % 图 3：全像素平均谱（安全区域，细胞+背景联合）
        fig3 = figure('Color','w', 'Units','inches', 'Position',[2, 2, 8, 4]); % 2:1 aspect
        plot(wavenumbers, full_mean_spectrum, 'k-', 'LineWidth', 0.1);
        xlim([minW maxW]);
        xlabel('Raman Shift (cm^{-1})');
        ylabel('Intensity');
        title(sprintf('Mean Spectrum of All Safe Pixels in ROI (N=%d)', n_full_safe));

        ax3 = gca;
        set(ax3, 'Box','on', 'FontName','Arial', 'Layer','top');
        grid(ax3, 'on');
        ax3.GridAlpha = 0.25;
        ax3.GridLineStyle = '-';
        ax3.XMinorTick = 'on';
        ax3.YMinorTick = 'on';
        xticks(ax3, minW:50:maxW);
        if isprop(ax3,'XAxis') && isprop(ax3.XAxis,'MinorTickValues')
            ax3.XAxis.MinorTickValues = minW:10:maxW;
        end
        ax3.Position(2) = 0.2;
        ax3.Position(4) = 0.7;

        annotation('textbox', [0, 0.03, 1, 0.05], 'String', 'Full mean spectrum (safe ROI region)', ...
            'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
            'EdgeColor','none', 'FontName', ax3.FontName, 'FontSize', ax3.FontSize + 1);
    end

    %% ===== 自动生成保存名基础 =====
    [~, folder_name] = fileparts(folder_path);

    %% ===== 保存三种谱线（cell, background, full）=====
    spectra_file = fullfile(folder_path, sprintf('%s_mean_spectra_cell_bg_full.mat', folder_name));
    created_at_spectra = datetime('now');

    % 保存顺序：cell（背景扣除）、background、full
    save(spectra_file, ...
        'wavenumbers', ...
        'cell_corrected_mean', ...
        'background_spectrum', ...
        'full_mean_spectrum', ...
        'cell_mean_raw', ...
        'n_cell_safe', 'n_bg_safe', 'n_full_safe', ...
        'row_range', 'col_range', ...
        'threshold', 'ref_channel', ...
        'created_at_spectra');

    %% ===== 保存 ROI 掩膜信息（单独 MAT）=====
    roi_bg_mask      = ~cell_mask_clean;
    roi_bg_mask_safe = safe_bg_mask;

    mask_info = struct();
    mask_info.cell_mask_raw     = cell_mask;
    mask_info.cell_mask_clean   = cell_mask_clean;
    mask_info.inner_cell_mask   = inner_cell_mask;
    mask_info.bg_mask_roi       = roi_bg_mask;
    mask_info.bg_mask_safe      = roi_bg_mask_safe;
    mask_info.row_range         = row_range;
    mask_info.col_range         = col_range;
    mask_info.size_roi          = [height, width];
    mask_info.threshold         = threshold;
    mask_info.ref_channel       = ref_channel;
    mask_info.created_at_mask   = datetime('now');

    mask_file = fullfile(folder_path, sprintf('%s_ROI_mask_info.mat', folder_name));
    save(mask_file, 'mask_info');

    %% ===== 保存三种谱图为 PNG（仅在 make_plots=true 时执行）=====
    if make_plots
        png_cell = fullfile(folder_path, sprintf('%s_mean_spectrum_cell_corrected.png', folder_name));
        png_bg   = fullfile(folder_path, sprintf('%s_mean_spectrum_background.png', folder_name));
        png_full = fullfile(folder_path, sprintf('%s_mean_spectrum_full.png', folder_name));

        saveas(fig1, png_cell);
        saveas(fig2, png_bg);
        saveas(fig3, png_full);
    end

    %% ===== 可选：保存裁剪后的堆栈与原始掩膜到 cut_corrected_stack.mat（兼容旧流程）=====
    cut_stack_file = fullfile(folder_path, sprintf('%s_cut_corrected_stack.mat', folder_name));
    wavenumbers_save = wavenumbers; %#ok<NASGU>
    cell_mask_save   = cell_mask_clean; %#ok<NASGU>
    save(cut_stack_file, 'stack', 'wavenumbers_save', 'cell_mask_save');

    fprintf('处理完成。\n安全细胞像素数: %d, 安全背景像素数: %d, 安全总像素数: %d, ROI: %d x %d\n', ...
        n_cell_safe, n_bg_safe, n_full_safe, height, width);
    fprintf('谱线已保存到: %s\n', spectra_file);
    fprintf('掩膜信息已保存到: %s\n', mask_file);
    fprintf('cut 堆栈已保存到: %s\n', cut_stack_file);
    if make_plots
        fprintf('PNG 图像已保存到文件夹: %s\n', folder_path);
    else
        fprintf('批量模式：未生成图像，仅保存谱线与掩膜。\n');
    end

end  % end of folder_list loop
