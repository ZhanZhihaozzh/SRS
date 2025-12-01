%% 批量：从每个子文件夹的 MAT 读取 -> 背景(上/下)平均 -> SG 平滑 -> 回写各自 MAT
% 不重新裁剪/不读原始tif；不做背景扣除；逐子文件夹处理
clear; clc;
root_path = '/Volumes/Public/Zhan Zhihao/20251018 Algae';

% ===== 根目录（其下每个子文件夹都各自有 *_cut_corrected_stack.mat）===  % ← 改成你的根路径

% 可选：只处理第几个开始（续跑用）
start_idx = 1;             % 比如中断在第79个，就设 start_idx = 79;

% 可选：是否覆盖已存在的平滑结果
overwrite = false;         % false=已存在就跳过；true=强制重算并覆盖

% 可选：是否显示图（批处理建议关闭）
show_fig = false;

% ===== SG 参数 =====
sg_params2.win   = 11;     % 奇数：11/15/21...
sg_params2.poly  = 3;      % 2~4 常用
sg_params2.deriv = 0;      % 0=纯平滑

% ===== 列出子文件夹 =====
D = dir(root_path);
subdirs = D([D.isdir]);
subdirs = subdirs(~ismember({subdirs.name},{'.','..'}));  % 去掉.与..
nFolders = numel(subdirs);
fprintf('在根目录下发现 %d 个子文件夹。\n', nFolders);

% ===== 逐个子文件夹处理 =====
for si = start_idx:nFolders
    folder_name = subdirs(si).name;
    folder_path = fullfile(root_path, folder_name);

    % 目标 MAT 文件（与你之前的命名保持一致）
    mat_file = fullfile(folder_path, sprintf('%s_cut_corrected_stack.mat', folder_name));
    if ~isfile(mat_file)
        fprintf('[跳过] %s：未找到 MAT：%s\n', folder_name, mat_file);
        continue;
    end

    % 若已存在平滑结果且选择不覆盖，则跳过
    if ~overwrite
        info = whos('-file', mat_file);
        has_top    = any(strcmp({info.name}, 'smooth_bg_top_spectrum'));
        has_bottom = any(strcmp({info.name}, 'smooth_bg_bottom_spectrum'));
        if has_top && has_bottom
            fprintf('[跳过] %s：已存在 smooth_bg_top/bottom_spectrum（overwrite=false）\n', folder_name);
            continue;
        end
    end

    fprintf('>>> (%d/%d) 处理：%s\n', si, nFolders, folder_name);

    % === 读取数据包 ===
    S = load(mat_file);
    assert(isfield(S,'stack') && isfield(S,'wavenumbers'), 'MAT 中缺少 stack 或 wavenumbers：%s', mat_file);
    stack = double(S.stack);
    wavenumbers = S.wavenumbers;

    % 兼容 mask 字段名
    if isfield(S, 'cell_mask')
        mask = logical(S.cell_mask);
    elseif isfield(S, 'cell_mask_clean')
        mask = logical(S.cell_mask_clean);
    else
        error('MAT 中未找到 cell_mask / cell_mask_clean：%s', mat_file);
    end

    % === 基本维度 ===
    [num_rows, num_cols, num_channels] = size(stack); %#ok<NASGU>
    stack_reshaped = reshape(stack, [], num_channels);  % [像素 × 通道]
    mask_flat = mask(:);
    bg_idx = ~mask_flat;                                % 背景像素

    % === 上半/下半的行索引 ===
    mid_row = floor(num_rows/2);
    row_id = repelem((1:num_rows).', num_cols);         % 与 reshape 对齐的行号
    top_rows    = row_id <= mid_row;
    bottom_rows = row_id >  mid_row;

    bg_top_idx    = bg_idx & top_rows;                  % 背景 ∩ 上半
    bg_bottom_idx = bg_idx & bottom_rows;               % 背景 ∩ 下半

    n_bg_top    = nnz(bg_top_idx);
    n_bg_bottom = nnz(bg_bottom_idx);
    if n_bg_top==0 || n_bg_bottom==0
        warning('[%s] 上/下半某一侧背景像素为0，已跳过。', folder_name);
        continue;
    end

    % === 计算平均谱（不扣背景） ===
    bg_top_spectra    = stack_reshaped(bg_top_idx, :);
    bg_bottom_spectra = stack_reshaped(bg_bottom_idx, :);

    mean_bg_top_spectrum    = mean(bg_top_spectra,    1);
    mean_bg_bottom_spectrum = mean(bg_bottom_spectra, 1);

    % === SG 平滑（优先使用自写 sg_smooth.m，否则退回 sgolayfilt） ===
    sg_params2.dx = mean(diff(wavenumbers));           % 步长（自写函数用）
    use_custom_sg = exist('sg_smooth.m','file')==2;
    sg_params2.using_custom = use_custom_sg;

    if use_custom_sg
        smooth_bg_top_spectrum    = sg_smooth(mean_bg_top_spectrum,    sg_params2.win, sg_params2.poly, sg_params2.deriv, sg_params2.dx);
        smooth_bg_bottom_spectrum = sg_smooth(mean_bg_bottom_spectrum, sg_params2.win, sg_params2.poly, sg_params2.deriv, sg_params2.dx);
    else
        smooth_bg_top_spectrum    = sgolayfilt(mean_bg_top_spectrum,    sg_params2.poly, sg_params2.win);
        smooth_bg_bottom_spectrum = sgolayfilt(mean_bg_bottom_spectrum, sg_params2.poly, sg_params2.win);
    end

    % === 可视化（可选） ===
    if show_fig
        figure('Color','w');
        tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

        nexttile; hold on; grid on; box on;
        plot(wavenumbers, mean_bg_top_spectrum, '-', 'Color', [0.6 0.6 0.6], 'LineWidth',1.3);
        plot(wavenumbers, smooth_bg_top_spectrum, 'b', 'LineWidth',1.8);
        xlabel('Raman Shift (cm^{-1})'); ylabel('Intensity (a.u.)');
        title(sprintf('背景-上半 (n=%d)', n_bg_top));
        legend('Raw mean','SG smoothed','Location','best');

        nexttile; hold on; grid on; box on;
        plot(wavenumbers, mean_bg_bottom_spectrum, '-', 'Color', [0.6 0.6 0.6], 'LineWidth',1.3);
        plot(wavenumbers, smooth_bg_bottom_spectrum, 'r', 'LineWidth',1.8);
        xlabel('Raman Shift (cm^{-1})'); ylabel('Intensity (a.u.)');
        title(sprintf('背景-下半 (n=%d)', n_bg_bottom));
        legend('Raw mean','SG smoothed','Location','best');

        sgtitle(sprintf('Background mean spectra (top vs bottom) | %s', folder_name), 'Interpreter','none');
        drawnow;
    end

    % === 结果回写到同一个 MAT 文件（追加） ===
    created_at_top_bottom = datetime('now');
    save(mat_file, ...
        'smooth_bg_top_spectrum', 'smooth_bg_bottom_spectrum', ...
        'n_bg_top', 'n_bg_bottom', ...
        'sg_params2', 'created_at_top_bottom', ...
        '-append');

    fprintf('    ✓ 已追加保存到：%s\n', mat_file);
end

fprintf('✅ 全部完成。\n');
