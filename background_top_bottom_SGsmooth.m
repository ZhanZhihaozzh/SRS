% 脚本名称：background_top_bottom_SGsmooth.m —— SRS 堆栈上/下半背景平均谱提取、SG 平滑处理与结果追加写回数据包的脚本
% 功能概述：从指定文件夹读取已裁剪和校正好的 SRS 三维堆栈 MAT 数据包，自动分离上半与下半背景区域像素，分别计算背景平均谱并进行 Savitzky–Golay 平滑，最终将平滑后的背景谱及相关参数写回原 MAT 文件中
% 使用算法：二维重塑 reshape 将 H×W×Nch 展平为 Npix×Nch + 背景掩膜筛选（bg_idx=~mask）+ 行号映射构建上下半区域（row_id 与 mid_row 划分）+ 多像素平均谱计算（mean）+ SG 平滑（优先调用自定义 sg_smooth.m，若不存在则使用 sgolayfilt）+ tiledlayout 图形展示
% 输入数据：指定路径下的 *cut_corrected_stack.mat 数据包，必须包含 stack（三维 SRS 堆栈）、wavenumbers（波数向量）、以及 cell_mask 或 cell_mask_clean（细胞掩膜，用于识别背景区域）
% 关键参数：SG 平滑窗口 sg_params2.win（奇数如 11/15/21）、多项式阶次 sg_params2.poly、导数阶次 sg_params2.deriv、波数步长 sg_params2.dx、背景区域根据 mask 反选并按 mid_row 分为 bg_top 与 bg_bottom
% 输出内容：可视化原始背景平均谱与 SG 平滑谱（上半与下半各一幅），命令行输出背景像素数量；并将 smooth_bg_top_spectrum、smooth_bg_bottom_spectrum、n_bg_top、n_bg_bottom、sg_params2 及时间戳 created_at_top_bottom 追加写入原 MAT 文件
% 适用场景：适用于 SRS 成像实验中上/下半视野背景差异的快速评估、背景噪声趋势分析、平滑背景参考谱构建，以及为后续背景校正、光谱分解或定量建模提供更稳定的背景基线参考

%% 从已保存的数据包读取 -> 背景(上半/下半)平均 -> SG平滑 -> 回写到同一MAT
% 不重新裁剪/不读原始tif；不做背景扣除
clear; clc;

% === 路径与数据包名 ===
folder_path = '/Volumes/Public/Zhan Zhihao/20250903 SRS+FL/Algae+NaHCO3';
[~, folder_name] = fileparts(folder_path);
mat_file = fullfile(folder_path, sprintf('%s_cut_corrected_stack.mat', folder_name));
assert(isfile(mat_file), '找不到 MAT 文件: %s', mat_file);

% === 读取数据包 ===
S = load(mat_file);
assert(isfield(S,'stack') && isfield(S,'wavenumbers'), 'MAT 中缺少 stack 或 wavenumbers');
stack = double(S.stack);
wavenumbers = S.wavenumbers;

% 兼容 mask 字段名
if isfield(S, 'cell_mask')
    mask = logical(S.cell_mask);
elseif isfield(S, 'cell_mask_clean')
    mask = logical(S.cell_mask_clean);
else
    error('MAT 中未找到 cell_mask / cell_mask_clean');
end

% === 基本维度 ===
[num_rows, num_cols, num_channels] = size(stack);
stack_reshaped = reshape(stack, [], num_channels);  % [像素 × 通道]
mask_flat = mask(:);
bg_idx = ~mask_flat;                                % 背景像素

% === 上半/下半的行索引 ===
mid_row = floor(num_rows/2);
row_id = repelem((1:num_rows).', num_cols);         % 每个像素对应的行号（reshape一致）
top_rows    = row_id <= mid_row;
bottom_rows = row_id >  mid_row;

bg_top_idx    = bg_idx & top_rows;                  % 背景 ∩ 上半
bg_bottom_idx = bg_idx & bottom_rows;               % 背景 ∩ 下半

n_bg_top    = nnz(bg_top_idx);
n_bg_bottom = nnz(bg_bottom_idx);
assert(n_bg_top>0 && n_bg_bottom>0, '上/下半某一侧背景像素数量为0，请检查mask或ROI');

% === 计算平均谱（不扣背景） ===
bg_top_spectra    = stack_reshaped(bg_top_idx, :);
bg_bottom_spectra = stack_reshaped(bg_bottom_idx, :);

mean_bg_top_spectrum    = mean(bg_top_spectra,    1);
mean_bg_bottom_spectrum = mean(bg_bottom_spectra, 1);

% === SG 平滑（优先使用自写 sg_smooth.m，否则退回 sgolayfilt） ===
sg_params2.win   = 11;                       % 奇数：11/15/21...
sg_params2.poly  = 3;                        % 2~4 常用
sg_params2.deriv = 0;                        % 0=纯平滑
sg_params2.dx    = mean(diff(wavenumbers));  % 步长
use_custom_sg    = exist('sg_smooth.m','file')==2;
sg_params2.using_custom = use_custom_sg;

if use_custom_sg
    smooth_bg_top_spectrum    = sg_smooth(mean_bg_top_spectrum,    sg_params2.win, sg_params2.poly, sg_params2.deriv, sg_params2.dx);
    smooth_bg_bottom_spectrum = sg_smooth(mean_bg_bottom_spectrum, sg_params2.win, sg_params2.poly, sg_params2.deriv, sg_params2.dx);
else
    smooth_bg_top_spectrum    = sgolayfilt(mean_bg_top_spectrum,    sg_params2.poly, sg_params2.win);
    smooth_bg_bottom_spectrum = sgolayfilt(mean_bg_bottom_spectrum, sg_params2.poly, sg_params2.win);
end

% === 可视化：上半/下半 背景平均谱 vs 平滑 ===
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

sg_title = sprintf('Background mean spectra (top vs bottom) | %s', folder_name);
sgtitle(sg_title, 'Interpreter','none');

% === 结果回写到同一个 MAT 文件 ===
created_at_top_bottom = datetime('now');
save(mat_file, ...
    'smooth_bg_top_spectrum', ...
    'smooth_bg_bottom_spectrum', ...
    'n_bg_top', 'n_bg_bottom', 'sg_params2', 'created_at_top_bottom', ...
    '-append');

fprintf('✅ 已将上/下半背景平均谱和平滑结果追加保存到: %s\n', mat_file);
