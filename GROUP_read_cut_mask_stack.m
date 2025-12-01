%% 批量读取、裁剪、阈值分割、背景平均/扣除并保存到各自子文件夹
% 仅将“读取单个文件夹”的方式改成了“遍历根目录下全部子文件夹”；
% 其余计算（阈值分割、形态学后处理、背景求平均、扣背景、保存）保持与原脚本一致。

clear; clc;

% ===== 根目录：里面包含 ~120 个子文件夹，每个子文件夹内有 92 个通道的 tif =====
root_path = '/Volumes/Public/Zhan Zhihao/20251018 Algae';

% ===== 固定参数（与你原脚本一致） =====
num_channels = 92;                                     % 通道数（固定 92）
wavenumbers  = linspace(1314.45, 1614.45, num_channels); % 波数轴（固定）
row_range = 1:499;   % ROI: 行(Y)                                           %%%%Y
col_range = 1:499;   % ROI: 列(X)                                           %%%%X
ref_channel = 39;    % 分割参考通道（确保 1<=39<=92）
threshold   = 33000; % %%%%设置阈值 细胞33000、32870 全谱0

% ===== 枚举子文件夹 =====
D = dir(root_path);
subdirs = D([D.isdir]);                      % 仅目录
subdirs = subdirs(~ismember({subdirs.name},{'.','..'}));  % 去掉 . 和 ..
fprintf('在根目录下发现 %d 个子文件夹。\n', numel(subdirs));

% ===== 逐个子文件夹处理 =====
for si = 1:numel(subdirs)
    folder_name = subdirs(si).name;
    folder_path = fullfile(root_path, folder_name);

    % 判定是否像你的数据结构（至少包含 0.tif）
    if ~isfile(fullfile(folder_path, '0.tif'))
        fprintf('[跳过] %s（未检测到 0.tif）\n', folder_name);
        continue;
    end

    fprintf('>>> 处理子文件夹：%s\n', folder_name);

    % ================== 以下基本保持你的原脚本不变 ==================
    % 取一张图确认尺寸
    sample_img = imread(fullfile(folder_path, '0.tif'));
    roi_img = sample_img(row_range, col_range);
    height = numel(row_range);
    width  = numel(col_range);
    stack = zeros(height, width, num_channels, 'like', sample_img);
    stack = double(stack);

    % 循环读取 + 裁剪（固定 92 个通道）
    for ch = 0:num_channels-1
        filename = fullfile(folder_path, sprintf('%d.tif', ch));
        if isfile(filename)
            img = imread(filename);
            roi_img = img(row_range, col_range);
            stack(:,:,ch+1) = roi_img;
        else
            warning('缺失文件: %s', filename);
        end
    end

    % 像素总数
    pixel_amount = width * height; %#ok<NASGU>

    %% 阈值分割及后处理
    % 选择参考通道图像（用于分割藻细胞区域）
    ref_img = double(stack(:, :, ref_channel));  % 转换为 double 类型以便计算
    % 初始化邻域平均图像
    [height2, width2] = size(ref_img);
    avg_img = zeros(height2, width2);
    % 补零边界处理，避免越界
    ref_padded = padarray(ref_img, [1, 1], 'replicate');
    % 计算每个像素与上下左右共 5 像素的平均值
    for i = 2:height2+1
        for j = 2:width2+1
            % 中心 + 上下左右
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
    % 手动设定阈值（可调）
    % threshold = 33000;  % 已在上方配置
    % 平均强度高于阈值认为是藻细胞区域
    cell_mask = avg_img > threshold;
    % 后处理 平滑形状、填充孔洞、去小噪声 
    se = strel('disk', 2);
    cell_mask_clean = imopen(cell_mask, se);
    cell_mask_clean = imfill(cell_mask_clean, 'holes');
    cell_mask_clean = bwareaopen(cell_mask_clean, 50);

    % （如不需要显示，可以注释掉可视化）
    % figure; imshow(cell_mask_clean, [],'InitialMagnification', 500);
    % title(sprintf('Refined Cell Mask | %s', folder_name));

    %% 算背景平均谱、扣除背景平均谱
    % 拉直成二维：[像素数 × 通道数]
    stack_reshaped = reshape(stack, [], num_channels);  % [H*W, 92]
    %把分割后的 mask 展平成列向量
    mask_flat = cell_mask_clean(:);  % [N_pixels × 1]
    % 提取背景
    bg_spectra = stack_reshaped(~mask_flat, :);  % ~mask_flat 表示 mask=0 的部分
    % 求背景平均谱
    background_spectrum = mean(bg_spectra, 1);  % [1 × num_channels]

    % 对 stack 的每个像素谱线扣去背景谱
    corrected_stack = zeros(size(stack));
    for c = 1:num_channels
        corrected_stack(:, :, c) = stack(:, :, c) - background_spectrum(c);    % 之后用 corrected_stack 表示细胞
    end

    %% 自动保存文件名（保存到各自子文件夹）
    save_name = sprintf('%s_cut_corrected_stack.mat', folder_name);
    save(fullfile(folder_path, save_name), 'stack', 'wavenumbers', 'cell_mask');
    fprintf('已保存: %s\n', fullfile(folder_path, save_name));
    % ================== 你的原流程到此结束（未更改） ==================

end

fprintf('✅ 全部子文件夹处理完成。\n');
