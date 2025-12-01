function batch_removeXPM_SRS_tiff()
% ========================================================================
% 批处理 SRS 多通道 TIFF 图像，统一减去常数偏移量（例如 73268）
%
% 适用数据格式：
%   - 一个文件夹内包含 N 张 *.tif 文件（如 92 个通道）
%   - 每张图都是同一视野不同 Raman 波数下的强度图
%   - 每张图大小相同，例如 500 x 500 像素
%
% 处理方式：
%   - 对每个像素、每个通道的强度执行：
%         I_corrected = I_raw - offset_value
%   - 这样可以把较高的 DC 偏置减掉，让谱线形状更凸显
%
% 输出内容：
%   1. SRS_XPM_corrected.mat
%        - stack_corr: (H x W x Nch) 减去 offset 后的三维数据
%        - wn         波数轴
%        - H, W, Nch
%
%   2. （可选）平均谱线对比图
%        - 处理前：虚线（mean_raw）
%        - 处理后：实线（mean_corr）
%
% 作者：ChatGPT（根据你的数据结构/需求定制）
% ========================================================================

    %% =================== 用户配置区 ===================

    % --- 你的 tif 文件夹路径（请修改） ---
    folder_path = '/Volumes/Public/Zhan Zhihao/20251114 Algae/20PA';

    % --- 波数轴（1252 ~ 1552, 92 个通道） ---
    wn = linspace(1252, 1552, 92);

    % --- 要减去的常数偏移量 ---
    offset_value = 73268;   % ← 你指定的常数

    % --- 是否绘制平均谱对比图 ---
    doPlotMeanSpectrum = true;



    %% =================== 读取数据 ===================

    fprintf('>>> 正在读取文件夹：%s\n', folder_path);
    files = dir(fullfile(folder_path, '*.tif'));
    if isempty(files)
        error('未找到任何 .tif 文件，请检查路径。');
    end

    % 排序
    [~, idxSort] = sort({files.name});
    files = files(idxSort);

    Nch = numel(files);
    fprintf('>>> 检测到通道数：%d\n', Nch);

    if Nch ~= numel(wn)
        warning('通道数 Nch(%d) 与 wn 长度(%d) 不一致，请检查。', Nch, numel(wn));
    end
    
    img0 = double(imread(fullfile(folder_path, files(1).name)));
    [H, W] = size(img0);
    fprintf('>>> 图像尺寸：%d x %d\n', H, W);
    
    stack_raw = zeros(H, W, Nch);
    stack_raw(:,:,1) = img0;
    
    for k = 2:Nch
        stack_raw(:,:,k) = double(imread(fullfile(folder_path, files(k).name)));
    end
    


    %% =================== 计算处理前平均谱 ===================

    fprintf('>>> 正在计算处理前平均谱...\n');
    Npix    = H * W;
    stack2D = reshape(stack_raw, Npix, Nch);    % [Npix x Nch]

    % 处理前平均谱
    mean_raw = mean(stack2D, 1);               % 1 x Nch



    %% =================== 统一减去常数偏移量 ===================

    fprintf('>>> 开始对所有像素减去常数偏移量 %.0f...\n', offset_value);

    % 对整个 3D stack 直接减常数
    stack_corr = stack_raw - offset_value;

    % 也可以只对某个通道范围减，如果以后有需要可以再加条件

    % 处理后平均谱
    stack2D_corr = reshape(stack_corr, Npix, Nch);
    mean_corr    = mean(stack2D_corr, 1);

    fprintf('>>> 常数偏移扣除完成。\n');



    %% =================== 保存 MAT 文件 ===================

    savepath = fullfile(folder_path, 'SRS_XPM_corrected.mat');
    fprintf('>>> 正在保存结果到：\n    %s\n', savepath);

    save(savepath, 'stack_corr', 'wn', 'H', 'W', 'Nch', 'offset_value', '-v7.3');



    %% =================== 绘制平均谱对比图 ===================

    if doPlotMeanSpectrum
        figure;
        plot(wn, mean_raw, '--', 'LineWidth', 1.5); hold on;
        plot(wn, mean_corr, '-',  'LineWidth', 1.5);
        xlabel('Raman shift / cm^{-1}');
        ylabel('平均强度 (a.u.)');
        legend('处理前（虚线）','处理后（实线）','Location','best');
        title(sprintf('全像素平均谱：减去常数 %.0f 前后对比', offset_value));
        grid on;
    end

    %% =================== 可选：把平均谱送到 Workspace ===================
    assignin('base','mean_raw',mean_raw);
    assignin('base','mean_corr',mean_corr);

    fprintf('>>> 全部处理完成。\n');
end
