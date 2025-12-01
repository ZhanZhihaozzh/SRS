function batch_wavelet_XPM_SRS_tiff()
% ========================================================================
% 批处理 SRS 多通道 TIFF 图像的 XPM/大尺度趋势去除（基于 1D 小波变换）
%
% 数据/文件格式假设：
%   - 某个文件夹下有 N 张 *.tif 图像（例如 92 个频道）
%   - 每张图像为同一视野在某一 Raman 波数下的 SRS 强度图
%   - 所有图像尺寸相同，例如 500 x 500 像素
%
% 处理流程：
%   1. 按通道顺序读入该文件夹内所有 tif → 3D stack: [H x W x Nch]
%      *优先* 按 0.tif ~ (num_channels-1).tif 的顺序读取；
%      若不存在这种命名，再按照文件名（自然/字母）排序读取前 num_channels 张。
%   2. 对每个像素的每个频道强度先统一减去一个常数 offset_value（32768）
%   3. 对每个像素的一整条谱线（长度 Nch）做 1D 小波分解：
%         y -> wavedec(y, wlevel, wname)
%      根据用户设置：
%         - 可以选择将最粗近似分量 A_wlevel 置 0（去掉大尺度趋势）
%         - 可以选择将某些细节层 D_j 置 0（去掉对应尺度的变化）
%      然后用修改后的系数重构谱线 y_corr。
%   4. 得到处理后的 3D stack_corr: [H x W x Nch]
%   5. 计算全像素平均谱（减常数后的 mean_before vs 小波处理后的 mean_after）
%      并绘制对比图：
%         - 虚线：处理前（仅减常数）
%         - 实线：小波处理后
%   6. 将处理结果保存至原路径：
%         SRS_wavelet_corrected.mat
%         包含 stack_corr, wn, H, W, Nch, offset_value, 小波参数等
%
% 用户可调参数：
%   - folder_path        : 数据文件夹路径
%   - wn                 : 波数轴（例如 linspace(1252,1552,num_channels)）
%   - offset_value       : 先统一减去的常数（32768）
%   - wname              : 小波基名称（'db4','sym4','coif3',...）
%   - wlevel             : 小波分解层数（不大于 wmaxlev(Nch,wname)）
%   - zeroApprox         : 是否将最粗近似分量 A_wlevel 置 0
%   - zeroDetailLevels   : 要置 0 的细节层列表（例如 [wlevel] 或 [wlevel, wlevel-1]）
%
% 作者：ChatGPT（根据你提供的数据结构与需求定制）
% ========================================================================

    %% =================== 用户配置区 ===================

    % 1) 你的 tif 文件夹路径（请修改）
    folder_path = '/Volumes/Public/Zhan Zhihao/20251114 Algae/20PA';

    % 2) 波数轴（这里按你之前设定：1252 ~ 1552）
    num_channels = 92;                               % 频道数
    wn           = linspace(1252, 1552, num_channels);

    % 3) 先统一减去的常数（用来移除大的 DC offset）
    offset_value = 32768;

    % 4) 小波变换参数
    wname  = 'db4';   % 小波基，例如 'db4', 'sym4', 'coif3', ...
    wlevel = 4;       % 分解层数（需 <= wmaxlev(Nch,wname)，脚本会检查）

    %    决定哪些尺度置 0：
    %    zeroApprox = true  表示去掉最粗近似分量 A_wlevel（大尺度趋势）
    %    zeroDetailLevels   是要置 0 的细节层列表（整数 1~wlevel）：
    %       1 是最细层 D1，wlevel 是最粗层 D_wlevel
    zeroApprox       = true;       % 去掉 A_wlevel：常用 true
    zeroDetailLevels = [];         % 例如 [wlevel] 或 [wlevel, wlevel-1] 等

    % 5) 是否绘制平均谱对比图
    doPlotMeanSpectrum = true;

    % 6) 是否对小波处理后的谱再做轻微 S-G 平滑（通常可以关掉）
    doSmooth    = false;
    smoothOrder = 3;
    smoothFrame = 9;    % 必须是奇数

    %% =================== 收集文件列表（模仿你给的脚本） ===================

    fprintf('>>> 正在读取文件夹：%s\n', folder_path);

    files = {};  % 用 cell 数组保存通道有序的文件名

    % 优先按 0.tif ~ (num_channels-1).tif 读取
    ok = true;
    for ch = 0:num_channels-1
        f = fullfile(folder_path, sprintf('%d.tif', ch));
        if ~isfile(f)
            ok = false;
            break;
        end
        files{end+1} = f; %#ok<SAGROW>
    end

    if ~ok || isempty(files)
        % 若上述方式失败，则按通用 .tif/.tiff 列出，再排序
        L = [dir(fullfile(folder_path, '*.tif')); ...
             dir(fullfile(folder_path, '*.tiff'))];
        assert(~isempty(L), '该目录下未找到 .tif/.tiff 文件');

        % 尝试使用 natsortfiles（若存在）进行自然排序
        try
            if exist('natsortfiles','file') == 2
                names = natsortfiles({L.name});
            else
                names = sort({L.name});
            end
        catch
            names = sort({L.name});
        end

        assert(numel(names) >= num_channels, ...
               '找到的图像不足 %d 张', num_channels);
        files = fullfile(folder_path, names(1:num_channels));
    end

    fprintf('>>> 实际使用 %d 张图像。\n', numel(files));
    Nch = numel(files);

    if Nch ~= num_channels
        warning('Nch(%d) 与 num_channels(%d) 不一致，使用 Nch=%d。',...
            Nch, num_channels, Nch);
        num_channels = Nch;
        wn = linspace(wn(1), wn(end), num_channels);
    end

    % 读取第一张图获取尺寸
    img0 = double(imread(files{1}));
    [H, W] = size(img0);
    fprintf('>>> 图像尺寸：%d x %d 像素\n', H, W);

    % 检查小波分解最大层数
    maxLevel = wmaxlev(num_channels, wname);
    if wlevel > maxLevel
        warning('设置的分解层数 wlevel=%d 超过允许最大值 %d，自动降为 %d。',...
            wlevel, maxLevel, maxLevel);
        wlevel = maxLevel;
    end

    % 预分配 3D 原始 stack
    stack_raw = zeros(H, W, Nch);
    stack_raw(:,:,1) = img0;
    for k = 2:Nch
        stack_raw(:,:,k) = double(imread(files{k}));
    end


    %% =================== 先统一减去常数 ===================

    fprintf('>>> 对全部像素统一减去常数偏移量 %.0f...\n', offset_value);
    stack_shifted = stack_raw - offset_value;

    % 展平为 [Npix x Nch]
    Npix    = H * W;
    stack2D = reshape(stack_shifted, Npix, Nch);

    % 减常数后的平均谱
    mean_before = mean(stack2D, 1);   % 1 x Nch


    %% =================== 对每个像素做小波处理 ===================

    fprintf('>>> 开始逐像素小波分解与重构...\n');
    stack2D_corr = zeros(Npix, Nch);

    % 预先构造保留标记，避免在循环里多次处理
    keepApprox = ~zeroApprox;
    keepDetail = true(1, wlevel);
    zeroDetailLevels = zeroDetailLevels(:).';
    keepDetail(zeroDetailLevels(zeroDetailLevels>=1 & zeroDetailLevels<=wlevel)) = false;

    tic;
    for p = 1:Npix
        y = stack2D(p, :);   % 1 x Nch

        % 小波分解
        [c, l] = wavedec(y, wlevel, wname);

        % 从 0 向量开始，把需要保留的 A/D 分量累加回来
        y_rec = zeros(size(y));

        % 近似分量 A_wlevel
        if keepApprox
            yA = wrcoef('a', c, l, wname, wlevel);
            y_rec = y_rec + yA;
        end

        % 细节分量 D_j
        for lev = 1:wlevel
            if keepDetail(lev)
                yD = wrcoef('d', c, l, wname, lev);
                y_rec = y_rec + yD;
            end
        end

        % 可选：对重构后的谱做轻微 S-G 平滑
        if doSmooth
            if exist('sgolayfilt','file')
                y_rec = sgolayfilt(y_rec, smoothOrder, smoothFrame);
            else
                k = (smoothFrame-1)/2;
                kernel = ones(2*k+1,1)/(2*k+1);
                y_rec = conv(y_rec, kernel, 'same');
            end
        end

        stack2D_corr(p, :) = y_rec;

        if mod(p, 50000) == 0
            fprintf('  已处理 %d / %d 像素 (%.1f%%)\n', p, Npix, 100*p/Npix);
        end
    end
    fprintf('>>> 小波处理完成！总耗时 %.1f 秒\n', toc);

    % 还原为 3D stack
    stack_corr = reshape(stack2D_corr, H, W, Nch);

    % 处理后的平均谱
    mean_after = mean(stack2D_corr, 1);


    %% =================== 保存 MAT 文件 ===================

    savepath = fullfile(folder_path, 'SRS_wavelet_corrected.mat');
    fprintf('>>> 正在保存结果到：\n    %s\n', savepath);

    wavelet_params = struct( ...
        'wname', wname, ...
        'wlevel', wlevel, ...
        'zeroApprox', zeroApprox, ...
        'zeroDetailLevels', zeroDetailLevels, ...
        'offset_value', offset_value);

    save(savepath, 'stack_corr', 'wn', 'H', 'W', 'Nch', 'wavelet_params', '-v7.3');


    %% =================== 绘制平均谱对比图 ===================

    if doPlotMeanSpectrum
        figure;
        plot(wn, mean_before, '--', 'LineWidth', 1.5); hold on;
        plot(wn, mean_after,  '-',  'LineWidth', 1.5);
        xlabel('Raman shift / cm^{-1}');
        ylabel('平均强度 (a.u.)');
        legend('处理前（减32768后，虚线）','小波处理后（实线）','Location','best');
        title('全像素平均谱：小波去大尺度趋势前后对比');
        grid on;
    end

    %% =================== 可选：把关键结果送到 Workspace ===================
    assignin('base','mean_before',mean_before);
    assignin('base','mean_after', mean_after);
    assignin('base','wavelet_params',wavelet_params);

    fprintf('>>> 全部处理完成。\n');
end

