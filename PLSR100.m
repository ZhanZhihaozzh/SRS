%%简介
%%用PLSR建模并预测目标文件中去除细胞像素之后背景像素里的平均碳酸氢根浓度，这个版本把建模数据文件横向分割成100份，用以在数据不足的情况下进行建模。注意：仅对"已知浓度的样本"使用这些分段加入训练集；未知样本仍然用上下半部的平均来预测。建模文件的每个浓度档位都以阈值分割之后的平均谱以图片方式呈现出来，

%% 参数设置 
rootDir = '/Volumes/Public/Zhan Zhihao/20251114 Algae';   % 根目录路径（包含样本子文件夹和Excel表格）
excelFile = 'concentration_data.xlsx';    % Excel表格文件名（记录已知样本浓度）
channelCount = 92;        % 光谱通道数（例如92张图像）
refChannelNum = 63;       % 用于分割的参考通道编号（与文件名对应，如39表示39.tif）
thresholdValue = 33000;   % 阈值（用于参考通道分割细胞区域的强度阈值）
strelRadius = 7;          % 形态学处理的结构元素半径（像素）
displayImages = false;    % 是否显示每个样本的参考图像和分割结果（true显示，false不显示）
numComponents = 6;        % PLSR模型所用的成分数
results_cell = {};        % 每一行是 {SampleID, Top, Bottom}

%如需要需要标准浓度平均谱
channelCount = 92;        % 光谱通道数（例如92张图像）
wn_min = 1252;         % 波数范围起点
wn_max = 1552;         % 波数范围终点
wavenumbers = linspace(wn_min, wn_max, channelCount);  % 波数轴

% —— 新增：建模数据的横向分割设置（未知样本预测不变）
segmentCount = 100;       % 横向切分份数
% 如果图像高度为500像素，则每份约5行；若不是整数会自动做边界处理

%% 读取Excel表格，获取已知样本浓度
excelPath = fullfile(rootDir, excelFile);
if ~isfile(excelPath)
    error('找不到Excel表格文件: %s', excelPath);
end
dataTbl = readtable(excelPath);
% 假设Excel表有两列：第一列为样本名称或编号，第二列为对应碳酸氢根浓度
sampleID_list = dataTbl{:,1};
knownConc_list = dataTbl{:,2};
% 将已知样本浓度存入Map以便快速查找
knownConcMap = containers.Map;
for i = 1:length(sampleID_list)
    if isnumeric(sampleID_list(i))
        key = num2str(sampleID_list(i));
    else
        key = char(sampleID_list{i});
    end
    knownConcMap(key) = knownConc_list(i);
end

%% 初始化用于PLSR建模的数组
X_train = [];   % 特征矩阵（建模：横向100段的背景平均光谱）
Y_train = [];   % 响应向量（对应浓度）
unknownList = struct('name', {}, 'specUpper', {}, 'specLower', {});  % 未知样本的光谱数据列表

%% 遍历每个样本文件夹，读取图像并提取平均光谱
d = dir(rootDir);
for idx = 1:numel(d)
    folderName = d(idx).name;
    if d(idx).isdir && ~strcmp(folderName, '.') && ~strcmp(folderName, '..')
        samplePath = fullfile(rootDir, folderName);
        
        % 验证子文件夹是否包含指定数量的图像
        firstFile = fullfile(samplePath, sprintf('%d.tif', 0));
        if ~isfile(firstFile)
            warning('样本"%s"缺少图像文件0.tif，跳过该文件夹。', folderName);
            continue;
        end
        im0 = imread(firstFile);
        [h,w] = size(im0);
        if h ~= 500 || w ~= 500
            error('样本"%s"的图像尺寸为%dx%d，非预期的500x500。', folderName, h, w);
        end

        % 初始化堆栈
        stack = zeros(h, w, channelCount);
        stack(:,:,1) = double(im0);
        for ch = 1:channelCount-1
            fname = fullfile(samplePath, sprintf('%d.tif', ch));
            if ~isfile(fname)
                error('样本"%s"缺少图像文件%d.tif（共需%d张图像）。', folderName, ch, channelCount);
            end
            imCh = imread(fname);
            if ~isequal(size(imCh), [h, w])
                error('样本"%s"的图像%d.tif尺寸与其它通道不一致。', folderName, ch);
            end
            stack(:,:,ch+1) = double(imCh);
        end
        
        % 阈值分割（细胞/背景）
        refIdx = refChannelNum + 1;
        if refIdx < 1 || refIdx > channelCount
            error('参考通道编号%d超出范围，请检查参数设置。', refChannelNum);
        end
        refImage = stack(:,:,refIdx);
        cellMask = refImage > thresholdValue;
        if strelRadius > 0
            se = strel('disk', strelRadius);
            cellMask = imopen(cellMask, se);
            cellMask = imclose(cellMask, se);
        end
        cellMask = imfill(cellMask, 'holes');
        backgroundMask = ~cellMask;

        % —— 预测部分沿用“上下半部背景”不变
        halfRow = floor(h/2);
        upperMask = backgroundMask;  upperMask(halfRow+1:end, :) = false;
        lowerMask = backgroundMask;  lowerMask(1:halfRow, :) = false;

        numUpperPixels = nnz(upperMask);
        numLowerPixels = nnz(lowerMask);

        specUpper = []; specLower = [];
        if numUpperPixels > 0
            specUpper = zeros(1, channelCount);
            for chIndex = 1:channelCount
                slice = stack(:,:,chIndex);
                specUpper(chIndex) = mean(slice(upperMask));
            end
        end
        if numLowerPixels > 0
            specLower = zeros(1, channelCount);
            for chIndex = 1:channelCount
                slice = stack(:,:,chIndex);
                specLower(chIndex) = mean(slice(lowerMask));
            end
        end

        % —— 核心改动：已知浓度样本 → 横向切100段加入训练集；未知样本保持原预测方式
        if isKey(knownConcMap, folderName)
            concVal = knownConcMap(folderName);

            % 按行方向切成 segmentCount 份，每份大约 floor(h/segmentCount) 行
            baseHeight = floor(h / segmentCount);  % 例如 500/100=5
            remainder = h - baseHeight * segmentCount; % 分配余数，保证覆盖完整高度

            segStart = 1;
            addedSeg = 0;
            for s = 1:segmentCount
                % 将余数行平均分配到前 remainder 个分段，每段多1行
                segH = baseHeight + (s <= remainder);
                segEnd = min(h, segStart + segH - 1);

                % 当前段的背景掩膜
                segMask = false(h,w);
                segMask(segStart:segEnd, :) = true;
                segMask = segMask & backgroundMask;

                if nnz(segMask) > 0
                    segSpec = zeros(1, channelCount);
                    for chIndex = 1:channelCount
                        slice = stack(:,:,chIndex);
                        segSpec(chIndex) = mean(slice(segMask));
                    end
                    % 加入训练集
                    X_train = [X_train; segSpec]; %#ok<AGROW>
                    Y_train = [Y_train; concVal]; %#ok<AGROW>
                    addedSeg = addedSeg + 1;
                end

                segStart = segEnd + 1; % 下一段起始
            end

            if addedSeg == 0
                warning('样本"%s"的所有横向分段均无可用背景像素（可能阈值太高）。', folderName);
            end

        else
            % 未知样本：保存其上下半部背景平均光谱，稍后用模型预测
            entry.name = folderName;
            entry.specUpper = specUpper;
            entry.specLower = specLower;
            unknownList(end+1) = entry;  %#ok<AGROW>
        end

        % 可视化检查
        if displayImages
            figure;
            subplot(1,2,1); imshow(refImage, []); title(sprintf('样本%s - 通道%d原图', folderName, refChannelNum));
            subplot(1,2,2);
            maskOutline = bwperim(cellMask);
            overlayImg = repmat(mat2gray(refImage), 1,1,3);
            overlayImg(:,:,1) = overlayImg(:,:,1) + maskOutline; % 红色边界
            overlayImg(:,:,2) = overlayImg(:,:,2) .* ~maskOutline;
            overlayImg(:,:,3) = overlayImg(:,:,3) .* ~maskOutline;
            imshow(overlayImg); title(sprintf('样本%s - 细胞区域分割结果', folderName));
        end
    end
end

%% 构建PLSR模型并评估拟合效果
if isempty(X_train)
    error('没有可用于建模的标准样本数据，请检查Excel表格、阈值与分割。');
end

[XL, YL, XS, YS, betaPLS, PCTVAR] = plsregress(X_train, Y_train, numComponents);

Y_pred = [ones(size(X_train,1),1), X_train] * betaPLS;
TSS = sum((Y_train - mean(Y_train)).^2);
RSS = sum((Y_train - Y_pred).^2);
R2 = 1 - RSS/TSS;

figure;
scatter(Y_train, Y_pred, 60, 'filled'); hold on;
plot([min(Y_train) max(Y_train)], [min(Y_train) max(Y_train)], '--r');
hold off; xlabel('实际浓度'); ylabel('预测浓度');
title(sprintf('PLSR模型拟合结果 (R^2 = %.3f)', R2));
grid on;

fprintf('PLSR模型训练R^2 = %.4f\n', R2);
fprintf('PLSR回归系数 (含截距项Beta0):\n');
disp(betaPLS);

%% 使用训练好的模型预测未知样本的浓度（保持原上下半部方案）
if ~isempty(unknownList)
    fprintf('\n未知样本预测结果:\n');
    for i = 1:numel(unknownList)
        sampleName = unknownList(i).name;
        predUpper = NaN; predLower = NaN;
        if ~isempty(unknownList(i).specUpper)
            predUpper = [1, unknownList(i).specUpper] * betaPLS;
        end
        if ~isempty(unknownList(i).specLower)
            predLower = [1, unknownList(i).specLower] * betaPLS;
        end
        
        % 打印结果，若某半部为空则显示 "N/A"
        if isnan(predUpper)
            upperStr = 'N/A';
        else
            upperStr = sprintf('%.4f', predUpper);
        end

        if isnan(predLower)
            lowerStr = 'N/A';
        else
            lowerStr = sprintf('%.4f', predLower);
        end

        fprintf('样本 %s: 上半部预测浓度 = %s, 下半部预测浓度 = %s\n', ...
                sampleName, upperStr, lowerStr);

        results_cell(end+1, :) = {sampleName, upperStr,  lowerStr}; %#ok<AGROW>

    end
else
    fprintf('\n无未知样本需要预测。\n');
end

if ~isempty(results_cell)
    results_table = cell2table(results_cell, ...
        'VariableNames', {'SampleID', 'PredictedTop', 'PredictedBottom'});
    writetable(results_table, fullfile(rootDir, 'PLSR_prediction_results.xlsx'));
    fprintf('✅ 已保存预测结果至：PLSR_prediction_results.xlsx\n');
else
    warning('results_cell 为空，未生成 Excel 文件。');
end

% === 可视化建模质量 ===
Y_fitted = Y_pred;
residuals = Y_train - Y_fitted;

SSY = sum(YS.^2, 1);     % 每个成分对Y的解释能力
W = XL;                  % 加载矩阵，变量数量 x LV
vip = sqrt(channelCount * sum((W.^2 .* SSY), 2) / sum(SSY));

figure;
scatter(Y_train, Y_fitted, 60, 'filled'); hold on;
plot([min(Y_train), max(Y_train)], [min(Y_train), max(Y_train)], 'k--');
xlabel('Reality Value'); ylabel('Prediction Value');
title(sprintf('R^2=%.3f, RMSEC=%.1f, LV=%d', R2, sqrt(RSS/numel(Y_train)), numComponents));
grid on;

figure;
plot(wavenumbers, vip, 'k-', 'LineWidth', 0.8); hold on;
yline(1, '--', 'Color', [1 0.5 0.5]);
xlabel('Wavenumber / cm^{-1}');
ylabel('VIP'); title('Variable Importance in Projection'); grid on;

figure;
scatter(Y_fitted, residuals, 60, 'filled'); hold on; yline(0, '--k');
xlabel('Fitted Value'); ylabel('Residual Error'); title('Fitted Value vs Residual Error'); grid on;

% 最多算到 20 个LV 或 (样本数-1)，取较小值
maxLV = min(20, size(X_train,1)-1);

[~,~,~,~,~,~,MSE,~] = plsregress(X_train, Y_train, maxLV);

% MSE 的第 2 行对应 Y 的均方误差（第 1 行是 X）
RMSECV = sqrt(MSE(2,:));

figure;
plot(1:length(RMSECV), RMSECV, '-o', 'LineWidth', 1.5);
xlabel('LV'); ylabel('RMSECV');
title('RMSECV vs LV');
grid on;


figure;
plot(1:length(RMSECV), RMSECV, '-o', 'LineWidth', 1.5);
xlabel('LV'); ylabel('RMSECV'); title('RMSECV vs LV'); grid on;

cumVar = 100 * cumsum(PCTVAR(2,1:numComponents));
figure;
plot(1:numComponents, cumVar, '-o', 'LineWidth', 1.5);
xlabel('LV'); ylabel('Cumulative explanation variance (%)');
title('Cumulative explanation variance'); grid on;


%% 每个浓度档位的平均谱对比图（基于建模数据 X_train / Y_train）
% 1. 找出所有不同的浓度档位
uniqueConc = unique(Y_train);     % 列向量 / 排好序的浓度列表
nConc = numel(uniqueConc);

% 2. 计算每个浓度对应的平均光谱（对所有分段取平均）
meanSpectra = zeros(nConc, channelCount);
for i = 1:nConc
    mask = (Y_train == uniqueConc(i));   % 该浓度对应的所有分段
    meanSpectra(i, :) = mean(X_train(mask, :), 1);  % 沿样本维求均值
end

% 3. 使用渐变色绘图（浓度从低到高） 
figure;
hold on;

% 可以用 parula / jet / turbo 等渐变 colormap
cmap = parula(nConc);   % 行数 = 浓度档位个数

for i = 1:nConc
    plot(wavenumbers, meanSpectra(i, :), ...
        'LineWidth', 1.5, ...
        'Color', cmap(i, :));
end

% 4. 图例（显示对应的浓度值，你也可以改成带单位的字符串）
legendStr = arrayfun(@(c) sprintf('%.3g', c), uniqueConc, 'UniformOutput', false);
legend(legendStr, 'Location', 'best');   % 如果浓度多，可以改成 'Location','eastoutside'

xlabel('Wavenumber / cm^{-1}');
ylabel('Intensity (a.u.)');
title('Mean background spectra per concentration (training data)');
grid on;
hold off;

% 5. 可选：把这张图保存下来
outFigPath = fullfile(rootDir, 'MeanSpectra_per_Concentration.png');
saveas(gcf, outFigPath);
fprintf('📈 各浓度平均谱对比图已保存: %s\n', outFigPath);


