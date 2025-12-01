%%简介
%%这是第二个PLSR预测版本，预测样本和建模样本都经过阈值分割去除细胞像素且都被分成上下两半进行建模。
%% 参数设置 
rootDir = '/Volumes/Public/Zhan Zhihao/20251111 Algae';   % 根目录路径（包含样本子文件夹和Excel表格）
excelFile = 'concentration_data.xlsx';    % Excel表格文件名（记录已知样本浓度）
channelCount = 92;        % 光谱通道数（例如92张图像）
refChannelNum = 63;       % 用于分割的参考通道编号（与文件名对应，如39表示39.tif）
thresholdValue = 33000;     % 阈值（用于参考通道分割细胞区域的强度阈值）
strelRadius = 7;          % 形态学处理的结构元素半径（像素）
displayImages = false;    % 是否显示每个样本的参考图像和分割结果（true显示，false不显示）
numComponents = 6;        % PLSR模型所用的成分数
results_cell = {};  % 每一行是 {SampleID, Top, Bottom}

% %% ===== 可选：结构元素半径效果检测（用完可以注释掉） =====
% % 仅处理某一个样本中的某个通道进行分割预览
% test_channel = 63;  % 可选通道编号
% test_radius_list = [1, 3, 5, 7];  % 可尝试的半径
% folder_path = '/Volumes/Public/Zhan Zhihao/20251111 Algae/01PA';  % ← 改成你的某一个子文件夹
% 
% img = imread(fullfile(folder_path, sprintf('%d.tif', test_channel)));
% 
% figure('Name','结构元素半径对分割效果影响','Color','w');
% tiledlayout(1, numel(test_radius_list)+1, 'Padding','compact');
% 
% nexttile; imshow(img,[]); title('原图');
% 
% for i = 1:numel(test_radius_list)
%     r = test_radius_list(i);
%     mask = img > 33000;  % ← 阈值可调
%     se = strel('disk', r);
%     clean_mask = imopen(mask, se);
%     clean_mask = imfill(clean_mask, 'holes');
%     clean_mask = bwareaopen(clean_mask, 50);
% 
%     nexttile;
%     imshow(clean_mask);
%     title(sprintf('半径 = %d', r));
% end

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
    % 如果样本ID是数值类型且文件夹名称也是数字，则转成字符串比较
    if isnumeric(sampleID_list(i))
        key = num2str(sampleID_list(i));
    else
        key = char(sampleID_list{i});
    end
    knownConcMap(key) = knownConc_list(i);
end

%% 初始化用于PLSR建模的数组
X_train = [];   % 特征矩阵（已知样本上、下半部平均光谱）
Y_train = [];   % 响应向量（对应浓度）
unknownList = struct('name', {}, 'specUpper', {}, 'specLower', {});  % 未知样本的光谱数据列表

%% 遍历每个样本文件夹，读取图像并提取平均光谱
d = dir(rootDir);
for idx = 1:numel(d)
    folderName = d(idx).name;
    if d(idx).isdir && ~strcmp(folderName, '.') && ~strcmp(folderName, '..')
        samplePath = fullfile(rootDir, folderName);
        
        % 验证子文件夹是否包含指定数量的图像
        % 读取首张图像以获取尺寸
        firstFile = fullfile(samplePath, sprintf('%d.tif', 0));
        if ~isfile(firstFile)
            warning('样本"%s"缺少图像文件0.tif，跳过该文件夹。', folderName);
            continue;
        end
        im0 = imread(firstFile);
        [h,w] = size(im0);
        if h ~= 500 || w ~= 500
            error('样本"%s"的图像尺寸为%dx%d，非预期的499x499。', folderName, h, w);
        end
        % 初始化用于存放光谱图像的3D矩阵
        stack = zeros(h, w, channelCount);
        stack(:,:,1) = double(im0);  % 将第一张图转换为double存储
        % 读取剩余图像并堆叠
        for ch = 1:channelCount-1
            fname = fullfile(samplePath, sprintf('%d.tif', ch));
            if ~isfile(fname)
                error('样本"%s"缺少图像文件%d.tif（共需%d张图像）。', folderName, ch, channelCount);
            end
            imCh = imread(fname);
            % 验证尺寸一致
            if ~isequal(size(imCh), [h, w])
                error('样本"%s"的图像%d.tif尺寸与其它通道不一致。', folderName, ch);
            end
            stack(:,:,ch+1) = double(imCh);
        end
        
        % 使用参考通道进行阈值分割提取细胞区域
        refIdx = refChannelNum + 1;  % stack的索引（若refChannelNum按文件名编号，例如39则对应第40层）
        if refIdx < 1 || refIdx > channelCount
            error('参考通道编号%d超出范围，请检查参数设置。', refChannelNum);
        end
        refImage = stack(:,:,refIdx);
        % 创建细胞掩膜：参考通道大于阈值的区域判为细胞
        cellMask = refImage > thresholdValue;
        % 形态学操作优化掩膜
        if strelRadius > 0
            se = strel('disk', strelRadius);
            cellMask = imopen(cellMask, se);    % 去除小亮点（平滑边界）
            cellMask = imclose(cellMask, se);   % 填补小孔洞
        end
        cellMask = imfill(cellMask, 'holes');   % 填充细胞内部可能存在的孔洞
        backgroundMask = ~cellMask;             % 背景掩膜（细胞区域的反相）
        
        % 将背景区域按上下半部分划分
        halfRow = floor(h/2);
        upperMask = backgroundMask;
        lowerMask = backgroundMask;
        upperMask(halfRow+1:end, :) = false;  % 上半部分背景
        lowerMask(1:halfRow, :) = false;      % 下半部分背景
        
        % 检查上/下半部分是否有背景像素
        numUpperPixels = nnz(upperMask);  % nnz计算mask中非零元素（true）个数
        numLowerPixels = nnz(lowerMask);
        if numUpperPixels == 0 && numLowerPixels == 0
            warning('样本"%s"的上下半部分均无背景区域（可能阈值设置不当），跳过该样本。', folderName);
            continue;
        end
        
        % 计算背景上半部和下半部的平均光谱（各通道平均强度）
        specUpper = []; specLower = [];
        if numUpperPixels > 0
            specUpper = zeros(1, channelCount);
            for chIndex = 1:channelCount
                slice = stack(:,:,chIndex);
                % 提取上半部背景的像素值并求均值
                pixelVals = slice(upperMask);
                specUpper(chIndex) = mean(pixelVals(:));
            end
        end
        if numLowerPixels > 0
            specLower = zeros(1, channelCount);
            for chIndex = 1:channelCount
                slice = stack(:,:,chIndex);
                pixelVals = slice(lowerMask);
                specLower(chIndex) = mean(pixelVals(:));
            end
        end
        
        % 判断此样本是否有已知浓度（是否在Excel表中）
        if isKey(knownConcMap, folderName)
            concVal = knownConcMap(folderName);
            % 如果有上半部光谱，加入训练集
            if ~isempty(specUpper)
                X_train = [X_train; specUpper];
                Y_train = [Y_train; concVal];
            else
                warning('样本"%s"上半部无背景像素，未用于建模。', folderName);
            end
            % 如果有下半部光谱，加入训练集
            if ~isempty(specLower)
                X_train = [X_train; specLower];
                Y_train = [Y_train; concVal];
            else
                warning('样本"%s"下半部无背景像素，未用于建模。', folderName);
            end
        else
            % 未知浓度样本，保存其光谱以待模型预测
            entry.name = folderName;
            entry.specUpper = specUpper;
            entry.specLower = specLower;
            unknownList(end+1) = entry;  %#ok<AGROW>
        end
        
        % 可选：显示参考通道图像和分割结果（用于检查）
        if displayImages
            figure;
            subplot(1,2,1);
            imshow(refImage, []);  % 显示参考通道原始图像（调整对比度范围）
            title(sprintf('样本%s - 通道%d原始图像', folderName, refChannelNum));
            subplot(1,2,2);
            % 叠加掩膜轮廓在原始图像上以便可视化
            maskOutline = bwperim(cellMask);
            overlayImg = cat(3, mat2gray(refImage), mat2gray(refImage), mat2gray(refImage));
            R = overlayImg(:,:,1);
            G = overlayImg(:,:,2);
            B = overlayImg(:,:,3);
            R(maskOutline) = 1;   % 将细胞边界像素设为红色
            G(maskOutline) = 0;
            B(maskOutline) = 0;
            overlayImg = cat(3, R, G, B);  % 重新组合
            imshow(overlayImg);
            title(sprintf('样本%s - 细胞区域分割结果', folderName));
        end
    end
end

%% 构建PLSR模型并评估拟合效果
if isempty(X_train)
    error('没有可用于建模的标准样本数据，请检查Excel表格和样本文件夹。');
end
% 使用plsregress进行偏最小二乘回归建模
% X_train为N×P矩阵（N个样本的光谱，P为通道数），Y_train为N×1向量
[XL, YL, XS, YS, betaPLS, PCTVAR] = plsregress(X_train, Y_train, numComponents);
% betaPLS为(P+1)×1列向量，其中第1个元素为截距(intercept)，其余为每个通道的回归系数
% 计算训练集上的拟合浓度值和R²
Y_pred = [ones(size(X_train,1),1), X_train] * betaPLS;  % 预测值
TSS = sum((Y_train - mean(Y_train)).^2);
RSS = sum((Y_train - Y_pred).^2);
R2 = 1 - RSS/TSS;  % 判定系数R²:contentReference[oaicite:0]{index=0}

% 绘制真实浓度 vs 预测浓度的回归拟合图
figure;
scatter(Y_train, Y_pred, 60, 'filled');  % 散点图（训练数据实际值 vs 模型预测值）
hold on;
plot([min(Y_train) max(Y_train)], [min(Y_train) max(Y_train)], '--r');  % 对角线y=x参考线
hold off;
xlabel('实际浓度');
ylabel('预测浓度');
title(sprintf('PLSR模型拟合结果 (R^2 = %.3f)', R2));
grid on;

% 控制台输出模型R²值和回归系数
fprintf('PLSR模型训练R^2 = %.4f\n', R2);
fprintf('PLSR回归系数 (含截距项Beta0):\n');
disp(betaPLS);
% 提示：betaPLS第1个元素为截距Beta0，后续元素Beta1..BetaP对应通道0..通道%d的系数。\n', channelCount-1);

%% 使用训练好的模型预测未知样本的浓度
if ~isempty(unknownList)
    fprintf('\n未知样本预测结果:\n');
    for i = 1:numel(unknownList)
        sampleName = unknownList(i).name;
        % 如果某半部分没有背景光谱（为空），则标记为NaN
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
        fprintf('样本 %s: 上半部预测浓度 = %s, 下半部预测浓度 = %s\n', sampleName, upperStr, lowerStr);
        % === 累积写入到结果表格 ===
        results_cell(end+1, :) = {sampleName, upperStr,  lowerStr};
 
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

Y_fitted = Y_pred;                            % 模型拟合浓度（预测值）
residuals = Y_train - Y_fitted;              % 残差
% === 正确计算每个通道（变量）的 VIP 分数 ===
SSY = sum(YS.^2, 1);  % 每个成分对Y的解释能力
W = XL;               % 加载矩阵，变量数量 x LV
vip = sqrt(channelCount * sum((W.^2 .* SSY), 2) / sum(SSY));  % 通道数 x 1
wavenumbers = linspace(1314.45, 1614.45, channelCount);  % 波数

figure;
scatter(Y_train, Y_fitted, 60, 'filled'); hold on;
plot([min(Y_train), max(Y_train)], [min(Y_train), max(Y_train)], 'k--');
xlabel('Reality Value'); ylabel('Prediction Value');
title(sprintf('R^2=%.3f, RMSEC=%.1f, LV=%d', R2, sqrt(RSS/numel(Y_train)), numComponents));
grid on;

figure;
plot(wavenumbers, vip, 'k-', 'LineWidth', 0.8); hold on;
yline(1, '--', 'Color', [1 0.5 0.5]);  % VIP=1 阈值线
xlabel('Wavenumber / cm^{-1}');
ylabel('VIP');
title('Variable Importance in Projection');
grid on;

figure;
scatter(Y_fitted, residuals, 60, 'filled'); hold on;
yline(0, '--k');
xlabel('Fitted Value'); ylabel('Residual Error');
title('Fitted Value vs Residual Error');
grid on;

% 假设你没有做交叉验证，可用以下伪代码模拟RMSECV：
[~,~,~,~,~,~,~,stats] = plsregress(X_train, Y_train, min(20,size(X_train,1)-1));
RMSECV = sqrt(stats.MSE(2,:));

figure;
plot(1:length(RMSECV), RMSECV, '-o', 'LineWidth', 1.5);
xlabel('LV'); ylabel('RMSECV');
title('RMSECV vs LV');
grid on;

cumVar = 100 * cumsum(PCTVAR(2,1:numComponents));  % Y解释方差
figure;
plot(1:numComponents, cumVar, '-o', 'LineWidth', 1.5);
xlabel('LV'); ylabel('Cumulative explanation variance (%)');
title('Cumulative explanation variance');
grid on;
