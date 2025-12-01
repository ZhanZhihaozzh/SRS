% 脚本名称：std1360_linear_calibration_predict.m —— 标准溶液 1360 cm^-1（第14通道）线性标定与待测样品浓度预测脚本
% 功能概述：从标准溶液原始 SRS 图像数据中提取第14通道（1360 cm^-1）全像素平均强度，结合标准溶液浓度信息进行一次线性拟合，得到 I = a*C + b 标定函数；再从已处理数据（含 background_spectrum 的 MAT 文件）中读取背景平均谱第14通道强度，通过标定函数反算浓度并导出预测结果
% 使用算法：对于每个标准溶液数据集，仅读取指定通道（第14通道）TIFF 图像并计算全像素平均强度作为峰强度；利用标准浓度与对应强度对进行一元线性回归（polyfit 拟合 I = a*C + b）；对待测样品，从 *_mean_spectra_cell_bg_full.mat 中读取 background_spectrum 向量，取第14通道强度代入反函数 C = (I - b)/a 进行浓度预测，并将结果写入 xlsx
% 输入数据：标准与待测样品共用的上级目录 root_path；标准溶液浓度信息由 root_path 下的 concentration_data.xlsx 提供，其中每一行代表一个标准溶液，至少包含两列：SampleID（子文件夹名，例如 03PA）与 HCO3_Concentration（对应浓度）；待测样品的数据位于 unknown_subfolders 指定的子文件夹中（可手动列举，也可用批量追加模块生成），每个待测文件夹内已有 *_mean_spectra_cell_bg_full.mat（由阈值分割+平均谱脚本生成，包含 background_spectrum）
% 关键参数：num_channels=92，chan_idx=14 对应 1360 cm^-1 峰；concentration_data.xlsx 为统一标准浓度表；unknown_subfolders 为初始待测样品列表，add_batch_10_50 模块可批量追加 09PA~50PA；拟合结果系数 a、b 与用于预测的通道强度 I_bg14 将统一保存并输出
% 输出内容：命令行展示线性拟合函数 I = a*C + b 及其反函数 C = (I - b)/a；在 root_path 下保存 “Calibration_Prediction_ch14.xlsx”，其中 Calibration 工作表包含每个标准数据集的 SampleID、HCO3_Concentration 与第14通道平均强度，Prediction 工作表只包含真正参与预测的样品（自动跳过不存在样本、缺失 MAT 的样本以及浓度表中已定义为标准溶液的样本），Fit_Params 工作表记录线性拟合参数（a,b,R^2 等）
% 适用场景：用于以 1360 cm^-1 标准峰对 SRS 实验进行浓度定量标定，并对同一实验条件下采集的未知样品进行快速浓度预测，特别适合批量标准-样品结构（如 03PA、05PA 为标准，09PA–50PA 为待测）的实验设计

clear; clc;

%% ===== 参数区：根路径、标准浓度表、待测样品子文件夹、波数与通道 =====
% 根路径：标准溶液与待测样品的共同上级目录
root_path = '/Volumes/Public/Zhan Zhihao/20251104 Algae';  % ← 改成你的根路径

% 待预测样品子文件夹（允许手动复制粘贴）
unknown_subfolders = { ...
    '02PA', ...  % 待测样品示例
    '12PA', ...
    '22PA', ...
    '31PA'  ...
    % 'xxPA', ... % 可继续添加
};

% ===== 可选：批量追加 09PA - 50PA（根据需要启用/禁用）=====
add_batch_09_50 = true;   % ← 想批量测试 09PA-50PA 时改为 true，不需要时改为 false

if add_batch_09_50
    batch_num_width = 2;   % 两位数编号：09,10,11,...
    for k = 1:40
        new_id = sprintf(['%0', num2str(batch_num_width), 'dPA'], k);  % '09PA','10PA',...
        unknown_subfolders{end+1} = new_id; %#ok<SAGROW>
    end
end
% 通道与波数设置
num_channels = 92;                             % 通道数
chan_idx     = 14;                             % 第14个通道（1360 cm^-1）
wavenumbers  = linspace(1314.45,1614.45,num_channels);  % 与采集一致

% 可选检查：确认第14通道接近 1360 cm^-1
if chan_idx >= 1 && chan_idx <= num_channels
    w_ch = wavenumbers(chan_idx);
    fprintf('检查：第 %d 通道对应波数约为 %.2f cm^{-1}（目标 ~1360 cm^{-1}）。\n', chan_idx, w_ch);
end

%% ===== 读取标准浓度信息（Excel 中的每一行就是一个标准溶液）=====
standard_conc_xlsx = fullfile(root_path, 'concentration_data.xlsx');

assert(isfile(standard_conc_xlsx), ...
    '未找到浓度数据表 concentration_data.xlsx：%s', standard_conc_xlsx);

T_std = readtable(standard_conc_xlsx);

% 检查必须列：SampleID + HCO3_Concentration
assert(ismember('SampleID', T_std.Properties.VariableNames), ...
    'concentration_data.xlsx 必须包含列 "SampleID"（子文件夹名，例如 03PA）。');
assert(ismember('HCO3_Concentration', T_std.Properties.VariableNames), ...
    'concentration_data.xlsx 必须包含列 "HCO3_Concentration"（标准溶液浓度数值）。');

% 读取标准子文件夹名称（去掉首尾空格）
folders_raw = T_std.SampleID;
if iscell(folders_raw)
    std_subfolders = strtrim(folders_raw);
else
    std_subfolders = strtrim(cellstr(folders_raw));
end

% 读取标准浓度
conc_std = T_std.HCO3_Concentration(:);  % 保证为列向量

num_std_folder = numel(std_subfolders);
fprintf('\n从 concentration_data.xlsx 检测到 %d 个标准溶液用于拟合。\n', num_std_folder);

%% ===== 从标准溶液原始图像计算第14通道全像素平均强度 =====
I_std = zeros(num_std_folder, 1);  % 存放第14通道平均强度

for k = 1:num_std_folder
    subf = std_subfolders{k};
    folder_path = fullfile(root_path, subf);
    assert(isfolder(folder_path), '标准溶液文件夹不存在：%s', folder_path);
    
    % 第14通道对应的 tiff 文件（0-based 命名：chan_idx-1）
    tif_name = fullfile(folder_path, sprintf('%d.tif', chan_idx-1));
    assert(isfile(tif_name), '标准溶液文件夹 %s 中未找到通道 %d 对应的文件：%s', subf, chan_idx, tif_name);
    
    img = imread(tif_name);
    img = double(img);
    
    I_std(k) = mean(img(:));  % 全像素平均强度
    fprintf('标准数据 %s：HCO3_Concentration = %.6g, 通道 %d 平均强度 = %.4f\n', ...
        subf, conc_std(k), chan_idx, I_std(k));
end

%% ===== 一元线性拟合：I = a*C + b =====
% 使用 polyfit 拟合：输入为浓度 conc_std（自变量 C），输出为平均强度 I_std（因变量 I）
p = polyfit(conc_std, I_std, 1);
a = p(1);   % 斜率
b = p(2);   % 截距

% 拟合后的拟合值与残差
I_fit = polyval(p, conc_std);
residuals = I_std - I_fit;
SSE = sum(residuals.^2);
SST = sum( (I_std - mean(I_std)).^2 );
R2  = 1 - SSE./SST;

fprintf('\n===== 线性标定结果（通道 %d，约 %.2f cm^{-1}）=====\n', chan_idx, wavenumbers(chan_idx));
fprintf('拟合形式：I = a * C + b\n');
fprintf('a = %.6g\n', a);
fprintf('b = %.6g\n', b);
fprintf('R^2 = %.4f\n', R2);
fprintf('等价形式：C = (I - b) / a\n\n');

%% ===== 从已处理数据中读取背景平均谱并预测浓度 =====
% 逻辑：
% 1) unknown_subfolders = 手动 + 批量追加的候选列表
% 2) 若样品 ID 出现在 std_subfolders（标准溶液）中 → 跳过
% 3) 若样品文件夹不存在 → 跳过
% 4) 若样品中不存在 *_mean_spectra_cell_bg_full.mat → 跳过
% 5) 只有满足 2–4 都通过的样品才进行预测并写入结果表

unknown_subfolders = strtrim(unknown_subfolders(:));  % 统一去掉空格
num_unknown = numel(unknown_subfolders);

pred_folder_names = {};   % 动态累积
pred_I_bg14       = [];   % 动态累积
pred_conc         = [];   % 动态累积

for k = 1:num_unknown
    subf = unknown_subfolders{k};
    
    % 2) 若该样品属于标准溶液（出现在 concentration_data.xlsx 里），则跳过
    if any(strcmp(subf, std_subfolders))
        fprintf('样品 %s 已在浓度表中作为标准溶液，跳过预测。\n', subf);
        continue;
    end

    % 3) 文件夹是否存在
    folder_path = fullfile(root_path, subf);
    if ~isfolder(folder_path)
        fprintf('样品 %s：文件夹不存在（%s），已忽略。\n', subf, folder_path);
        continue;
    end
    
    % 4) 是否存在平均谱 MAT 文件：SampleID_mean_spectra_cell_bg_full.mat
    mat_file = fullfile(folder_path, sprintf('%s_mean_spectra_cell_bg_full.mat', subf));
    if ~isfile(mat_file)
        fprintf('样品 %s：未检测到 %s_mean_spectra_cell_bg_full.mat，本脚本仅对已生成平均谱的样品进行预测，已忽略。\n', ...
            subf, subf);
        continue;
    end
    
    % 加载并检查 background_spectrum
    S = load(mat_file);
    if ~isfield(S,'background_spectrum')
        fprintf('样品 %s：MAT 文件中缺少 background_spectrum 字段，已忽略。\n', subf);
        continue;
    end
    
    bg_spec = S.background_spectrum;
    if numel(bg_spec) < chan_idx
        fprintf('样品 %s：background_spectrum 长度不足 %d，无法读取通道 %d，已忽略。\n', ...
            subf, chan_idx, chan_idx);
        continue;
    end
    
    % 真正参与预测的样品
    I_bg14 = bg_spec(chan_idx);
    C_pred = (I_bg14 - b) / a;
    
    pred_folder_names{end+1,1} = subf;      %#ok<SAGROW>
    pred_I_bg14(end+1,1)        = I_bg14;   %#ok<SAGROW>
    pred_conc(end+1,1)          = C_pred;   %#ok<SAGROW>
    
    fprintf('待测样品 %s：通道 %d 背景平均强度 = %.4f => 预测 HCO3_Concentration = %.6g\n', ...
        subf, chan_idx, I_bg14, C_pred);
end

%% ===== 组装标定与预测结果并保存为 xlsx =====
% 标定结果表
T_calib = table( ...
    std_subfolders(:), ...
    conc_std(:), ...
    I_std(:), ...
    I_fit(:), ...
    residuals(:), ...
    'VariableNames', {'SampleID','HCO3_Concentration','MeanIntensity_Ch14','FittedIntensity','Residual'} ...
);

% 预测结果表
if isempty(pred_folder_names)
    T_pred = table( ...
        strings(0,1), ...
        zeros(0,1), ...
        zeros(0,1), ...
        'VariableNames', {'SampleFolder','BackgroundMean_Ch14','Predicted_HCO3_Concentration'} ...
    );
    fprintf('\n未找到可用于预测的待测样品（全部缺失/为标准溶液/未生成平均谱文件）。\n');
else
    T_pred = table( ...
        pred_folder_names(:), ...
        pred_I_bg14(:), ...
        pred_conc(:), ...
        'VariableNames', {'SampleFolder','BackgroundMean_Ch14','Predicted_HCO3_Concentration'} ...
    );
end

%% ===== 组装标定与预测结果并保存为 xlsx =====
% 标定结果表
T_calib = table( ...
    std_subfolders(:), ...
    conc_std(:), ...
    I_std(:), ...
    I_fit(:), ...
    residuals(:), ...
    'VariableNames', {'SampleID','HCO3_Concentration','MeanIntensity_Ch14','FittedIntensity','Residual'} ...
);

% 预测结果表（如果一个样本都没通过筛选，这里就是 0 行表）
if isempty(pred_folder_names)
    T_pred = table( ...
        strings(0,1), ...
        zeros(0,1), ...
        zeros(0,1), ...
        'VariableNames', {'SampleFolder','BackgroundMean_Ch14','Predicted_HCO3_Concentration'} ...
    );
    fprintf('\n未找到可用于预测的待测样品（全部缺失/为标准溶液/缺少 MAT 或 background_spectrum）。\n');
else
    T_pred = table( ...
        pred_folder_names(:), ...
        pred_I_bg14(:), ...
        pred_conc(:), ...
        'VariableNames', {'SampleFolder','BackgroundMean_Ch14','Predicted_HCO3_Concentration'} ...
    );
end

% 拟合参数表
T_param = table(a, b, R2, chan_idx, wavenumbers(chan_idx), ...
    'VariableNames', {'Slope_a','Intercept_b','R2','ChannelIndex','NominalWavenumber_cm1'});

% 输出 xlsx 文件（保存在 root_path 下）
out_xlsx = fullfile(root_path, sprintf('Calibration_Prediction_ch%d.xlsx', chan_idx));

% 写入不同工作表
writetable(T_calib, out_xlsx, 'Sheet', 'Calibration', 'WriteMode','overwrite');
writetable(T_pred,  out_xlsx, 'Sheet', 'Prediction',  'WriteMode','overwritesheet');
writetable(T_param, out_xlsx, 'Sheet', 'Fit_Params',  'WriteMode','overwritesheet');

fprintf('\n===== 保存结果 =====\n');
fprintf('标定结果与拟合残差已保存至工作表 "Calibration"：\n%s\n', out_xlsx);
fprintf('待测样品预测浓度已保存至工作表 "Prediction"（行数 = %d）。\n', height(T_pred));
fprintf('拟合参数（a, b, R^2，通道索引与名义波数）已保存至工作表 "Fit_Params"。\n');
fprintf('\n线性函数最终形式（建议记录在实验笔记或脚本抬头）：\n');
fprintf('I = %.6g * C + %.6g\n', a, b);
fprintf('C = (I - %.6g) / %.6g\n', b, a);
