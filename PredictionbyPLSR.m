%% 使用已训练的 PLSR 模型，对新数据批量预测浓度
% 只需修改下面的参数区即可直接运行
clear; clc; close all;

% ===== 参数区 =====
model_root = '/Volumes/Public/Zhan Zhihao/20250903 SRS+FL/Algae+NaHCO3'; % ← 训练模型所在根目录
new_root   = '/Volumes/Public/Zhan Zhihao/20251018 Algae';   % ← 需要预测的新数据根目录

% 当新数据的 wavenumbers 与模型不完全一致时的处理：
allow_interp = true;     % true=允许线性插值到模型波数轴；false=不一致就报错
wn_tol       = 1e-6;     % 允许的波数轴数值误差（用于严格匹配时）

% SG 备用参数（当某些 MAT 只有 mean_* 而无 smooth_* 时，用于现场平滑）
sg_win  = 11;   % 奇数：11/15/21...
sg_poly = 3;    % 2~4 常用

% 输出控制
save_csv   = true;
output_dir = fullfile(new_root, 'stack');   % 预测导出目录
if ~exist(output_dir,'dir'), mkdir(output_dir); end
csv_path   = fullfile(output_dir, 'predictions_from_plsr.csv');

% ===== 载入模型与训练时的波数轴 =====
res_file   = fullfile(model_root, 'stack', 'plsr_results.mat');
stack_file = fullfile(model_root, 'stack', 'stack_bgTopBottom.mat');
assert(isfile(res_file) && isfile(stack_file), ...
    '未找到模型文件或训练数据堆栈：\n%s\n%s', res_file, stack_file);

Sres = load(res_file, 'results');
Sstk = load(stack_file, 'wavenumbers');
results      = Sres.results;
wn_model     = Sstk.wavenumbers(:)';   % 训练用波数轴
beta         = results.beta(:);        % 回归系数（映射 Xc -> yc）
muX          = results.muX(:)';        % 训练集 X 的均值（用于中心化）
muy          = results.muy;            % 训练集 y 的均值（用于反中心化）
p_model      = numel(wn_model);

fprintf('已载入模型：LV=%d, 训练特征点数=%d\n', results.lvOpt, p_model);

% ===== 扫描新数据根目录的子文件夹，逐个提取 top/bottom 谱 =====
D = dir(new_root);
subdirs = D([D.isdir]);
subdirs = subdirs(~ismember({subdirs.name},{'.','..','stack'}));
subnames = sort_nat({subdirs.name});
subdirs  = subdirs(ismember({subdirs.name}, subnames));

X_new_list = {};
ids_new    = {};

for i = 1:numel(subdirs)
    subname = subdirs(i).name;
    subpath = fullfile(new_root, subname);

    % 查找 *cut_corrected_stack.mat
    M = dir(fullfile(subpath, '*cut_corrected_stack.mat'));
    if isempty(M)
        fprintf('[跳过] %s：未找到 *cut_corrected_stack.mat\n', subname);
        continue;
    end
    mat_file = fullfile(subpath, M(1).name);
    S = load(mat_file);

    assert(isfield(S, 'wavenumbers'), 'MAT 缺少 wavenumbers: %s', mat_file);
    wn = S.wavenumbers(:)';

    % --- 提取 top ---
    if isfield(S,'smooth_bg_top_spectrum')
        top = double(S.smooth_bg_top_spectrum(:))';
    elseif isfield(S,'mean_bg_top_spectrum')
        top = maybe_sg(double(S.mean_bg_top_spectrum(:))', wn, sg_win, sg_poly);
    else
        fprintf('[警告] %s 无 top 背景谱，已跳过此子目录。\n', subname);
        continue;
    end

    % --- 提取 bottom ---
    if isfield(S,'smooth_bg_bottom_spectrum')
        bot = double(S.smooth_bg_bottom_spectrum(:))';
    elseif isfield(S,'mean_bg_bottom_spectrum')
        bot = maybe_sg(double(S.mean_bg_bottom_spectrum(:))', wn, sg_win, sg_poly);
    else
        fprintf('[警告] %s 无 bottom 背景谱，已跳过此子目录。\n', subname);
        continue;
    end

    % --- 波数轴与模型对齐 ---
    [top_m, ok1] = align_to_model_axis(top, wn, wn_model, allow_interp, wn_tol);
    [bot_m, ok2] = align_to_model_axis(bot, wn, wn_model, allow_interp, wn_tol);
    if ~(ok1 && ok2)
        fprintf('[跳过] %s：波数轴无法与模型对齐。\n', subname);
        continue;
    end

    X_new_list{end+1,1} = top_m;  ids_new{end+1,1} = sprintf('%s_top', subname); %#ok<SAGROW>
    X_new_list{end+1,1} = bot_m;  ids_new{end+1,1} = sprintf('%s_bottom', subname); %#ok<SAGROW>

    fprintf('  ✓ %s -> 收集 top/bottom 完成\n', subname);
end

assert(~isempty(X_new_list), '未获取到任何可用于预测的新样本。');
X_new = cell2mat(X_new_list);           % [n_new x p_model]
ids_new = string(ids_new);
n_new = size(X_new,1);
fprintf('共获得 %d 个待预测样本，特征维度 = %d（与模型匹配）。\n', n_new, size(X_new,2));

% ===== 使用已训练模型做预测：Xc_new * beta + muy =====
% 注意：训练时做的是“仅中心化”，因此只需用训练集均值中心化 X，再乘 beta，最后加回 muy。
Xc_new = bsxfun(@minus, X_new, muX);    % 中心化到训练均值
yhat_c = Xc_new * beta;                  % centered 预测
yhat   = yhat_c + muy;                   % 反中心化得到最终浓度

% ===== 打印并保存结果 =====
T = table(ids_new, yhat, 'VariableNames', {'sample_id','predicted_concentration'});
disp(T);

if save_csv
    writetable(T, csv_path);
    fprintf('✅ 预测结果已保存：%s\n', csv_path);
end

% ========== 辅助函数们 ==========
function y_s = maybe_sg(y, wn, win, poly)
    if mod(win,2)==0, win = win+1; end
    if exist('sg_smooth.m','file')==2
        dx = mean(diff(wn));
        y_s = sg_smooth(y, win, poly, 0, dx);
    else
        y_s = sgolayfilt(y, poly, win);
    end
end

function [y_m, ok] = align_to_model_axis(y, wn, wn_model, allow_interp, wn_tol)
    % 将谱 y(wn) 对齐到模型波数轴 wn_model
    wn = wn(:)'; wn_model = wn_model(:)';
    ok = false; y_m = [];
    if numel(wn)==numel(wn_model) && max(abs(wn - wn_model)) <= wn_tol
        y_m = y(:)'; ok = true; return;
    end
    if ~allow_interp
        return; % 不允许插值则返回失败
    end
    % 线性插值到模型轴；超出范围的点使用边界外推
    y_m = interp1(wn, y, wn_model, 'linear', 'extrap');
    ok = true;
end

function out = sort_nat(cellstrs)
    try
        if exist('natsortfiles','file')==2
            out = natsortfiles(cellstrs);
        else
            out = sort(cellstrs);
        end
    catch
        out = sort(cellstrs);
    end
end
