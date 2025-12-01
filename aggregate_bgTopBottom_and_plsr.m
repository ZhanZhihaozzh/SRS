function aggregate_bgTopBottom_and_plsr()
% 从根路径的各子文件夹中收集 smooth_bg_top_spectrum / smooth_bg_bottom_spectrum
% 聚合到一个 stack，并读取 concentrations.csv 的 y，进行 PLSR 建模与出图。
% 结果保存到根路径的 stack/ 下：
% - stack_bgTopBottom.mat（含 X/y/wavenumbers/ids）
% - plsr_results.mat（含模型与评估）
% - 6 张论文风格图

%% ===== 0) 配置 =====
root_path = '/Volumes/Public/Zhan Zhihao/20250903 SRS+FL/Algae+NaHCO3';  % <<<< 改成你的根路径
csv_path  = fullfile(root_path, 'concentrations.csv');      % 浓度表
out_dir   = fullfile(root_path, 'stack');                   % 统一输出目录
if ~exist(out_dir,'dir'), mkdir(out_dir); end

% 波数范围（留空 [] 表示使用全谱）
wn_range = [];                                                   %%%%波数范围

% SG 备用参数（若某个MAT缺少smooth_*，则从mean_*现做SG）
sg_win  = 11;                  % 奇数
sg_poly = 3;                   % 2~4 常用

% PLSR参数
kfold   = 10;                  % K折交叉验证
use1SE  = true;                % 1SE 规则择优
rng(42);                       % 随机种子

%% ===== 1) 扫描子文件夹，搜索 *_cut_corrected_stack.mat =====
D = dir(root_path);
subdirs = D([D.isdir]);
subdirs = subdirs(~ismember({subdirs.name},{'.','..','stack'})); % 排除.

X_list = {}; ids = {}; wl_ref = [];
missing = {};  % 记录缺失smooth_*的文件
for i = 1:numel(subdirs)
    subname = subdirs(i).name;
    subpath = fullfile(root_path, subname);
    % 在子目录里找 "*cut_corrected_stack.mat"
    M = dir(fullfile(subpath, '*cut_corrected_stack.mat'));
    if isempty(M), fprintf('[跳过] %s 没找到 cut_corrected_stack.mat\n', subname); continue; end
    mat_file = fullfile(subpath, M(1).name);
    S = load(mat_file);

    assert(isfield(S,'wavenumbers'), 'MAT缺少 wavenumbers: %s', mat_file);
    wl = S.wavenumbers(:).';
    if isempty(wl_ref), wl_ref = wl; else
        assert(numel(wl)==numel(wl_ref) && max(abs(wl - wl_ref))<1e-6, ...
            '波数轴不一致：%s', mat_file);
    end

    % 取 top/bottom 的平滑谱；若无，则从平均谱现场SG
    % top
    if isfield(S,'smooth_bg_top_spectrum')
        top_spec = double(S.smooth_bg_top_spectrum(:)).';
    elseif isfield(S,'mean_bg_top_spectrum')
        top_spec = maybe_sg(double(S.mean_bg_top_spectrum(:)).', wl, sg_win, sg_poly);
        missing{end+1} = sprintf('%s[top]: smooth缺失, 已现做SG', subname);
    else
        fprintf('[警告] %s: 无 top 背景谱，跳过此文件夹\n', subname);
        continue;
    end
    % bottom
    if isfield(S,'smooth_bg_bottom_spectrum')
        bot_spec = double(S.smooth_bg_bottom_spectrum(:)).';
    elseif isfield(S,'mean_bg_bottom_spectrum')
        bot_spec = maybe_sg(double(S.mean_bg_bottom_spectrum(:)).', wl, sg_win, sg_poly);
        missing{end+1} = sprintf('%s[bottom]: smooth缺失, 已现做SG', subname);
    else
        fprintf('[警告] %s: 无 bottom 背景谱，跳过此文件夹\n', subname);
        continue;
    end

    % 收集
    X_list{end+1,1} = top_spec;  ids{end+1,1} = sprintf('%s_top', subname);
    X_list{end+1,1} = bot_spec;  ids{end+1,1} = sprintf('%s_bottom', subname);
end

assert(~isempty(X_list), '没有收集到任何谱线，请检查路径结构。');
X = cell2mat(X_list);  % [nSamples x nVars]
wavenumbers = wl_ref;   % 统一命名，后面都用 wavenumbers

ids = string(ids);
fprintf('已聚合：X = [%d x %d]，样本数=%d\n', size(X,1), size(X,2), numel(ids));

if ~isempty(missing)
    fprintf('以下条目缺少平滑谱，已从平均谱现场SG：\n');
    disp(missing(:));
end

%% ===== 选择波数范围 =====
if ~isempty(wn_range)
    idx_range = (wavenumbers >= wn_range(1)) & (wavenumbers <= wn_range(2));
    if ~any(idx_range)
        error('选择的波数范围 [%.1f, %.1f] cm^-1 内没有数据点！', wn_range(1), wn_range(2));
    end
    X = X(:, idx_range);
    wavenumbers = wavenumbers(idx_range);
    fprintf('已选择波数范围 [%.1f, %.1f] cm^-1, 特征数从 %d → %d\n', ...
        wn_range(1), wn_range(2), size(X_list{1},2), sum(idx_range));
else
    fprintf('未限制波数范围，使用全谱 (%d 特征点)\n', size(X,2));
end

%% ===== 2) 读取浓度CSV并匹配 y =====
T = readtable(csv_path, 'TextType','string');
assert(all(ismember(["sample_id","concentration"], string(T.Properties.VariableNames))), ...
    'concentrations.csv 需要列: sample_id, concentration');

[ok, loc] = ismember(ids, T.sample_id);
if ~all(ok)
    bad = ids(~ok);
    error('以下 sample_id 未在 concentrations.csv 中找到：\n%s', strjoin(bad, ', '));
end
y = double(T.concentration(loc));
fprintf('已匹配 y，范围 [%.4g, %.4g]\n', min(y), max(y));

%% ===== 3) 保存聚合后的谱线到 stack 目录 =====
stack_file = fullfile(out_dir, 'stack_bgTopBottom.mat');
save(stack_file, 'X', 'y', 'wavenumbers', 'ids', '-v7.3');
fprintf('✅ 已保存聚合谱线到：%s\n', stack_file);

%% ===== 4) PLSR 建模（中心化；K折CV择优LV，1SE可选） =====
% 仅中心化（通常对定量稳健）
muX = mean(X,1); Xc = bsxfun(@minus, X, muX);
muy = mean(y);   yc = y - muy;

maxLV = max(1, min([20, rank(Xc), size(Xc,2)-1, size(Xc,1)-1]));
[lvOpt, rmseCV_curve, rmseCV_opt] = select_lv_by_cv(Xc, yc, kfold, maxLV, use1SE);

[XL, YL, XS, YS, BETA, PCTVAR, ~, stats] = plsregress(Xc, yc, lvOpt);
yfit_c = [ones(size(Xc,1),1) Xc]*BETA;
yfit   = yfit_c + muy;

rmsec = sqrt(mean((y - yfit).^2));
R2    = 1 - sum((y - yfit).^2)/sum((y - mean(y)).^2);

% VIP
vip = compute_vip(stats.W, PCTVAR(2,1:lvOpt), y);

%% ===== 5) 出图（6张）并保存 =====
% (1) RMSECV vs LV
f1 = figure('Color','w'); plot(1:maxLV, rmseCV_curve, '-o','LineWidth',1.5); hold on;
xline(lvOpt,':k'); yline(rmseCV_opt,'--k'); grid on;
xlabel('LV'); ylabel('RMSECV'); title('RMSECV vs LV');

% (2) Y 累计解释方差
f2 = figure('Color','w');
plot(1:lvOpt, cumsum(100*PCTVAR(2,1:lvOpt)),'-o','LineWidth',1.5); grid on;
xlabel('LV'); ylabel('Cumulative explanation variance (%)'); title('Cumulative explanation variance');

% (3) 实际 vs 预测（R² 与 RMSEC）
f3 = figure('Color','w'); plot(y, yfit, 'o'); hold on; grid on;
plot([min(y) max(y)], [min(y) max(y)], 'k--');
xlabel('Reality Value'); ylabel('Prediction Value');
title(sprintf(' R^2=%.3f, RMSEC=%.3g, LV=%d', R2, rmsec, lvOpt));

% (4) 残差 vs 拟合值
resid = y - yfit;
f4 = figure('Color','w'); plot(yfit, resid, 'o'); yline(0,'k--'); grid on;
xlabel('Fitted Value'); ylabel('Residual Error'); title('Fitted Value vs Residual Error');

% (5) 回归系数谱
betaX = BETA(2:end);
f5 = figure('Color','w'); plot(wavenumbers, betaX, 'LineWidth',1.4); grid on;
xlabel('Wavenumber / cm^{-1}'); ylabel('Regression Coefficients'); title('Regression coefficient spectrum');

% (6) VIP
f6 = figure('Color','w'); plot(wavenumbers, vip, 'LineWidth',1.4); hold on;
yline(1,'r--'); grid on;
xlabel('Wavenumber / cm^{-1}'); ylabel('VIP');

% 保存图片
saveas(f1, fullfile(out_dir,'plsr_rmsecv_vs_lv.png'));
saveas(f2, fullfile(out_dir,'plsr_y_cum_explained.png'));
saveas(f3, fullfile(out_dir,'plsr_actual_vs_pred.png'));
saveas(f4, fullfile(out_dir,'plsr_residuals_vs_fitted.png'));
saveas(f5, fullfile(out_dir,'plsr_regression_coeffs.png'));
saveas(f6, fullfile(out_dir,'plsr_vip.png'));

%% ===== 6) 保存建模结果 =====
results.lvOpt   = lvOpt;
results.rmsec   = rmsec;
results.R2      = R2;
results.rmseCV_curve = rmseCV_curve;
results.rmseCV_opt   = rmseCV_opt;
results.PCTVAR  = PCTVAR;
results.beta    = betaX(:);
results.vip     = vip(:);
results.ids     = ids;
results.muX     = muX;
results.muy     = muy;
results.kfold   = kfold;
results.use1SE  = use1SE;

save(fullfile(out_dir,'plsr_results.mat'), 'results', 'X', 'y', 'wavenumbers', '-v7.3');
fprintf('✅ 建模完成，结果已保存到：%s\n', out_dir);

end

%% ======= 辅助函数：如需现场SG =======
function y_s = maybe_sg(y, wl, win, poly)
    if mod(win,2)==0, win = win+1; end
    if exist('sg_smooth.m','file')==2
        dx = mean(diff(wl));
        y_s = sg_smooth(y, win, poly, 0, dx);
    else
        y_s = sgolayfilt(y, poly, win);
    end
end

%% ======= 辅助函数：K折CV选择LV（含1SE规则） =======
function [lvOpt, rmseCV_curve, rmse_opt] = select_lv_by_cv(Xc, yc, kfold, maxLV, use1SE)
    cvp = cvpartition(size(Xc,1),'KFold',kfold);
    rmsecv = nan(maxLV,1);

    for lv = 1:maxLV
        yhat = nan(size(yc));
        for k = 1:cvp.NumTestSets
            tr = training(cvp,k); te = test(cvp,k);
            [~, ~, ~, ~, BETA] = plsregress(Xc(tr,:), yc(tr,:), lv);
            yhat(te) = [ones(sum(te),1) Xc(te,:)]*BETA;
        end
        rmsecv(lv) = sqrt(mean((yc - yhat).^2));
    end

    [rmseMin, lvMin] = min(rmsecv);

    if use1SE
        % 估计每个lv的SE
        se = nan(maxLV,1);
        for lv = 1:maxLV
            foldRMSE = zeros(cvp.NumTestSets,1);
            for k = 1:cvp.NumTestSets
                tr = training(cvp,k); te = test(cvp,k);
                [~, ~, ~, ~, BETA] = plsregress(Xc(tr,:), yc(tr,:), lv);
                yk = [ones(sum(te),1) Xc(te,:)]*BETA;
                foldRMSE(k) = sqrt(mean((yc(te) - yk).^2));
            end
            se(lv) = std(foldRMSE)/sqrt(cvp.NumTestSets);
        end
        thr = rmseMin + se(lvMin);
        lvOpt = find(rmsecv <= thr, 1, 'first');
        rmse_opt = rmsecv(lvOpt);
    else
        lvOpt = lvMin;
        rmse_opt = rmseMin;
    end
    rmseCV_curve = rmsecv;
end

%% ======= 辅助函数：VIP =======
function vip = compute_vip(W, pctvarY, y)
% W: [p x A] X权重；pctvarY: 1xA（每个LV对Y解释比例 0~1）；y用于SSY总量
    if isrow(pctvarY), pctvarY = pctvarY(:); end
    [p, A] = size(W);
    SSYtot = sum( (y - mean(y)).^2 );
    SSY = pctvarY(1:A) * SSYtot;
    vip = zeros(p,1);
    for j = 1:p
        s = 0;
        for a = 1:A
            wja = W(j,a); wa2 = sum(W(:,a).^2);
            s = s + SSY(a) * (wja^2 / wa2);
        end
        vip(j) = sqrt( p * s / sum(SSY) );
    end
end

