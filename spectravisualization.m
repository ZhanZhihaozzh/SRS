% 脚本名称：cell_background_analysis.m —— SRS 多通道堆栈的背景区域与细胞区域平均谱计算与对比可视化脚本
% 功能概述：从指定文件夹自动读取保存的切片校正后三维 SRS 堆栈（含 cell_mask），计算并绘制背景平均谱、细胞平均谱以及背景扣除后的细胞平均谱，用于分析微藻样品的 Raman 特征与背景贡献
% 使用算法：三维堆栈重塑为二维矩阵（reshape 将 H×W×Nch 重排为 Npix×Nch）+ 掩膜筛选（基于 cell_mask 提取背景/细胞像素）+ 多像素平均运算（mean 用于背景谱与细胞谱计算）+ 背景谱逐通道减法校正（cell_corrected = cell_spectra - background_spectrum）+ 多图绘制展示光谱差异
% 输入数据：由文件夹自动加载的 MAT 文件（格式：*_cut_corrected_stack.mat），其中包含 stack（H×W×Nch 的 SRS 堆栈）、wavenumbers（波数向量）、cell_mask（细胞像素布尔矩阵）
% 关键参数：folder_path 指定数据路径，stack 中的 num_channels 自动从加载数据推断，bg_mask=~cell_mask 用于背景谱提取，reshape 操作确保谱线提取按像素展开，background_spectrum 作为统一背景基线用于扣除
% 输出内容：命令行报告加载的数据结构，图窗依次输出背景平均谱、细胞平均谱、去背景后的细胞平均谱（均以 Raman Shift 为横轴），用于快速比较背景与细胞的光谱差异及背景贡献程度
% 适用场景：适用于微藻或其他生物样品的 SRS 成像分析，特别是需要比较背景与细胞 Raman 响应、评估背景扣除效果、或为后续定量分析（PLSR、峰拟合、光谱分解等）准备参考谱的工作流程
clear; clc;
%% 读取
% 设置文件名
folder_path = '/Volumes/Public/Zhan Zhihao/20251015 SRS Algae/03PA';
% 自动提取保存名
[~, folder_name] = fileparts(folder_path);
save_name = sprintf('%s_cut_corrected_stack.mat', folder_name);
data = load(fullfile(folder_path, save_name));
stack = data.stack;
wavenumbers = data.wavenumbers;
cell_mask = data.cell_mask;
% 
% % 显示其中一个通道（如第30个）
% figure;
% imshow(stack(:,:,38), []);
% title('1527cm^-^1 Channel 38');
% 
% % 提取并显示单一背景像素的光谱
% x = 100; y = 100;
% spectrum = squeeze(stack(y, x, :));
% figure;
% plot(wavenumbers,spectrum);
% xlabel('Raman Shift (cm^{-1})'); ylabel('SRS Intensity');
% title(sprintf('Spectrum at pixel (%d, %d)', x, y));
% grid on;
% 
% % 提取并显示单一微藻像素的光谱
% x = 100; y = 100;
% spectrum = squeeze(stack(y, x, :));
% figure;
% plot(wavenumbers,spectrum);
% xlabel('Raman Shift (cm^{-1})'); ylabel('SRS Intensity');
% title(sprintf('Spectrum at pixel (%d, %d)', x, y));
% grid on;

%% 可视化背景平均谱
% 求背景区域平均谱线
bg_mask = ~cell_mask;  % 背景mask
% 拉直成二维：[像素数 × 通道数]
[height, width, num_channels] = size(stack);
stack_reshaped = reshape(stack, [], num_channels);  % [H*W, 92]
mask_flat = reshape(bg_mask, [], 1);  % [H*W, 1]
% 找到背景像素
bg_spectra = stack_reshaped(mask_flat, :);  % [N_bg, 92]
background_spectrum = mean(bg_spectra, 1);  % [1 × 92]
% 可视化背景谱
figure;
plot(wavenumbers,background_spectrum, 'LineWidth', 1.8);
xlabel('Raman Shift (cm^{-1})');
ylabel('Intensity');
title('Mean Spectrum of Background');
grid on;
% 
% % 绘制某微藻像素点背景扣除后的谱线
% x = 148; y = 265;  
% corrected_spectrum = squeeze(corrected_stack(y, x, :));
% 
% figure;
% plot(corrected_spectrum, 'LineWidth', 1.5);
% xlabel('Channel');
% ylabel('Background-corrected Intensity');
% title(sprintf('Corrected Spectrum at (%d, %d)', x, y));

%% 可视化微藻所有像素去背景平均之后的平均谱线
% 强制转换为 double 类型（防止整数类型运算错误）
cell_mask_flat = reshape(cell_mask, [], 1)
stack_reshaped = reshape(stack, [], 92)
cell_spectra = stack_reshaped(cell_mask_flat, :)
cell_spectra = double(cell_spectra);
background_spectrum = double(background_spectrum);
% 可视化细胞谱
figure;
cell_mean = mean(cell_spectra,1);
plot(wavenumbers,cell_mean, 'LineWidth', 1.8);
xlabel('Raman Shift (cm^{-1})');
ylabel('Intensity');
title('Mean Spectrum of Cell');
grid on;
% 背景扣除
cell_corrected = cell_spectra - background_spectrum;  % [N_cell × 92]、
%平均
cell_corrected_mean = mean(cell_corrected, 1);
%绘图
figure;
plot(wavenumbers,cell_corrected_mean, 'LineWidth', 1.8);
xlabel('Raman Shift (cm^{-1})');
ylabel('Intensity (Background-subtracted)');
title('Mean Spectrum of Microalgae Cells (Background Subtracted)');
grid on;

