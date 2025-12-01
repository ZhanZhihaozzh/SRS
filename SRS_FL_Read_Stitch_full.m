%% 根目录子文件夹 -> 各子文件夹平均图 -> 指定网格 + 可选蛇形/顺序拼图
% 使用：改 root_path；可选设定 grid_rows/grid_cols 与 fill_mode
clear; clc; close all;

% ===== 参数区 =====
root_path   = '/Volumes/Public/Zhan Zhihao/20250922 SRS+FL/016S_SRS'; % ← 改成你的根路径
output_path = fullfile(root_path, 'mosaic.tif');  % 输出拼图路径
show_fig    = true;                                % 是否显示结果

% 网格设定：两者都 >0 则按指定网格；若任一为 0 则自动计算（≤3×3）
grid_rows   = 2;    % 例如：1、2、3；0 表示自动 
grid_cols   = 1;    % 例如：1、2、3；0 表示自动

% 填充方式：'col_snake' | 'col' | 'row_snake' | 'row'
fill_mode   = 'col';   % 你的示例（1x2, 2x1, 2x3, 3x2）对应 'col'

% 最大自动网格维度（只在自动计算时生效）
max_rows = 3; max_cols = 3;

% ===== 列出子文件夹 =====
D = dir(root_path);
subdirs = D([D.isdir]);
subdirs = subdirs(~ismember({subdirs.name},{'.','..'}));
subnames = sort_nat({subdirs.name});
subdirs  = subdirs(ismember({subdirs.name}, subnames));

fprintf('在根目录检测到 %d 个子文件夹。\n', numel(subdirs));

% ===== 遍历子文件夹，计算平均图 =====
avg_imgs  = {};
first_cls = ''; H0=[]; W0=[]; C0=[];

for i = 1:numel(subdirs)
    folder_path = fullfile(root_path, subdirs(i).name);
    L = [dir(fullfile(folder_path, '*.tif')); dir(fullfile(folder_path, '*.tiff'))];
    if isempty(L)
        fprintf('[跳过] %s：未找到 tif 文件。\n', subdirs(i).name);
        continue;
    end
    files = sort_nat({L.name});
    files = fullfile(folder_path, files);

    % 读首张建立子文件夹内基准
    I1 = imread(files{1});
    [H, W, C] = size(I1);
    cls = class(I1);

    if isempty(first_cls)
        H0 = H; W0 = W; C0 = C; first_cls = cls; % 全局基准
    end

    % 累加求均值
    acc = zeros(H, W, C, 'double'); cnt = 0;
    for k = 1:numel(files)
        Ik = imread(files{k});
        % 通道对齐到 C
        if size(Ik,3) ~= C
            if size(Ik,3)==1 && C==3
                Ik = repmat(Ik,1,1,3);
            elseif size(Ik,3)==3 && C==1
                Ik = rgb2gray(Ik);
            else
                error('[%s] 第 %d 张图通道与首张不兼容。', subdirs(i).name, k);
            end
        end
        % 尺寸对齐到子文件夹基准
        if any(size(Ik,1:2) ~= [H W])
            Ik = imresize(Ik, [H W], 'nearest');
        end
        acc = acc + double(Ik); cnt = cnt + 1;
    end
    Imean = cast(round(acc / max(1,cnt)), cls);

    % 对齐到全局基准
    if size(Imean,3) ~= C0
        if size(Imean,3)==1 && C0==3, Imean = repmat(Imean,1,1,3);
        elseif size(Imean,3)==3 && C0==1, Imean = rgb2gray(Imean);
        else, error('[%s] 平均图通道与全局基准不兼容。', subdirs(i).name);
        end
    end
    if any(size(Imean,1:2) ~= [H0 W0])
        Imean = imresize(Imean, [H0 W0], 'nearest');
    end
    if ~strcmp(class(Imean), first_cls)
        Imean = cast(Imean, first_cls);
    end

    avg_imgs{end+1} = Imean; %#ok<SAGROW>
    fprintf('  ✓ [%d] %s -> 平均完成（%d 张）\n', numel(avg_imgs), subdirs(i).name, cnt);
end

n = numel(avg_imgs);
assert(n >= 1, '未获得任何有效平均图。');

% ===== 决定网格尺寸 =====
if grid_rows>0 && grid_cols>0
    rows = grid_rows; cols = grid_cols;
else
    % 自动：尽量方正，限制在 max_rows × max_cols
    rows = min(max_rows, ceil(sqrt(n)));
    cols = min(max_cols, ceil(n/rows));
    while rows*cols < n
        if cols < max_cols, cols = cols + 1; else, rows = min(max_rows, rows + 1); end
    end
end

capacity = rows * cols;
if n > capacity
    fprintf('⚠️ 平均图数量 %d 超过网格容量 %d，将只取前 %d 张。\n', n, capacity, capacity);
    n = capacity;
    avg_imgs = avg_imgs(1:n);
end
fprintf('拼图布局：%d 行 × %d 列；填充模式：%s；共 %d 张。\n', rows, cols, fill_mode, n);

% ===== 生成放置顺序（r,c 对序列）=====
order = generate_order(rows, cols, fill_mode);
order = order(1:n, :); % 只取前 n 个位置

% ===== 创建输出画布并放置 =====
H = H0; W = W0; C = C0;
if C==1
    Iout = zeros(H*rows, W*cols, first_cls);
else
    Iout = zeros(H*rows, W*cols, C, first_cls);
end

for k = 1:n
    r = order(k,1); c = order(k,2);
    rr = (r-1)*H + (1:H);
    cc = (c-1)*W + (1:W);
    Iout(rr, cc, :) = avg_imgs{k};
end

% ===== 保存与展示 =====
imwrite(Iout, output_path);
fprintf('✅ 拼图完成，输出：%s\n', output_path);

if show_fig
    figure('Color','w'); imshow(Iout,[]); title(sprintf('Mosaic: %d folders -> %dx%d (%s)', n, rows, cols, fill_mode), 'Interpreter','none');
end

% ======= 辅助函数们 =======
function order = generate_order(rows, cols, mode)
    % 返回 [N×2]，每行是 [r c]，给出放置顺序
    switch lower(mode)
        case 'col_snake'
            pairs = [];
            for c = 1:cols
                if mod(c,2)==1, rseq = 1:rows; else, rseq = rows:-1:1; end
                pairs = [pairs; [rseq(:), repmat(c, rows,1)]]; %#ok<AGROW>
            end
        case 'col'
            pairs = [];
            for c = 1:cols
                rseq = 1:rows;
                pairs = [pairs; [rseq(:), repmat(c, rows,1)]]; %#ok<AGROW>
            end
        case 'row_snake'
            pairs = [];
            for r = 1:rows
                if mod(r,2)==1, cseq = 1:cols; else, cseq = cols:-1:1; end
                pairs = [pairs; [repmat(r, cols,1), cseq(:)]]; %#ok<AGROW>
            end
        case 'row'
            pairs = [];
            for r = 1:rows
                cseq = 1:cols;
                pairs = [pairs; [repmat(r, cols,1), cseq(:)]]; %#ok<AGROW>
            end
        otherwise
            error('未知填充模式：%s', mode);
    end
    order = pairs;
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

