% ===== 根目录 (包含3×3扫描的9个子文件夹) =====
root_path = '/Volumes/Public/Zhan Zhihao/20250903 SRS+FL/004S_SRS';  % ← 改成你的根路径

% 获取根目录名称，以用于最终拼接图像的标题和文件命名
[root_parent, folderName] = fileparts(root_path);

% 创建一个 cell 数组用于存储9张平均图像
averageImages = cell(1, 9);

%% Part 1: 读取每个子文件夹的图像并计算平均图像
for i = 0:8
    folderPath = fullfile(root_path, num2str(i));       % 子文件夹路径，例如 ".../root_path/0"
    filePattern = fullfile(folderPath, '*.tif');       
    % 列出该子文件夹下所有 .tif 文件（假定为0.tif到91.tif共92张）
    tifFiles = dir(filePattern);
    if numel(tifFiles) < 1
        warning('子文件夹 %d 中未找到 TIFF 图像文件！', i);
        continue;
    end
    
    % 读取第一张图像，初始化累加数组
    firstImage = imread(fullfile(folderPath, tifFiles(1).name));
    sumImage = double(firstImage);
    
    % 累加剩余的图像
    for k = 2:numel(tifFiles)
        img = imread(fullfile(folderPath, tifFiles(k).name));
        sumImage = sumImage + double(img);
    end
    
    % 计算平均图像
    avgImage = sumImage / numel(tifFiles);
    
    % 将平均图像转换回原来的数据类型
    if isinteger(firstImage)
        avgImage = cast(avgImage, 'like', firstImage);
    else
        % 若原图像为浮点类型，确保 avgImage 在 [0,1] 或适当范围内
        avgImage = mat2gray(avgImage);
    end
    
    % 将平均图像保存为 .tif 文件，文件名为 "Average.tif"，保存在当前子文件夹下
    imwrite(avgImage, fullfile(folderPath, 'Average.tif'));
    fprintf('子文件夹 %d 平均图像已保存: %s\n', i, fullfile(folderPath, 'Average.tif'));
    
    % 存储平均图像以备后续拼接使用
    averageImages{i+1} = avgImage;
end

%% Part 2: 将9张平均图像按指定顺序拼接并显示/保存
% 如果存在任何平均图像未计算成功，则跳过拼接
if any(cellfun(@isempty, averageImages))
    error('有平均图像缺失，拼接终止。请检查各子文件夹的图像读取是否成功。');
end

% 假设所有平均图像尺寸相同，获取单张图像的大小
[imgH, imgW, numChannels] = size(averageImages{1});

% 创建一个新的图像矩阵来容纳拼接后的大图 
stitchedImage = zeros(imgH * 3, imgW * 3, numChannels, 'like', averageImages{1});

% 定义拼接顺序矩阵，对应各子文件夹编号在拼接图像中的位置
arrangement = [0 5 6;
               1 4 7;
               2 3 8];

% 根据 arrangement 顺序，将每张平均图像放入拼接图像矩阵的正确位置
for r = 1:3
    for c = 1:3
        idx = arrangement(r, c);               % 当前网格应放置的子文件夹编号
        tileImage = averageImages{idx + 1};    % 取出对应的平均图像
        % 计算该图像在拼接图像中的放置坐标区域
        yStart = (r-1) * imgH + 1;
        yEnd   = r * imgH;
        xStart = (c-1) * imgW + 1;
        xEnd   = c * imgW;
        % 将图像块放置到拼接图像中
        stitchedImage(yStart:yEnd, xStart:xEnd, :) = tileImage;
    end
end

% === 显示拼接后的完整图像 ===
figure;
imshow(stitchedImage);
title(folderName, 'Interpreter', 'none');

% === 输出文件名 ===
tifName = [folderName '_Packed.tif'];
jpgName = [folderName '_Packed.jpg'];
tifPath = fullfile(root_parent, tifName);
jpgPath = fullfile(root_parent, jpgName);

% === 保存无损存档版（TIFF） ===
% 保持原数据类型；若需要压缩可改 'Compression','deflate'
imwrite(stitchedImage, tifPath, 'tif', 'Compression', 'none');
fprintf('拼接预览图已保存 (TIFF): %s\n', tifPath);

% === 保存预览分享版（JPEG） ===
% JPEG 需要 8/16 位整型；一般保存为 uint8 最稳妥
if isfloat(stitchedImage)
    jpgImage = im2uint8(mat2gray(stitchedImage));  % 归一化到[0,1]再转uint8
elseif isa(stitchedImage,'uint16')
    % 若你更想保留动态范围，也可以先缩放到uint8
    jpgImage = im2uint8(double(stitchedImage) / double(intmax('uint16')));
else
    jpgImage = stitchedImage;  % 已经是uint8则直接用
end

% 质量参数可调（1-100），默认75；建议 95 兼顾体积与观感
imwrite(jpgImage, jpgPath, 'jpg', 'Quality', 95);
fprintf('拼接预览图已保存 (JPEG): %s\n', jpgPath);