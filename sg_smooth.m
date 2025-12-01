function [y_out, h] = sg_smooth(y, window_len, poly_order, deriv_order, delta)
%SG_SMOOTH  Savitzky–Golay 平滑/求导 (无需工具箱)
%   y_out = sg_smooth(y, window_len, poly_order)           % 平滑
%   y_out = sg_smooth(y, window_len, poly_order, d, delta) % d 阶导数
%   [y_out, h] = ...  返回卷积系数 h（长度 = window_len）

    % ---- 参数默认值 ----
    if nargin < 4 || isempty(deriv_order), deriv_order = 0; end
    if nargin < 5 || isempty(delta),       delta = 1;       end

    % ---- 基本检查 ----
    if ~isvector(y), error('输入 y 必须是一维向量'); end
    y = y(:);  % 列向量
    if mod(window_len,2) ~= 1, error('window_len 必须为奇数'); end
    if poly_order >= window_len, error('poly_order 必须小于 window_len'); end
    if deriv_order < 0 || deriv_order ~= floor(deriv_order)
        error('deriv_order 必须为非负整数');
    end

    half = (window_len - 1)/2;
    k = (-half:half)';                          % 窗口内相对坐标
    A = zeros(window_len, poly_order+1);
    for j = 0:poly_order
        A(:, j+1) = k.^j;
    end

    ATA_inv_AT = (A' * A) \ A';                 % 快速 pinv
    e = zeros(poly_order+1,1); e(deriv_order+1) = 1;
    h = (e' * ATA_inv_AT) * factorial(deriv_order) / (delta^deriv_order);
    h = h(:);

    % 边界镜像 + 卷积
    y_pad = [ flipud(y(2:half+1)); y; flipud(y(end-half:end-1)) ];
    y_out = conv(y_pad, h, 'valid');

    % 若输入是行向量，按行返回
    % （注意：这里根据输入形状决定返回）
    % 若你总是希望返回行向量，可改为：y_out = y_out.';
    % 这里我们保留与输入一致的行为。
    % 但在你的脚本里你用了转置，因此默认以列->行处理：
    % X(i,:) = sg_smooth(...).';
end