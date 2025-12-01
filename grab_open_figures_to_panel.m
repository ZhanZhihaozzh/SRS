function grab_open_figures_to_panel()
    fontName='Helvetica'; titleSize=9; labelSize=10; superSize=12; dpi=600;
    superTitle='PLSR 光谱定量分析结果';
    titles = {'交叉验证误差 vs 潜变量数','Y 的累计解释方差','实际值 vs 预测值', ...
              '残差 vs 拟合值','PLSR 回归系数谱','VIP（变量重要性）'};
    letters={'(a)','(b)','(c)','(d)','(e)','(f)'};

    figs = findall(0,'Type','figure');
    assert(numel(figs)>=6,'需要至少 6 个已打开的图窗口');
    figs = flipud(sortrows([[figs(:).Number].', figs(:)], 1)); % 按窗口编号排序
    imgs = cell(1,6);
    for i=1:6
        f = figs(i,2);
        figure(f); drawnow;
        fr = getframe(f);
        imgs{i} = fr.cdata;
    end

    % 画布+排版
    fig = figure('Color','w','Units','inches','Position',[1 1 12 8]);
    t = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
    title(t, superTitle, 'FontName',fontName,'FontSize',superSize,'FontWeight','bold');

    for i=1:6
        ax = nexttile(t,i);
        image(imgs{i}); axis image off
        text(ax,0.02,0.98,letters{i},'Units','normalized','HA','left','VA','top', ...
            'FontName',fontName,'FontSize',labelSize,'FontWeight','bold');
        text(ax,0.5,0.02,titles{i},'Units','normalized','HA','center','VA','bottom', ...
            'FontName',fontName,'FontSize',titleSize,'FontWeight','bold');
    end

    exportgraphics(fig, 'PLSR_panel.png', 'Resolution', dpi, 'BackgroundColor','white');
    exportgraphics(fig, 'PLSR_panel.tif', 'Resolution', dpi, 'BackgroundColor','white');
    print(fig, 'PLSR_panel.eps', '-depsc', sprintf('-r%d', dpi));
    disp('✅ 已从打开的窗口抓取并导出 PLSR_panel.*');
end