function visualize_matrix(matrix, xTicks, yTicks)
    % % 输入检查
    % if ~isequal(size(matrix), [7,7])
    %     error('输入必须是7x7矩阵');
    % end
    if nargin < 2 || numel(xTicks) ~= 7
        xTicks = 1:7; % 默认x轴刻度
    end
    if nargin < 3 || numel(yTicks) ~= 7
        yTicks = 1:7; % 默认y轴刻度
    end

    % 创建专业科学绘图
    fig = figure('Color', 'white', 'Units', 'inches', 'Position', [0 0 6 5]);
    ax = axes('Parent', fig, 'FontSize', 11, 'FontName', 'Arial');
    
    % 使用parula配色
    cmap = parula(256);
    
    % 创建热图
    imagesc(matrix);
    colormap(cmap);
    cb = colorbar;
    
    % 为y轴创建科学计数法标签
    yLabels = cell(size(yTicks));
    for i = 1:7
        val = yTicks(i);
        exponent = floor(log10(val));  % 获取指数部分
        coefficient = round(val/(10^exponent));  % 获取系数部分
        
        % 特殊处理1的情况（避免显示1×10^0）
        if exponent == 0
            yLabels{i} = sprintf('%d', coefficient);
        else
            yLabels{i} = sprintf('%d\\times10^{%d}', coefficient, exponent);
        end
    end
    
    % 设置自定义坐标轴刻度
    set(ax, 'XTick', 1:7, 'YTick', 1:7, ...          % 刻度位置保持1-7
            'XTickLabel', arrayfun(@num2str, xTicks, 'UniformOutput', false), ...
            'YTickLabel', yLabels, ...
            'XAxisLocation', 'top', 'TickDir', 'out', ...
            'TickLabelInterpreter', 'tex'); % 启用TeX解释器
    
    % 设置轴标签
    xlabel('K', 'FontSize', 12);
    ylabel('\lambda', 'FontSize', 12);
    % ylabel('\lambda', 'FontSize', 12, 'FontWeight', 'bold');
    % title('ACC', 'FontSize', 14);
    
    % 在单元格中显示数值
    for i = 1:7
        for j = 1:7
            % 计算文字颜色
            normVal = (matrix(i,j) - min(matrix(:))) / (max(matrix(:)) - min(matrix(:)));
            colorIdx = round(normVal*255) + 1;
            bgColor = cmap(max(1, min(256, colorIdx)), :);
            textColor = [1 1 1]*(mean(bgColor) < 0.5);
            
            % 智能数值格式化
            val = matrix(i,j);
            if abs(val) > 1000
                str = sprintf('%.2e', val);
            elseif abs(val) < 0.01
                str = sprintf('%.1e', val);
            else
                str = sprintf('%.2f', val);
            end
            
            % 添加文字
            text(j, i, str, ...
                 'HorizontalAlignment', 'center', ...
                 'FontSize', 9, ...
                 'FontName', 'Consolas', ...
                 'Color', textColor);
        end
    end
    
    % 设置颜色条
    % cb.Label.String = 'Value';
    cb.Label.FontSize = 11;
    cb.TickDirection = 'out';
    
    % 美化设置
    grid on;
    ax.GridColor = [0.3 0.3 0.3];
    ax.GridAlpha = 0.3;
    axis equal tight;
    
    % 优化布局
    set(ax, 'Layer', 'top') % 将网格置于顶层
end