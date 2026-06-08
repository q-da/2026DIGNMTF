clc;clear;
titlename={'COIL20','COIL100','PIE','ORL','GT','UMIST','FERET','YALE'};
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%err%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 设置SCI期刊要求的图形参数
set(0, 'DefaultAxesFontName', 'Times New Roman'); % 使用期刊推荐字体
set(0, 'DefaultTextFontName', 'Times New Roman');
set(0, 'DefaultAxesFontSize', 10); % 标准字号
set(0, 'DefaultTextFontSize', 10);

% 预定义科学绘图颜色方案（区分度高）
colors = [
    0.30 0.75 0.93;   % 青色
    0.00 0.45 0.74;   % 蓝色
    0.85 0.33 0.10;   % 橙色
    0.93 0.69 0.13;   % 黄色
    0.49 0.18 0.56;   % 紫色
    0.47 0.67 0.19;   % 绿色
    0.64 0.08 0.18;   % 红色
    0.00 0.00 0.00;   % 黑色
    0.50 0.50 0.50;   % 灰色
    0.75 0.75 0.00;   % 橄榄色
    1.00 0.00 1.00    % 品红
];
% 线型和标记组合（确保黑白打印可区分）
markers = {'o', 's', 'd', '^', 'v', '>', '<', 'p', 'h', '*', '+'};
load("ERR.mat")
num2=ERR;
for i = 1:8
    figure('Units', 'inches', 'Position', [0 0 6 4]); % 6x4英寸期刊标准尺寸
    semilogy(num2(:,i),'-','Color',colors(2,:),'Marker',markers{3},'MarkerIndices', 1:20:size(num2, 1),'LineWidth',1.5);
    % 坐标轴和标签设置
    title(['Objective Function Error on ', titlename{i}], 'FontWeight', 'normal')
    ylabel('Error Value (log scale)');
    xlabel('Iteration Number');
    % ylim([1, 4e5]);
    grid on;
    % 导出高分辨率 EPS 图片（矢量图）
    % 确保文件夹存在
    % 明确指定目标路径（示例为当前目录下的conver文件夹）
    folderPath = 'conver';

    % 检查并创建
    if ~isfolder(folderPath) % MATLAB R2017b+ 推荐使用 isfolder
        mkdir(folderPath);
        disp(['创建文件夹: ' folderPath]);
    else
        disp(['文件夹已存在: ' folderPath]);
    end
    exportgraphics(gcf, fullfile('conver', [titlename{i},'.eps']), 'Resolution', 600, 'ContentType', 'vector');

    % 保存为 FIG 格式（矢量图）
    saveas(gcf, fullfile('conver', [titlename{i},'.fig']));
    close(gcf)
end