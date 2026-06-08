%Semi-supervised Non-negative Matrix Tri-Factorization with Dual-enhanced Identification and Rank-constrained Graph Regularization
%author: Kun Liang,Juan Zhang
clear
clc
% load and
load COIL20.mat
rng('default')
%load COIL100.mat
%load mnist.mat
fea = NormalizeFea(fea);
X=fea';
C=20;
m=1440;
n=1024;
l=60;

lambda=[0 10 100 500 1000 5000 10000];
K= [3 4 5 6 7 8 9];
macc=zeros(7,7);
iter=10;
re=zeros(iter,5);

for lambda=3000
    for K=4
        for cn=1:iter
            clear res
            para.k=C;
            para.maxiter=200;
            para.alpha0=0;
            para.alpha1=1;
            para.lambda2=lambda;

            [Xiter,gnditer]=randpermData(X,gnd,C,m,l);

            P_old2=zeros(l,C);
            for ss=1:C
                for cc=1:l
                    if gnditer(cc,1)==ss
                        P_old2(cc,ss)=1;
                    end
                end
            end
            I_S=eye(m-l);
            P2=zeros(m,m-l+C);
            P2(1:l,1:C)=P_old2;
            P2(l+1:end,C+1:end)=I_S;

            % P2(end-l+1:end,end-C+1:end)=P_old2;%把最后一个区域也变成块
            % PI=P_old2*P_old2';%对应的权重放大成1

            [~, W2, ~] = CAN(Xiter, C, K);
            W=refineW(W2,l,C);%W_{ab}


            A2=diag(sum(W,2));%D_{ab}
            L2=A2-W;

            [Xiter1,gnditer1]=randpermData1(fea,gnd,C,m,l);

            %P_old=zeros(l,C);原来1024*1440时的样本矩阵，现在是1440 *1024的样本矩阵
            P_old1=zeros(l,C);
            for ss=1:C
                for cc=1:l
                    if gnditer(cc,1)==ss
                        %P_old(cc,ss)=1;
                        P_old1(cc,ss)=1;
                    end
                end
            end

            I_S=eye(n-l);
            %P=zeros(m,m-l+C);%n=1440
            P1=zeros(n,n-l+C);
            P1(1:l,1:C)=P_old1;
            P1(l+1:end,C+1:end)=I_S;



            %[U,V]=ABNMTF(X,P1,P2,para,A2,W2,l);
            % [U,V,err]=DIGNMTF(Xiter,P1,P2,para,L2,l);%双边
            [U,V,S,Z1,Z2,obj]=DIGNMTF1(Xiter,P1,P2,para,L2,l);
            % [U,V,err]=DABNMTFMR(Xiter,P1,P2,para,L2,l);%双边

            H=V;
            Hnew=H(l+1:end,:);
            nClass=C;
            gndnew=gnditer(l+1:end);
            %
            accuracy = eval_clustering_accuracy(Hnew',gndnew,nClass,50);
            re(cn,:)= [accuracy.mi accuracy.purity accuracy.nmi accuracy.f_val accuracy.acc]
        end
    end
end
re(cn+1,:)=mean(re)
RR=re(cn+1,:);
T=toc
% 定义标题和数据
result=[RR,T,para.maxiter,lambda,K];
title = {'data', 'meanACC', 'meanNMI', 'meanPUR', 'meanmi','meanfval', 'time', 'maxiter','lambda','K'};
datasets = {'coil20', result}; % 示例数据

% % 写入标题
% writecell(title, "data.xlsx", "Sheet", 1, "Range", "A1");
% % 写入标题
% writecell({"err"}, "data.xlsx", "Sheet", 2, "Range", "A1");

% 动态写入每个数据集
datasetName = datasets{1};
result = datasets{2};
% 获取当前最后一行
lastRow = size(readmatrix("data.xlsx", "Range", "A:A"), 1);
startRow = lastRow + 1;


% 写入数据集名称和结果
writematrix(datasetName, "data.xlsx", "Sheet", 1, "Range", "A" + string(startRow));
if ~isempty(result)
    writematrix(result, "data.xlsx", "Sheet", 1, "Range", "B" + string(startRow));
end
 % 写入 err 列向量到新工作表
 % 创建新的工作表
 sheetName = ['Sheet' num2str(2)]; % 工作表名称
 writematrix(obj, "data.xlsx", "Sheet", sheetName, "Range", "A"+string(startRow));
readmatrix("data.xlsx")%读文件
figure('Units', 'inches', 'Position', [0 0 6 5]); % 设置6x5英寸画布

% 执行 t-SNE 降维
Y = tsne(V, 'Perplexity', 30); % 调整关键参数

% 创建颜色映射 (使用SCI期刊友好的颜色方案) 
colors1=jet(length(gnditer(l+1:end)));%生成连续颜色影射% 或使用 jet,parula
[id,idx]=unique(gnditer(l+1:end));
colors=colors1(idx,:);%提取截断的颜色映射进而达到区分的效果
% 增强版散点图绘制
h = gscatter(Y(:,1), Y(:,2), gnditer, colors, 'o', 8, 'filled'); % 增大标记尺寸
set(h, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5); % 添加黑色边框

% 设置坐标轴和字体
ax = gca;
ax.FontName = 'Arial'; % SCI推荐字体
ax.FontSize = 11;      % 正文字号
ax.LineWidth = 1.2;    % 坐标轴线宽
ax.Box = 'on';         % 显示边框
grid off;              % 关闭网格

% % 添加坐标轴标签
% xlabel('t-SNE Dimension 1', 'FontSize', 12, 'FontWeight', 'bold');
% ylabel('t-SNE Dimension 2', 'FontSize', 12, 'FontWeight', 'bold');

% 优化图例
legend('Location', 'bestoutside', 'FontSize', 8, 'Box', 'off');
legend('AutoUpdate', 'off'); % 防止后续操作影响图例

% 添加标题 (可选)
% title('t-SNE Visualization of Feature Space', 'FontSize', 13);

% 设置等比例坐标轴
axis equal;

% 确保 image 文件夹存在
if ~exist('image', 'dir')
    mkdir('image');
end
 
% 导出高分辨率 EPS 图片（矢量图）
exportgraphics(gcf, fullfile('image', 'DIGNMTF_coil20.eps'), 'Resolution', 600, 'ContentType', 'vector');
 
% 保存为 FIG 格式（矢量图）
saveas(gcf, fullfile('image', 'DIGNMTF_coil20.fig'));
% imagesc(V)
% colorbar
