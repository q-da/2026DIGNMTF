clear
clc
tic
rng('default')
load COIL100.mat
N=100;%总类数
nk=20;%选取的类数
m1=72;%每类所包含的图片数
[feank,gndnk]=xuancoil100(fea,gnd,N,nk,m1);
fea=im2double(feank);%将数据归一化到0-1之间
fea = NormalizeFea(fea);
gnd=gndnk;%变成1-10，而不是0-9
unignd=unique(gnd);
for i=1:length(unignd)
    gnd(gnd==unignd(i))=i;
end

X=fea';
C=20;
m=1440;
n=1024;
l=60;

lam=[1 100 1000 3000 5000 7000  10000];
KK= [3 4 5 6 7 8 9];
ACC=zeros(7,7);
NMI=ACC;
PUR=ACC;
iter=1;
re=zeros(iter,5);
for i=1:7
    lambda=lam(i);
    for j=1:7
        rng('default')
        K=KK(j);
        for cn=1:iter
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

            [~, W2, ~] = CAN(Xiter, C, K);
            %W=refineW(W2,l,C);%W_{ab}


            A2=diag(sum(W2,2));%D_{ab}
            L2=A2-W2;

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

            [U,V,err]=DIGNMTF(Xiter,P1,P2,para,L2,l);%双边
            H=V;
            Hnew=H(l+1:end,:);
            nClass=C;
            gndnew=gnditer(l+1:end);
            %
            accuracy = eval_clustering_accuracy(Hnew',gndnew,nClass,50);
            re(cn,:)= [accuracy.acc accuracy.nmi accuracy.purity accuracy.mi accuracy.f_val]
        end
        re(cn+1,:)=mean(re);
        RR=re(cn+1,:);
        ACC(i,j)=RR(1)
        NMI(i,j)=RR(2);
        PUR(i,j)=RR(3);
    end
end
save('parcoil100',"ACC","NMI","PUR")
% 生成示例数据（替换为你的7x7矩阵）
data =ACC*100;
% 定义自定义刻度
xTicks = [3, 4, 5, 6, 7, 8, 9];  % K值
yTicks = [1, 1e2, 1e3, 3e3, 5e3, 7e3, 1e4];  % λ值
% 调用可视化函数
visualize_matrix(data, xTicks, yTicks)

% 导出高分辨率 EPS 图片（矢量图）
exportgraphics(gcf, fullfile('paraimage', 'coil100.eps'), 'Resolution', 600, 'ContentType', 'vector');

% 保存为 FIG 格式（矢量图）
saveas(gcf, fullfile('paraimage', 'coil100.fig'));
% imagesc(V)
% colorbar