% xiter做P，xiter做W，Xiter分解，gnditer
%现在先投影再分类
clear
clc

tic
% load and
load COIL20.mat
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

re=zeros(10,5);

for lambda=100
    for K=4
        for cn=1:1
            clear res
            para.k=C;
            para.maxiter=100;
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



            %[U,V]=ABNMTF(X,P1,P2,para,A2,W2,l);
            % [U,V,err]=DABNMTF(Xiter,P1,P2,para,L2,l);%双边
            [U,V,err]=DABNMTFMR(Xiter,P1,P2,para,L2,l);%双边
            %[U,V,obj]=USV(Xiter,P1,P2,para,L2,l);
            %[U,V,err]=DPABNMTF(X,P1,P2,para,L2,l);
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
Y = tsne(V);                  % 得到的矩阵为Nx2，N为N个样本，Y矩阵为320x2
gscatter(Y(:,1), Y(:,2),gnd);% 若无label输入，则画出的图没有色彩区分
% mac=mean(re);
% macc(la,K1)=mac(1,5);

% figure
% b=bar3(macc);
% for k = 1:length(b)
%     zdata = b(k).ZData;
%     b(k).CData = zdata;
%     b(k).FaceColor = 'interp';
% end
% set(gca,'XTick')
% set(gca,'XTickLabel',{'700','800','900','1000','1100','1200','1300'})
% set(gca,'YTick')
% set(gca,'YTickLabel',{'3','4','5','6','7','8','9'})
%
% ylabel('K','Fontname','Times New Roman','FontSize',14);
% xlabel('lambda','Fontname','Times New Roman','FontSize',14);
% zlabel('ACC(%)','Fontname','Times New Roman','FontSize',14);
% zlabel('ACC(%)')
% title('COIL20')
% colorbar

toc