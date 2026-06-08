% xiter做P，xiter做W，Xiter分解，gnditer
%现在先投影再分类
clear
clc

tic
load COIL20.mat
%load COIL100.mat
%load mnist.mat
fea = NormalizeFea(fea); 
X=fea';
C=20; 
m=1440;
n=1024;
l=60;

alpha_search=[1];
K_search = 4;
lambda=1200;

re=zeros(10,5);


for cn=1:1
for alpha=alpha_search
    for K=K_search
        clear res

            para.alpha=alpha;
            para.k=C;
            para.maxiter=100;
            para.alpha0=0;
            para.alpha1=1;
            para.lambda1=1000;
            para.lambda2=lambda;

                [Xiter,gnditer]=randpermData(X,gnd,C,m,l);
                
                P_old2=zeros(l,l);
                
                for ss=1:C                 
                    for cc=1:l          
                        if gnditer(cc,1)==ss 
                            P_old2(cc,ss)=1;
                            %P_old2(ss,cc)=1;
                        end
                    end
                end
                
                I_S=eye(m-l);      
                P2=zeros(m,m);
                P2(1:l,1:l)=P_old2;
                P2(l+1:end,l+1:end)=I_S;

                
                [~, W2, ~] = CAN(Xiter, C, K);

                A2=diag(sum(W2,2));%D_{ab}
                L2=A2-W2;
                
                [Xiter1,gnditer1]=randpermData1(fea,gnd,C,m,l);                
                
 %P_old=zeros(l,C);原来1024*1440时的样本矩阵，现在是1440 *1024的样本矩阵
 P_old1=zeros(l,l);
for cc=1:l                  
    for  ss=1:C        
        % if gnditer(cc,1)==ss && (cc < C || cc==C) 第一次运
        %     %P_old(cc,ss)=1;
        %     P_old1(cc,ss:ss+2)=1;
        % elseif gnditer(cc,1)==ss
        %      P_old1(cc,ss)=1;
        if gnditer(cc,1)==ss 
             P_old1(cc,ss)=1;
             %P_old1(ss,cc)=1/2;
        end
    end
end

I_S=eye(n-l);      
%P=zeros(m,m-l+C);%n=1440
P1=zeros(n,n);
P1(1:l,1:l)=P_old1;
P1(l+1:end,l+1:end)=I_S;
                

               [U,V,obj,Z2]=DABNMTFP(X,P1,P2,para,L2,l);
                %[U,V,err]=DPABNMTF(Xiter,P1,P2,para,L2,l);%双边
                H=V;
                Hnew=H;
                nClass=C;
                gndnew=gnditer;
                % 
                accuracy = eval_clustering_accuracy(Hnew',gndnew,nClass,50);
                re(cn,:)= [accuracy.mi accuracy.purity accuracy.nmi accuracy.f_val accuracy.acc]
               
    end
end
end
Y = tsne(V);                  % 得到的矩阵为Nx2，N为N个样本，Y矩阵为320x2
gscatter(Y(:,1), Y(:,2),gnd);% 若无label输入，则画出的图没有色彩区分
toc