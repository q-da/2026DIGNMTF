%Semi-supervised Non-negative Matrix Tri-Factorization with Dual-enhanced Identification and Rank-constrained Graph Regularization
%author: Kun Liang,Juan Zhang
function [U,V,S,Z1,Z2,obj]=DABNMTF1(X,P1,P2,para,L2,l)
% X in d \times N

k=para.k;
maxiter=para.maxiter;
alpha1=para.alpha1;
alpha0=para.alpha0;
lambda2=para.lambda2;

d=size(X,1);%1024
n=size(X,2);%1440

% init
%V=rand(k,n);
Z1 = abs(randn(d+k-l,k));%984 * 20
Z2 = abs(randn(n+k-l, k));%1400 *20
%S = rand(k, k);
S = eye(k);
V=P2*Z2;%1440 *1400 1400 * 20
U=P1*Z1;%1024 *984  984 * 20
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%先投影%%%%%%%%%%%%%%%5%%%%%%%%%%%%
% alpha=opt.alpha;
% alpha1=opt.alpha1;
% [m,n]=size(X);
% U=abs(rand(m,C));%1440*20 P2*Z2
% V=abs(rand(C,n));%20*1024 z1'*P1' X=UV
%X=1024*1440
obj0=0;

% Z1=max(pinv(P1)*X*pinv(S*Z2'*P2'),0);
% Z2=max(pinv(P2)*X'*pinv(S'*Z1'*P1'),0);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%分类%%%%%%%%%%%%%%%%%%%%%%%%%%
%obj(1)=sum(sum((X-P1*Z1*S*Z2'*P2').^2))-lambda1*trace(Z1'*P1'*L1*P1*Z1)+lambda2*trace(Z2'*P2'*L2*P2*Z2);
obj=zeros(maxiter,1);
V=P2*Z2;
U=P1*Z1;
obj(1)=norm(X-U*S*V','fro')+lambda2*trace(V'*L2*V);
%辅助函数初始化
S0=S;
Z10=Z1;
Z20=Z2;
PP1=P1'*P1;
PP2=P2'*P2;
PLP2=P2'*L2*P2;
npp1=norm(PP1,'fro');
npp2=norm(PP2,'fro');
nplp2=norm(PLP2,'fro');
for iter=1:maxiter
    %更新辅助函数
    YS =S+(alpha0-1)/alpha1*(S-S0);
    YZ1=Z1+(alpha0-1)/alpha1*(Z1-Z10);
    YZ2=Z2+(alpha0-1)/alpha1*(Z2-Z20);
    S0=S;
    Z10=Z1;
    Z20=Z2;

    %lichi系数
    PZ1=U;
    PZ2=V;
    PPZZ1=PZ1'*PZ1;
    PPZZ2=PZ2'*PZ2;
    Ls=norm(PPZZ1,'fro')*norm(PPZZ2,'fro');
    %Lz1=norm(P1'*P1,2)*norm(S*Z2'*P2'*P2*Z2*S')+lambda1*norm(P1'*L1*P1,2);
    Lz1=npp1*norm(S*PPZZ2*S','fro');%不考虑L1
    Lz2=npp2*norm(S'*PPZZ1*S,'fro')+lambda2*nplp2;

    % Ls=norm(Z1'*P1'*P1*Z1,2)*norm(Z2'*P2'*P2*Z2,2);
    % %Lz1=norm(P1'*P1,2)*norm(S*Z2'*P2'*P2*Z2*S')+lambda1*norm(P1'*L1*P1,2);
    % Lz1=norm(P1'*P1,2)*norm(S*Z2'*P2'*P2*Z2*S',2);%不考虑L1
    % Lz2=norm(P2'*P2,2)*norm(S'*Z1'*P1'*P1*Z1*S,2)+lambda2*norm(P2'*L2*P2,2);

    %更新迭代矩阵
    PZS1=PZ1*YS;
    S=YS-1/Ls*(PZ1'*PZS1*(PZ2'*PZ2)-PZS1'*X*PZ2);%用已更新的YS
    %Z1 = YZ1-1/Lz1*(P1'*P1*YZ1*S*Z2'*P2'*P2*Z2*S'-P1'*X*P2*Z2*S'+lambda1*P1'*L1*P1*YZ1);
    PZ2S=PZ2*S';
    Z1 = YZ1-1/Lz1*(PP1*YZ1*(PZ2S'*PZ2S)-P1'*X*PZ2S);%不考虑L1
    Z1S=Z1*S;
    P1Z1S=P1*Z1S;
    Z2 = YZ2-1/Lz2*(PP2*YZ2*(P1Z1S'*P1Z1S)-P2'*X'*P1Z1S+lambda2*PLP2*YZ2);

    V=P2*Z2;
    U=P1*Z1;
    alpha0=alpha1;
    alpha1=(1+sqrt(4*alpha0^2+1))/2;


    % U=U./(repmat(sum(U,1),d,1));
    % V=V.*(repmat(sum(U,1)',1,n))';

    %obj(iter+1)=sum(sum((X-P1*Z1*S*Z2'*P2').^2))+lambda1*trace(Z1'*P1'*L1*P1*Z1)+lambda2*trace(Z2'*P2'*L2*P2*Z2);
    obj(iter+1)=norm(X-U*S*V','fro')+lambda2*trace(V'*L2*V);
    % cost(iter) = abs(obj(iter+1)-obj(iter));

    disp(['the ', num2str(iter), ' obj is ', num2str(obj(iter))]);

end

end