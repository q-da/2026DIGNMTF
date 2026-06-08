function [U,V,obj]=DABNMTFMR(X,P1,P2,para,L2,l)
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
% Z1=max(pinv(P1)*X*pinv(S*Z2'*P2'),0);
% Z2=max(pinv(P2)*X'*pinv(S'*Z1'*P1'),0);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%分类%%%%%%%%%%%%%%%%%%%%%%%%%%
%obj(1)=sum(sum((X-P1*Z1*S*Z2'*P2').^2))-lambda1*trace(Z1'*P1'*L1*P1*Z1)+lambda2*trace(Z2'*P2'*L2*P2*Z2);
obj=zeros(maxiter,1);
obj(1)=norm(X-P1*Z1*S*Z2'*P2','fro')+lambda2*trace(Z2'*P2'*L2*P2*Z2);

%辅助函数初始化
PP1=P1'*P1;
PP2=P2'*P2;
PLP2=P2'*L2*P2;
for iter=1:maxiter
    PZ2=P2*Z2;
    PZ2S=P2*Z2*S';
    Z1=Z1.*(P1'*X*PZ2S)./max(PP1*Z1*PZ2S'*PZ2S,eps);
    PZ1=P1*Z1;
    S=S.*(PZ1'*X*PZ2)./max(PZ1'*PZ1*S*PZ2'*PZ2,eps);
    PZ1S=PZ1*S;
    Z2=Z2.*(P2'*X'*PZ1S)./max(PP2*Z2*PZ1S'*PZ1S,eps);
    V=P2*Z2;
    U=P1*Z1;
    

    U=U./(repmat(sum(U,1),d,1));      
    V=V.*(repmat(sum(U,1)',1,n))';

    %obj(iter+1)=sum(sum((X-P1*Z1*S*Z2'*P2').^2))+lambda1*trace(Z1'*P1'*L1*P1*Z1)+lambda2*trace(Z2'*P2'*L2*P2*Z2);
    obj(iter+1)=norm(X-U*S*V','fro')+lambda2*trace(V'*L2*V);
    cost(iter) = abs(obj(iter+1)-obj(iter));
    
    disp(['the ', num2str(iter), ' obj is ', num2str(obj(iter)) , ' cost is ', num2str(cost(iter))]);

end

end   