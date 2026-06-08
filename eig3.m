function [eigvec, eigval, eigval_full] = eig3(A, c, isMax, isSym)

if nargin < 2
    c = size(A,1);
    isMax = 1;
    isSym = 1;
elseif c > size(A,1)
    c = size(A,1);
end;

if nargin < 3
    isMax = 1;
    isSym = 1;
end;

if nargin < 4
    isSym = 1;
end;

if isSym == 1
    A = max(A,A');
end;
[v d] = eig(A);
d = diag(d);
[logd,sd]=find(d>0);
d1=d(sd);
v1=v(:,sd);
%d = real(d);
if isMax == 0
    [dd, idx] = sort(d1);
else
    [dd, idx] = sort(d1,'descend');
end

idx1 = idx(1:c);
eigval = d1(idx1);
eigvec = v1(:,idx1);

eigval_full = d1(idx);