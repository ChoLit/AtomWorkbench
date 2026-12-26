function T=atom_detection(F,ids,threshold)
% Integer PyBSI rule: occupied iff count > threshold. Equal-class cost.
assert(ismember(string(F.Model),["doublegaussian","doublepoisson"]) && isfield(F,'BinEdges'),'请先拟合双高斯或双泊松计数直方图。')
q=F.Sites;n=height(q);
if nargin<2,ids=(0:n-1)';end
if nargin<3,threshold=nan(n,1);end
assert(numel(ids)==n && numel(threshold)==n,'点位数不匹配。')
poisson=strcmp(F.Model,'doublepoisson');
a=q.Mu1;b=q.Mu2;s=q.Sigma1;t=q.Sigma2;
valid=q.Status=="ok" & isfinite(a+b+s+t) & a<b & s>0 & t>0;
best=nan(n,1);fp=best;fn=best;
for j=find(valid).'
    if poisson
        crossing=(b(j)-a(j))/log(b(j)/a(j));
    else
        % Continuous Gaussian with half-count continuity correction.
        z=fminbnd(@(v).5*erfc((v-a(j))/(sqrt(2)*s(j)))+.5*erfc((b(j)-v)/(sqrt(2)*t(j))),a(j),b(j));
        crossing=z-.5;
    end
    cand=max(0,min(2147483647,floor(crossing)+(-1:2)));
    [f,g]=errors(cand,j);[~,k]=min(f+g);best(j)=cand(k);
    if isnan(threshold(j)),threshold(j)=best(j);end
    validateattributes(threshold(j),{'numeric'},{'scalar','finite','integer','>=',0,'<=',2147483647})
    [fp(j),fn(j)]=errors(threshold(j),j);
end
threshold(~valid)=NaN;
T=table(ids(:),a,b,s,t,best,threshold(:),fp,fn,1-(fp+fn)/2,q.Weight2,valid,q.Status,...
    'VariableNames',{'ID','Mu0','Mu1','Sigma0','Sigma1','Suggested','Threshold','FalsePositive','FalseNegative','Fidelity','Loading','Valid','Status'});
    function [p0,p1]=errors(v,i)
        if poisson
            p0=gammainc(a(i)*ones(size(v)),v+1,'lower');
            p1=gammainc(b(i)*ones(size(v)),v+1,'upper');
        else
            p0=.5*erfc((v+.5-a(i))/(sqrt(2)*s(i)));
            p1=.5*erfc((b(i)-v-.5)/(sqrt(2)*t(i)));
        end
    end
end
