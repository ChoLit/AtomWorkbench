function [keys,errors]=atom_parameter_keys(q)
% Scalar numeric site results, including the uncertainty columns. RMSE is a metric.
names=q.Properties.VariableNames;
valid=varfun(@(v)isnumeric(v) && isreal(v) && size(v,2)==1,q,'OutputFormat','uniform');
names=names(valid & ~ismember(names,{'N','ID','Site','Trace','FitStale','Status','Quality','Reason'}));
isError=endsWith(names,'SE') & ismember(regexprep(names,'SE$',''),names);
errors=names(isError);base=names(~isError);
order={'Derived','Mu','Sigma','Center','FWHM','Frequency','Tau','RabiFrequency','Phase','Rate','Period',...
    'PiTime','HalfPiTime','Mu1','Mu2','Sigma1','Sigma2','Weight1','Weight2','Amplitude','Offset','R2','RMSE'};
if ismember('Center1',base) || ismember('Amplitude1',base)
    order=[base(startsWith(base,'Center')) base(startsWith(base,'Mu')) base(startsWith(base,'Spacing')) ...
        base(startsWith(base,'FWHM')) base(startsWith(base,'Amplitude')) order];
end
keys=[reshape(intersect(order,base,'stable'),1,[]) reshape(setdiff(base,order,'stable'),1,[]) reshape(errors,1,[])];
end