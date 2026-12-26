function F=atom_fit_worker(job)
% Workers receive only fit inputs, never figures or experiment paths.
if ischar(job)
    d=job;
    try
        in=load(fullfile(d,'input.mat'),'jobs');results=cell(size(in.jobs));
        for i=1:numel(in.jobs)
            if isfile(fullfile(d,'cancel')),return;end
            results{i}=atom_fit_worker(in.jobs{i});
        end
        save(fullfile(d,'out.mat'),'results')
    catch err
        problem=err.message;save(fullfile(d,'out.mat'),'problem')
    end
    movefile(fullfile(d,'out.mat'),fullfile(d,'done.mat'));F=[];return
end
if iscell(job)
    F=cell(size(job));
    for i=1:numel(job),F{i}=atom_fit_worker(job{i});end
    return
end
try
    F=fit_atom_count(job.X,job.Y,job.Model,job.Args{:});
catch err
    % One short/invalid live scan must not discard the other datasets.
    if ~isfield(job,'Automatic'),rethrow(err);end
    F=struct('Problem',err.message);return
end
if ~isempty(job.Frame),F.Frame=job.Frame;end
end
