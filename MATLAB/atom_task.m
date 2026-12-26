function out=atom_task(cmd,task)
% Async fitting. Use a batch MATLAB process on releases without backgroundPool.
out=[];
switch cmd
    case {'start','process'}
        jobs=task;
        if strcmp(cmd,'start') && exist('backgroundPool','builtin')
            out=struct('future',parfeval(backgroundPool,@atom_fit_worker,1,jobs));
            return
        end
        d=tempname;mkdir(d);save(fullfile(d,'input.mat'),'jobs')
        q=@(s)strrep(s,'''','''''');
        run=sprintf('addpath(''%s'');atom_fit_worker(''%s'')',q(fileparts(mfilename('fullpath'))),q(d));
        args={fullfile(matlabroot,'bin','matlab'),'-batch',run};
        if ispc,args{1}=[args{1} '.exe'];args=[args(1) {'-wait','-noFigureWindows'} args(2:end)];end
        builder=java.lang.ProcessBuilder(args);builder.redirectErrorStream(true);
        builder.redirectOutput(java.io.File(fullfile(d,'worker.log')));
        out=struct('proc',builder.start(),'dir',d);
    case 'poll'
        if isfield(task,'future')
            if strcmp(task.future.State,'finished'),out=fetchOutputs(task.future);end
        elseif isfile(fullfile(task.dir,'done.mat'))
            data=load(fullfile(task.dir,'done.mat'));
            if isfield(data,'problem'),error('%s',data.problem);end
            out=data.results;
        elseif ~task.proc.isAlive()
            error('后台 MATLAB 未能返回结果，请检查许可或改用前台拟合。')
        end
    case 'cancel'
        if isfield(task,'future'),cancel(task.future);return;end
        if task.proc.isAlive()
            fid=fopen(fullfile(task.dir,'cancel'),'w');if fid>=0,fclose(fid);end
            task.proc.destroy();
        end
        % Only remove the temporary files created for this job.
        for name={'input.mat','done.mat','out.mat','worker.log','cancel'}
            path=fullfile(task.dir,name{1});if isfile(path),try,delete(path);catch,end,end
        end
        try,rmdir(task.dir);catch,end
end
end
