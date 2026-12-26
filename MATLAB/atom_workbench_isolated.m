function atom_workbench_isolated(varargin)
% Wait for all project windows in the independent Windows launcher.
% This function never shuts down a MATLAB session.
fprintf('Atom Workbench | %s | MATLAB %s | PID %d\n',datestr(now,31),version,feature('getpid'));
if nargin && strcmp(varargin{1},'testauto')
    test_auto_fit()
    return
end
if nargin && strcmp(varargin{1},'selftest')
    W=atom_workbench();
    W.open(varargin{2});W.fit();W.view(1);drawnow
    item=W.result();assert(numel(item.R.ID)==25 && ~isempty(item.Fit))
    W.analysisSites([2 8 17]);W.fit();item=W.result();
    assert(isequal(item.R.ID(:),[2;8;17]) && height(item.Fit.Sites)==3)
    W.atomCount(1,2,3,'sites');W.view(7);assert(height(W.table())==numel(item.R.X))
    W.view(8);t=W.table();assert(~isempty(t) && all(t.TotalShots>=t.SuccessShots))
    W.atomCount([]);W.view(1)
    W.analysisSites([]);item=W.result();assert(numel(item.R.ID)==25)
    close(W.Figure)
    disp('PASS deployed workbench')
    return
end
setappdata(groot,'AtomWorkbenchIsolated',true)
restore=onCleanup(@()rmappdata(groot,'AtomWorkbenchIsolated'));
atom_workbench;
while true
    hosts=findall(groot,'Type','figure','Tag','AtomWorkbenchMain');
    if isempty(hosts),break;end
    waitfor(hosts(1));
end
fprintf('Atom Workbench closed normally | %s\n',datestr(now,31));
end
