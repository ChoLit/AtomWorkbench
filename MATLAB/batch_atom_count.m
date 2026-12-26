function [R, vars] = batch_atom_count(folder, varargin)
%BATCH_ATOM_COUNT 批量读取实验数据或按变量分组的图像。
%   R = batch_atom_count() 弹窗选择目录和分析方式。
%   R = batch_atom_count(d) 自动选择数据源，普通图像目录弹出标定窗口。
%   R = batch_atom_count(d, 'Source', 'ask') 手动选择来源。
%   R = batch_atom_count(d, 'Cycle', 3, 'FramePair', [1 2]) 比较重排前后。
%   R = batch_atom_count(d, 'Source', 'general', 'Cycle', 3, ...
%       'CalibrationFrame', 1, 'PeakCount', 25) 使用各周期首帧标定。
%   R = batch_atom_count(d, 'Source', 'counts', 'ExportDir', out) 导出新汇总目录。
%   [R, vars] = batch_atom_count(...) 同时返回旧脚本的常用变量。
%
% Cycle 为每个 shot 的帧数。实验留空读配置，普通图像默认 1。
% FramePair 优先使用显式参数，其次读 statistics_frames。未记录的三帧实验默认 [2 3]，
% 通用图像多帧默认 [1 2]。单帧只统计占据与积分。
% Source 可选 ask、auto、occupancy、counts、calibrate、images、
% general、legacy。其余参数按模式传给 atomcounter 或 analyze_image_scan。

R = [];
vars = struct();
if nargin == 0
    folder = "";
end
folder = string(folder);
sourceDefault = "auto";
if strlength(folder) == 0
    chosen = uigetdir(pwd, '选择变量扫描目录、图像文件夹或 PyBSI 实验目录');
    if isequal(chosen, 0)
        return
    end
    folder = string(chosen);
    sourceDefault = "ask";
end
assert(isfolder(folder), 'Scan:Folder', '找不到目录 %s', folder)
[~, attr] = fileattrib(folder);
folder = string(attr.Name);

% 入口只解析共享参数，其余选项交给对应的分析函数检查。
p = inputParser;
p.KeepUnmatched = true;
p.PartialMatching = false;
addParameter(p, 'Source', sourceDefault);
addParameter(p, 'Cycle', []);
addParameter(p, 'FramePair', []);
addParameter(p, 'Plot', true);
addParameter(p, 'ExportDir', "");
parse(p, varargin{:});
opt = p.Results;
source = lower(string(opt.Source));
archive = isExperimentFolder(folder);
if source == "ask"
    source = chooseSource(archive);
    if source == ""
        return
    end
end

extra = p.Unmatched;
general = source == "general" || (~archive && ismember(source, ["auto", "images"]));
if general
    if archive && isfolder(fullfile(folder, "images"))
        folder = fullfile(folder, "images");
    end
    if all(ismember({'Cycle', 'FramePair', 'Plot'}, p.UsingDefaults)) && isempty(fieldnames(extra))
        R = image_scan_dialog(folder);
    else
        if isempty(opt.Cycle)
            opt.Cycle = 1;
        end
        args = optionPairs(extra);
        R = analyze_image_scan(folder, 'Cycle', opt.Cycle, ...
            'FramePair', opt.FramePair, 'Plot', opt.Plot, args{:});
    end
else
    switch source
        case "legacy"
            source = "images";
            extra.Legacy = true;
        case "calibrate"
            source = "counts";
            extra.Threshold = "auto";
            extra.Review = true;
    end
    args = optionPairs(extra);
    R = atomcounter(folder, 'Source', source, 'Cycle', opt.Cycle, ...
        'FramePair', opt.FramePair, 'Plot', opt.Plot, args{:});
end

if isempty(R)
    return
end
R.Xs = R.X;  % 与旧工作区变量 Xs 保持一致
if strlength(string(opt.ExportDir)) > 0
    exportTables(R, string(opt.ExportDir));
end
if nargout > 1
    vars = legacyVariables(R);
end
if nargout == 0
    disp(R.Summary)
    if isfield(R, 'AOD') && ~isempty(R.AOD)
        disp(R.AOD)
    end
    clear R
end
end

function args = optionPairs(options)
    names = fieldnames(options);
    args = reshape([names, struct2cell(options)].', 1, []);
end

function v = legacyVariables(R)
    v.X             = R.X;
    v.Xs            = R.X;
    v.SUBFOLDERLIST = cellstr(R.GroupNames);
    v.L             = numel(R.X);
    v.J0            = [R.Groups.Rows];
    v.ROI           = R.ROI;
    v.WIDTH         = R.Width;
    v.ARRAY_SIZE    = numel(R.ID);
    v.P1            = R.P1;
    v.P2            = R.P2;
    v.P_1_2         = R.P_1_2;

    if isfield(R, 'MeanCount')
        v.MeanCount = R.MeanCount;
        v.CountSEM  = R.CountSEM;
        v.Loading   = R.Loading;
        return
    end

    v.P12_sort   = R.P_1_2;
    v.mv         = R.mv;
    v.err        = R.err;
    v.ProSucc    = R.ProSucc;
    v.FIG_ALL    = R.FIG_ALL;
    v.TRAP_SIZE  = v.ARRAY_SIZE;
    v.THRESHOLD1 = R.Threshold(:, R.FramePair(1)).';
    v.THRESHOLD2 = R.Threshold(:, R.FramePair(2)).';

    % 旧脚本中以下变量只对应最后一组。
    v.IS_0   = R.Groups(end).IS_0;
    v.IS_1   = R.Groups(end).IS_1;
    v.IS_2   = R.Groups(end).IS_2;
    v.IS_1_2 = v.IS_1 .* v.IS_2;
    v.COUNT1 = R.Groups(end).COUNT1;
    v.COUNT2 = R.Groups(end).COUNT2;
end

function tf = isExperimentFolder(folder)
    [parent, name] = fileparts(folder);
    if strcmpi(name, "images") && any(isfile(fullfile(parent, ["experiment.json", "ROI.csv"])))
        folder = parent;
    end

    markers = ["experiment.json", "frames.csv", "occupancy.csv", "roi_counts.csv"];
    tf = any(isfile(fullfile(folder, markers)));
end

function source = chooseSource(isArchive)
    if isArchive
        items = {
            "auto",      '自动选择（占据 → 计数 → TIFF）'
            "occupancy", '读取 occupancy.csv，使用已有 0/1'
            "counts",    '读取 roi_counts.csv，使用实验阈值'
            "calibrate", '读取 roi_counts.csv，自动估计并复核阈值'
            "images",    '读取原始 TIFF，按实验设置重新积分'
            "general",   '通用图像模式，自选 ROI 和阈值'
        };
    else
        items = {
            "general", '通用图像模式，自动寻峰、导入或点选 ROI'
            "legacy",  '旧实验专用，使用 1201 标定及 1.2 倍阈值'
        };
    end

    [index, ok] = listdlg( ...
        'Name',          '批量图像分析', ...
        'PromptString',  '选择数据来源和分析方式', ...
        'ListString',    items(:, 2), ...
        'SelectionMode', 'single', ...
        'ListSize',      [410 140]);

    source = "";
    if ok
        source = items{index, 1};
    end
end
function exportTables(R, destination)
% Export only data actually read or derived. Never overwrite an experiment.
    assert(~isfolder(destination) && ~isfile(destination), ...
        'Scan:Export', '导出目录已存在，请使用新的目录名。')
    [ok, message] = mkdir(destination);
    assert(ok, 'Scan:Export', '%s', message)
    writetable(R.Summary, fullfile(destination,'summary.csv'));
    if isfield(R,'AOD') && ~isempty(R.AOD)
        writetable(R.AOD, fullfile(destination,'aod_summary.csv'));
    end
    parts = cell(numel(R.Groups),1);
    offset = 0;
    for k = 1:numel(R.Groups)
        g = R.Groups(k);
        n = numel(g.Local);
        idx = k-1;
        if isfield(g,'VarIndex'), idx = g.VarIndex; end
        original = nan(n,1);
        run = repmat(R.Root,n,1);
        if isfield(g,'Global')
            serial = g.Global;
            original = g.Global;
        else
            serial = offset+(1:n).';
        end
        if isfield(g,'OriginalGlobal')
            original = g.OriginalGlobal;
            run(:) = string(g.Origin.run);
        end
        parts{k} = table(serial,g.Local,repmat(idx,n,1),repmat(g.Value,n,1), ...
            g.Shot,g.Frame,repmat(R.GroupNames(k),n,1),run,original,...
            'VariableNames',{'global_index','local_index','var_index','var_value',...
            'shot','frame','group_name','source_run','source_global_index'});
        offset = offset+n;
    end
    index = vertcat(parts{:});
    ids = cellstr("ID"+R.ID(:).');
    if ~isempty(R.Groups(1).Counts)
        counts = array2table(vertcat(R.Groups.Counts),'VariableNames',ids);
        writetable([index counts],fullfile(destination,'roi_counts.csv'));
    end
    bits = double(vertcat(R.Groups.Bits));
    if any(isfinite(bits(:)))
        states = array2table(bits,'VariableNames',ids);
        writetable([index states],fullfile(destination,'occupancy.csv'));
    end
end
