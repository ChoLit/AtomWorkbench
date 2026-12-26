function R=image_scan_dialog(folder)
% Interactive setup for generic image stacks. Cancel leaves the input unchanged.
R=[];
[ri,ok]=listdlg('Name','通用图像分析','PromptString','如何确定积分区域？',...
    'ListString',{'自动寻峰 · 预览后确认','导入 ROI · MAT / CSV / TXT','鼠标逐点选择','整幅图像积分'},...
    'SelectionMode','single','ListSize',[350 100]);
if ~ok,return;end
methods=["auto","","manual","whole"];roi=methods(ri);
if ri==2
    roi=choose(folder,'选择 ROI 文件');
    if strlength(roi)==0,return;end
end
[ti,ok]=listdlg('Name','判定方式','PromptString','如何设置阈值？',...
    'ListString',{'自动估计各点阈值，允许复核','导入阈值 · MAT / CSV / TXT','输入统一阈值或逐点阈值','仅统计积分，不判定占据'},...
    'SelectionMode','single','ListSize',[350 100],'InitialValue',1+3*(ri==4));
if ~ok,return;end
switch ti
    case 1,threshold="auto";
    case 2
        threshold=choose(folder,'选择阈值文件，可与 ROI 为同一个 MAT');
        if strlength(threshold)==0,return;end
    case 3
        answ=inputdlg('统一阈值，或按 ID 顺序输入多个阈值（空格分隔）','输入阈值',[1 52]);
        if isempty(answ),return;end
        threshold=numbers(answ{1});
    case 4,threshold="none";
end
prompts={'每周期帧数（普通扫描填 1）','统计帧对（留空默认 1 2）','文件筛选（例如 cam_*.tif）'};
defaults={'1','','*'};
if ri~=4
    prompts{end+1}='积分正方形边长（奇数，留空用标定文件或 5）';
    defaults{end+1}='';
end
n=25;grid=[];vertical=true;reverse=false;
if ri==1
    [kind,ok]=listdlg('Name','PyBSI 自动寻峰','PromptString','选择编号方式',...
        'ListString',{'一维 · Y 从小到大','一维 · Y 从大到小','一维 · X 从小到大','一维 · X 从大到小','二维 · 阵列拟合'},...
        'SelectionMode','single','ListSize',[300 110]);
    if ~ok,return;end
    if kind<5
        vertical=kind<=2;reverse=mod(kind,2)==0;
        prompts{end+1}='一维预期点数（1–4096）';defaults{end+1}='25';
    else
        prompts{end+1}='二维行数 列数（空格分隔）';defaults{end+1}='5 5';
        [opts,ok]=listdlg('Name','二维编号','PromptString','按住 Ctrl 多选。未选项使用默认方向。',...
            'ListString',{'默认顺序（不附加选项）','蛇形（默认每行或列同向）','列优先（默认行优先）','从下到上（默认从上到下）','从右到左（默认从左到右）'},...
            'SelectionMode','multiple','InitialValue',1,'ListSize',[340 100]);
        if ~ok,return;end
        grid=struct('mode','row-major','major','rows','row_order','top-to-bottom','col_order','left-to-right');
        if ismember(2,opts),grid.mode='snake';end
        if ismember(3,opts),grid.major='columns';end
        if ismember(4,opts),grid.row_order='bottom-to-top';end
        if ismember(5,opts),grid.col_order='right-to-left';end
    end
end
prompts{end+1}='标定帧位（0 表示全部，1 表示每周期首帧）';defaults{end+1}='0';
a=inputdlg(prompts,'扫描与积分参数',[1 50],defaults);
if isempty(a),return;end
w=[];
if ri~=4,w=numbers(a{4});end
if ri==1
    if isempty(grid)
        n=str2double(a{5});
    else
        rc=numbers(a{5});
        assert(numel(rc)==2,'Scan:Grid','请填写行数和列数。')
        grid.rows=rc(1);grid.cols=rc(2);
    end
end
try
    R=analyze_image_scan(folder,'ROI', roi,'Width', w,'Threshold', threshold,'Cycle', str2double(a{1}),...
        'FramePair', numbers(a{2}),'Pattern', string(a{3}),'PeakCount', n,'Grid', grid,'Vertical', vertical,'Reverse', reverse,...
        'CalibrationFrame', str2double(a{end}),'Review', true,'Plot', true);
catch err
    if strcmp(err.identifier,'Scan:Cancel'),return;end
    rethrow(err)
end
if ~R.WholeImage && strcmp(questdlg('是否保存 ROI 和阈值，供下次分别导入？','保存标定','保存','不保存','不保存'),'保存')
    [file,path]=uiputfile('*.mat','保存标定',fullfile(folder,'scan_calibration.mat'));
    if ~isequal(file,0)
        ROI=R.ROI;WIDTH=R.Width;Threshold=R.Threshold;ThresholdStatus=R.ThresholdStatus;
        save(fullfile(path,file),'ROI','WIDTH','Threshold','ThresholdStatus')
    end
end
end
function f=choose(folder,title)
[file,path]=uigetfile({'*.mat;*.csv;*.txt','MAT / CSV / TXT'},title,fullfile(folder,'*'));
if isequal(file,0),f="";else,f=string(fullfile(path,file));end
end
function v=numbers(text)
if isempty(strtrim(text)),v=[];return;end
v=str2double(regexp(strtrim(text),'[,，;\s]+','split'));
assert(all(isfinite(v)),'Scan:Input','请填写以空格分隔的数字。')
end

