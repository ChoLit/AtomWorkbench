"""Atom Workbench desktop client. All data access and nonlinear fits use a worker."""
import sys, csv, json, traceback, os
from pathlib import Path
import numpy as np
from PyQt6 import QtWidgets as Q, QtCore as C, QtGui as G
import pyqtgraph as pg
from .core import (IMAGE_EXTENSIONS,VARIABLE_DIR,batch_atom_count,fit_atom_count,analyze,save_project,project_index,
                   load_dataset,average,export_csv,histogram,retain_fits,check_revision)
from .maps import draw_map
from .comparison import series,parameters,fitted_values,summarize
from .core import METRICS,export_scans,select_sites,filter_atoms,retention_rows,rearrangement_rows
from .realtime_fit import NAMES,MODELS

class Worker(C.QThread):
    def __init__(self,fn):
        super().__init__();self.fn=fn;self.error=''
    def run(self):
        try:self.value=self.fn()
        except Exception as e:self.error=str(e) or type(e).__name__

def box(items):
    obj=Q.QComboBox();obj.addItems(items);return obj

def button(text,fn,role=""):
    b=Q.QPushButton(text);b.setObjectName(role);b.clicked.connect(lambda checked:fn());return b

def spin(lo,hi,v):
    w=Q.QSpinBox();w.setRange(lo,hi);w.setValue(v);return w

def row(*items):
    layout=Q.QHBoxLayout();layout.setSpacing(5)
    for x in items:layout.addWidget(Q.QLabel(x) if isinstance(x,str) else x)
    return layout

def options(s):
    if not s.strip():return None
    return json.loads(s)

def tabledata(t,records):
    fields=list(dict.fromkeys(k for r in records for k in r))
    t.export_fields=fields
    t.export_records=records
    t.clear();t.setColumnCount(len(fields));t.setRowCount(len(records));t.setHorizontalHeaderLabels(fields)
    for i,r in enumerate(records):
        for j,key in enumerate(fields):
            v=r.get(key,'');t.setItem(i,j,Q.QTableWidgetItem(f'{v:.8g}' if isinstance(v,float) else str(v)))
    t.resizeColumnsToContents()

STYLE="""
QMainWindow,QWidget#host{background:#eff3f8}
QFrame#paper{background:white;border:1px solid #dbe3eb}
QLabel,QCheckBox{color:#21354a}
QPushButton,QComboBox,QSpinBox,QLineEdit{min-height:25px;border:1px solid #cdd7e1;border-radius:3px;padding:0 5px;background:white;color:#243a50}
QPushButton{background:#edf2f7;padding:0 9px;min-height:27px}
QPushButton:hover,QPushButton:checked{background:#dbe8f6;border-color:#91b4d7}
QPushButton#blue,QPushButton#teal{background:#1469ad;border-color:#1469ad;color:white}
QPushButton#teal{background:#087e7c;border-color:#087e7c}
QPushButton#blue:hover,QPushButton#teal:hover{background:#10568e}
QPushButton:disabled,QLineEdit:disabled{color:#8294a4;background:#f6f8fa}
QLineEdit:focus,QComboBox:focus,QSpinBox:focus{border-color:#1469ad}
QListWidget,QTableWidget{background:white;alternate-background-color:#f3f7fb;border:1px solid #dbe3eb;gridline-color:#e6ecf1;selection-background-color:#d9ebfc;selection-color:#153554}
QListWidget::item{padding:6px 2px}
QHeaderView::section{padding:5px;background:#e9f0f7;color:#23445f;border:none;border-right:1px solid white}
QTabWidget::pane{border:0;background:white}
QTabBar::tab{padding:7px 12px;margin-right:3px;background:#eaf0f6;color:#30475e}
QTabBar::tab:selected{background:#1469ad;color:white}
QLabel#formula{background:#eef4fa;color:#145f98;padding:4px}
QStatusBar{color:#48617a}
"""
COLORS=['#006db1','#cf5311','#008275','#7847a7','#bc4269','#95711a','#477834','#4462bc']
SYMBOLS=['o','s','t','d','+','x']
LINES=[C.Qt.PenStyle.SolidLine,C.Qt.PenStyle.DashLine,C.Qt.PenStyle.DotLine,C.Qt.PenStyle.DashDotLine]
FORMULAS=['y = b + A exp[−4 ln2 ((x−c)/w)²]','y = b + A / (1 + 4 ((x−c)/w)²)',
          'y = b + A exp(−Δt/τ)','y = b + A [1 − exp(−Δt/τ)]','y = b + A exp(Δt/τ)',
          'y = b + A exp(−t/τ) cos(2πft + φ)','y = b + A exp[−(t/τ)²] cos(2πft + φ)',
          'y = b + A (fᵣ/q)² sin²(πTq)\nq² = fᵣ² + (x−c)²','','',
          'y = b + Σ Aᵢ exp[−4 ln2 ((x−cᵢ)/wᵢ)²]','y = b + Σ Aᵢ / (1 + 4 ((x−cᵢ)/wᵢ)²)']
def heading(text,size=14):
    w=Q.QLabel(text);w.setStyleSheet(f'font-size:{size}px;font-weight:600;color:#183651');return w

def check(text,on=False):
    w=Q.QCheckBox(text);w.setChecked(on);return w

def legend(graph):
    graph.addLegend(offset=(-12,10),brush=pg.mkBrush(255,255,255,222),pen=pg.mkPen('#d6dee6'),labelTextColor='#20384f',labelTextSize='10pt',verSpacing=1)

def plot(grid=True):
    w=pg.PlotWidget(background='w');w.hideButtons();w.setMinimumHeight(70)
    w.showGrid(x=grid,y=grid,alpha=.12)
    for name in ('top','bottom','left','right'):
        w.showAxis(name);axis=w.getAxis(name)
        axis.setPen(pg.mkPen('#405064'));axis.setTextPen(pg.mkPen('#273b4c'))
        axis.setStyle(tickLength=-5,showValues=name in ('bottom','left'),tickFont=G.QFont('Arial',10))
        axis.enableAutoSIPrefix(False)
    return w

def errorbars(g,x,y,se,color):
    if se is None:return
    use=np.isfinite(y)&np.isfinite(se)
    if not use.any():return
    g.addItem(pg.ErrorBarItem(x=x[use],y=y[use],top=se[use],bottom=se[use],beam=np.ptp(x)*.009,pen=pg.mkPen(color,width=1.1)))

def ylabel(metric):
    return metric+(' (%)' if metric in ('P1','P2','P_1_2','P2-P1') else '')

def signature(root):
    root=Path(root)
    base=root/'images' if (root/'images').is_dir() else root
    stamps=[]
    def scan(folder):
        with os.scandir(folder) as entries:
            for entry in entries:
                name=entry.name.lower()
                if folder==base and VARIABLE_DIR.fullmatch(name) and entry.is_dir():
                    stamps.append((entry.path,0,0))
                    scan(Path(entry.path))
                elif name in ('experiment.json','group.json') or name.endswith('.csv') or os.path.splitext(name)[1] in IMAGE_EXTENSIONS:
                    s=entry.stat()
                    stamps.append((entry.path,s.st_size,s.st_mtime_ns))
    scan(root)
    if root!=base:scan(base)
    return sorted(stamps)

class Window(Q.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle('Atom Counter   |   原子数据分析工作台  ·  Python');self.resize(1380,810)
        self.setFont(G.QFont('Microsoft YaHei UI',9))
        self.entries=[];self.active=-1;self.worker=None;self.windows=[];self.closing=False
        self.curves={};self.last_map=None;self.last_palette=None;self.probe=None
        self.auto_pending=False;self.focused=False;self.marking=False;self.legendMode=2
        self.setStyleSheet(STYLE)
        menu=self.menuBar().addMenu('项目')
        for title,fn in [('添加实验',self.add),('扫描根目录',self.scan),('保存项目…',self.save),('打开项目到新窗口…',lambda:self.open_project(False)),('导入项目用于比较…',lambda:self.open_project(True)),('导出扫描 CSV',self.export),('导出拟合 / 比较 CSV',self.export_table),('导出图表…',self.image)]:
            menu.addAction(title,fn)
        menu.addAction('批量导出勾选组扫描表 (ZIP)…',self.export_checked)
        menu.addAction('导出旧版长表 CSV…',lambda:self.export('long'))
        menu=self.menuBar().addMenu('数据集备注')
        menu.addAction('编辑备注',self.edit_note)
        for j,label in enumerate(('图例用实验名','图例用备注','图例用实验名和备注')):
            menu.addAction(label,lambda checked=False,n=j:self.set_legend(n))
        tools=self.menuBar().addMenu('分析工具')
        tools.addAction('拟合当前实验',lambda:self.fit(False))
        tools.addAction('拟合已选组',lambda:self.fit(True))
        tools.addAction('专注图表',self.focus).setShortcut('F11')
        tools.addAction('显示或隐藏设置栏',lambda:self.settings.setVisible(self.settings.isHidden()))
        G.QShortcut(G.QKeySequence('Escape'),self,activated=lambda:self.focus() if self.focused else None)
        host=Q.QWidget();host.setObjectName('host');self.setCentralWidget(host);outer=Q.QVBoxLayout(host)
        outer.setContentsMargins(10,5,10,0);outer.setSpacing(9)
        header=Q.QFrame();header.setObjectName('paper');outer.addWidget(header)
        top=Q.QHBoxLayout(header);top.setContentsMargins(15,9,12,9)
        top.addWidget(heading('Atom Counter',19));self.subtitle=Q.QLabel('原子数据分析工作台')
        top.addWidget(self.subtitle);top.addStretch()
        self.focusBtn=button('专注图表',self.focus)
        for b in [button('打开实验',self.add,'blue'),button('打开项目',lambda:self.open_project(False)),button('保存项目',self.save),
                  button('导入比较',lambda:self.open_project(True)),button('多组比较',self.compare_selected,'blue'),
                  button('导出扫描',self.export),button('导出表格',self.export_table),button('图片样式',self.chart_style),
                  button('导出图片',self.image,'blue'),self.focusBtn]:top.addWidget(b)
        panel=Q.QSplitter();outer.addWidget(panel,1);self.panel=panel;panel.setHandleWidth(9)
        self.library=Q.QFrame();self.library.setObjectName('paper');L=Q.QVBoxLayout(self.library);panel.addWidget(self.library)
        self.live=Q.QCheckBox('实时刷新');self.autofit=Q.QCheckBox('自动拟合')
        L.addLayout(row(heading('数据集'),self.live))
        L.addLayout(row(button('添加数据集',self.add,'blue'),button('扫描目录',self.scan)))
        self.search=Q.QLineEdit();self.search.setPlaceholderText('搜索目录或备注');self.search.textChanged.connect(self.filter)
        L.addWidget(self.search)
        L.addLayout(row(button('全选可见',lambda:self.mark(True)),button('备注',self.edit_note)))
        self.list=Q.QListWidget();L.addWidget(self.list,1)
        self.list.itemClicked.connect(self.select)
        self.list.model().dataChanged.connect(self.check_changed)
        self.list.setContextMenuPolicy(C.Qt.ContextMenuPolicy.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self.remove_entry)
        self.selection=Q.QLabel('点击目录查看详情');L.addWidget(self.selection)
        self.note=Q.QLineEdit();self.note.setPlaceholderText('当前实验备注');self.note.editingFinished.connect(self.annotate);L.addWidget(self.note)
        self.toggleBtn=button('加入比较',self.toggle_current)
        L.addLayout(row(self.toggleBtn,button('清空选择',lambda:self.mark(False))))
        L.addWidget(button('比较所选',self.compare_selected,'blue'))
        L.addWidget(button('从列表移除',lambda:self.remove_entry(None)))
        self.settings=Q.QScrollArea();self.settings.setWidgetResizable(True);self.settings.setFrameShape(Q.QFrame.Shape.NoFrame)
        self.settings.setHorizontalScrollBarPolicy(C.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        side=Q.QFrame();side.setObjectName('paper');self.settings.setWidget(side);panel.addWidget(self.settings)
        S=Q.QVBoxLayout(side);S.setSpacing(6);S.setContentsMargins(11,10,11,10)
        S.addWidget(heading('读取设置'))
        self.source=box(['自动 · 优先占据','占据 0/1','ROI 积分','原图','积分 · 自动阈值']);S.addWidget(self.source)
        self.cycle=spin(0,9999,0);self.first=spin(0,9999,0);self.last=spin(0,9999,0)
        for w in [self.cycle,self.first,self.last]:w.setSpecialValueText('自动')
        S.addLayout(row('帧对',self.first,'→',self.last,button('应用',self.reframe)))
        self.width=spin(0,999,0);self.width.setSpecialValueText('自动');self.sites=spin(1,10000,25)
        self.roi=Q.QLineEdit();self.roi.setPlaceholderText('自动 / [[x,y],…]')
        self.limits=Q.QLineEdit();self.limits.setPlaceholderText('默认 / auto / 数值 / 数组')
        extra=Q.QWidget();form=Q.QFormLayout(extra);form.setContentsMargins(0,0,0,0)
        form.addRow('边长',row(self.width,'寻峰上限',self.sites));form.addRow('ROI',self.roi);form.addRow('阈值',self.limits)
        expand=Q.QPushButton('ROI 与阈值');expand.setCheckable(True);expand.toggled.connect(extra.setVisible);extra.hide()
        S.addLayout(row('周期',self.cycle,expand));S.addWidget(extra)
        self.gateBtn=button('原子数筛选',self.choose_gate)
        S.addLayout(row(button('重新读取',self.reload,'blue'),self.gateBtn))
        self.siteScope=button('分析点位',self.choose_sites)
        self.siteScope.setToolTip('按原始 ID 限定统计、拟合、比较和导出的点位。可恢复全部。')
        S.addSpacing(3);S.addLayout(row(heading('查看数据'),self.siteScope))
        self.metric=box([])
        for key,name in METRICS.items():self.metric.addItem(name,key)
        self.site=box(['全部点位']);self.scale=box(['线性','对数'])
        self.palette=box(['viridis','plasma','inferno','magma','cividis','CET-L1']);self.xlabel=Q.QLineEdit('VarList')
        self.group=box([])
        S.addWidget(self.metric);S.addWidget(self.site);S.addWidget(self.group)
        S.addLayout(row('热图横轴',self.scale,self.palette));S.addLayout(row('横轴标题',self.xlabel))
        S.addSpacing(3);S.addWidget(heading('拟合'))
        self.models=[i for i in range(len(MODELS)) if i not in (8,9)]
        self.model=box([NAMES[i] for i in self.models]);S.addWidget(self.model)
        self.formula=Q.QLabel();self.formula.setObjectName('formula');self.formula.setWordWrap(True)
        self.formula.setAlignment(C.Qt.AlignmentFlag.AlignCenter);self.formula.setMinimumHeight(42);S.addWidget(self.formula)
        self.T=Q.QLineEdit('1');self.peaks=spin(2,8,2);self.tlabel=Q.QLabel('脉冲 T')
        S.addLayout(row(self.tlabel,self.T,self.peaks,button('拟合当前',lambda:self.fit(False),'teal')))
        S.addSpacing(3);S.addLayout(row(heading('批量分析'),self.autofit))
        S.addLayout(row(button('拟合所选',lambda:self.fit(True)),button('参数分布',lambda:self.tabs.setCurrentIndex(5))))
        self.batchInfo=Q.QLabel('勾选左侧数据集加入比较');self.batchInfo.setWordWrap(True);S.addWidget(self.batchInfo);S.addStretch()
        self.model.currentIndexChanged.connect(self.show_formula);self.show_formula()
        self.mean=check('平均数据',True);self.raw=check('背景散点');self.showfit=check('平均拟合',True)
        self.target=check('目标数据',True);self.targetfit=check('目标拟合',True)
        self.scanError=check('误差棒');self.scanRes=check('残差')
        right=Q.QFrame();right.setObjectName('paper');panel.addWidget(right);R=Q.QVBoxLayout(right)
        self.title=heading('选择实验或打开项目',16);self.title.setMinimumWidth(0)
        self.title.setSizePolicy(Q.QSizePolicy.Policy.Ignored,Q.QSizePolicy.Policy.Preferred)
        self.details=Q.QLabel('支持实验目录、原始图像和已保存的项目')
        R.addWidget(self.title);R.addWidget(self.details)
        self.tabs=Q.QTabWidget();R.addWidget(self.tabs,1)
        def page(name):
            w=Q.QWidget();self.tabs.addTab(w,name);v=Q.QVBoxLayout(w);v.setContentsMargins(4,8,4,4);return v
        scans=page('扫描与拟合')
        scans.addLayout(row(self.raw,self.mean,self.showfit,self.target,self.targetfit,self.scanError,self.scanRes))
        self.map=plot(False);self.bar=pg.ColorBarItem(values=(0,100),colorMap=pg.colormap.get('viridis'),interactive=False,width=12,label='%')
        self.map.getPlotItem().layout.addItem(self.bar,2,5);self.lines=plot();legend(self.lines)
        self.resplot=plot();self.resplot.setXLink(self.lines);self.resplot.hide()
        self.summary=Q.QLabel();self.summary.setWordWrap(True)
        scans.addWidget(self.map,4);scans.addWidget(self.lines,5);scans.addWidget(self.resplot,2);scans.addWidget(self.summary)
        shots=page('逐帧占据');self.frames=plot(False);shots.addWidget(self.frames)
        hist=page('计数直方图');self.hm=box(['双高斯','双泊松','泊松']);self.norm=box(['事件数','概率','PDF'])
        self.hframe=spin(1,999,1);self.bins=spin(6,500,50)
        hist.addLayout(row('帧',self.hframe,'分箱',self.bins,self.hm,self.norm,button('分析',self.hist,'blue')))
        self.histplot=plot();self.htext=Q.QLabel();self.htext.setWordWrap(True);hist.addWidget(self.histplot);hist.addWidget(self.htext)
        self.init_comparisons(page)
        self.table=Q.QTableWidget();page('拟合结果').addWidget(self.table)
        retention=page('逐帧留存')
        self.retentionInfo=Q.QLabel('请先设置原子数筛选');retention.addWidget(self.retentionInfo)
        self.retentionPlot=plot();legend(self.retentionPlot);retention.addWidget(self.retentionPlot,3)
        self.retentionTable=Q.QTableWidget();retention.addWidget(self.retentionTable,2)
        rearr=page('重排列')
        self.arrInfo=Q.QLabel('选择实验后查看重排列统计')
        self.arrFrame=box([]);self.arrRule=box(['全阵列总数 = VarList','全阵列总数 = 固定值','指定点位全满','指定点位全满且外围为空'])
        self.arrCount=spin(0,100000,5);self.arrCount.hide();self.arrCount.setFixedWidth(72);self.arrFrame.setFixedWidth(92)
        self.arrRare=check('含单次点位');self.arrConfigured=False
        self.arrRare.setToolTip('显示仅有一次有效 F2 占据的点位，导出始终包含所有点位')
        rearr.addLayout(row('F2 成功判据',self.arrRule,self.arrCount,'留存帧',self.arrFrame,self.arrRare))
        self.arrFrame.currentIndexChanged.connect(self.redraw)
        self.arrRule.currentIndexChanged.connect(self.arr_changed)
        self.arrCount.valueChanged.connect(self.arr_changed)
        self.arrRare.toggled.connect(self.redraw)
        self.arrSuccess=plot();self.arrMap=plot(False);self.arrMap.getViewBox().invertY(True)
        self.arrPlot=plot();legend(self.arrPlot);self.arrPlot.plotItem.legend.setOffset((8,-8));self.arrTable=Q.QTableWidget()
        tiles=Q.QGridLayout();tiles.setSpacing(10)
        for j,w in enumerate([self.arrSuccess,self.arrMap,self.arrPlot,self.arrTable]):
            tiles.addWidget(w,j//2,j%2)
        for k in range(2):tiles.setColumnStretch(k,1);tiles.setRowStretch(k,1)
        rearr.addLayout(tiles,1);rearr.addWidget(self.arrInfo)
        for t in [*self.tables,self.table,self.retentionTable,self.arrTable]:
            t.setEditTriggers(Q.QAbstractItemView.EditTrigger.NoEditTriggers);t.setAlternatingRowColors(True)
            t.verticalHeader().hide();t.verticalHeader().setDefaultSectionSize(26)
        for widget in [self.first,self.last,self.cycle,self.width,self.sites]:
            widget.setButtonSymbols(Q.QAbstractSpinBox.ButtonSymbols.NoButtons)
        self.library.setMinimumWidth(202);self.settings.setMinimumWidth(266)
        panel.setSizes([224,260,860]);panel.setStretchFactor(2,1);panel.setChildrenCollapsible(False)
        self.statusBar().showMessage('勾选左侧数据集加入比较  ·  ○ 未读    ● 已缓存')
        for w in (self.metric,self.site,self.scale,self.palette,self.group):w.currentIndexChanged.connect(self.redraw)
        for w in (self.mean,self.showfit,self.raw,self.target,self.targetfit,self.scanError,self.scanRes):w.toggled.connect(self.redraw)
        self.xlabel.editingFinished.connect(self.redraw)
        self.tabs.currentChanged.connect(self.tab_changed)
        self.site.currentIndexChanged.connect(self.link_site)
        self.tab_changed(0)
        for control in (self.site,self.hm,self.norm,self.hframe,self.bins):
            signal=control.valueChanged if isinstance(control,Q.QSpinBox) else control.currentIndexChanged
            signal.connect(self.clear_hist)
        self.list.currentRowChanged.connect(lambda i:self.toggleBtn.setText('移出比较' if i in self.checked() else '加入比较'))
        self.map.scene().sigMouseClicked.connect(self.pick)
        self.T.setValidator(G.QDoubleValidator(0.0,1e15,12,self.T))
        self.timer=C.QTimer(self);self.timer.timeout.connect(self.tick);self.timer.start(3000)
        self.live.setToolTip('检查当前实验及已勾选、已读取的运行中实验。项目快照不会重新读取。')
        for widget in (self.compErr,self.scanError):
            widget.setToolTip('平均曲线采用点位间标准误。单点占据率和存活率采用二项标准误，单点积分和差值不显示误差棒。')
        self.autofit.setToolTip('自动拟合当前数据。实时刷新可单独开关。')
        self.autofit.toggled.connect(self.request_fit)
        for widget in (self.model,self.metric):
            widget.currentIndexChanged.connect(self.request_fit)
        self.peaks.valueChanged.connect(self.request_fit)
        self.T.textChanged.connect(self.request_fit)

    def tell(self,text):self.statusBar().showMessage(str(text))
    def tab_changed(self,index):
        self.group.setEnabled(index==1)
        self.site.setEnabled(index in (0,2,3,7))
        self.redraw()
    def link_site(self,index):
        if self.tabs.currentIndex()!=3 or self.active<0 or index<0:return
        value=int(self.data()['ID'][index-1]) if index else None
        pos=self.traceSite.findData(value)
        if pos>=0:self.traceSite.setCurrentIndex(pos)
    def run(self,fn,done,quiet=False):
        if self.worker is not None:self.tell('正在处理，请稍候');return
        if not quiet:self.tell('处理中…')
        if not quiet:
            self.centralWidget().setEnabled(False);self.menuBar().setEnabled(False)
        self.worker=Worker(fn)
        def finish():
            task=self.worker;self.worker=None
            if not quiet:
                self.centralWidget().setEnabled(True);self.menuBar().setEnabled(True)
            if self.closing:self.close();return
            try:
                if task.error:self.tell(task.error);return
                if not quiet:self.tell('完成')
                done(task.value)
            except Exception as e:self.tell(e)
            finally:
                if self.auto_pending and not self.worker:self.request_fit()
        self.worker.finished.connect(finish,C.Qt.ConnectionType.QueuedConnection);self.worker.start()
    def closeEvent(self,e):
        self.timer.stop()
        if self.worker or self.probe:
            self.closing=True;self.tell('正在结束当前计算…');e.ignore()
        else:e.accept()
    def remove_entry(self,pos):
        item=self.list.currentItem() if pos is None else self.list.itemAt(pos)
        if not item or self.worker:return
        menu=Q.QMenu(self);drop=menu.addAction('从列表移除（保留原始文件）')
        if pos is not None and menu.exec(self.list.mapToGlobal(pos))!=drop:return
        i=self.list.row(item);self.list.takeItem(i);self.entries.pop(i);self.scope.options=None
        if self.active==i:
            self.active=-1;self.note.clear();self.summary.clear();self.title.setText('请选择实验')
            self.curves.clear();self.last_map=None
            self.arrData=None;self.arrInfo.clear();self.retentionInfo.clear()
            for g in [self.arrSuccess,self.arrMap,self.arrPlot,self.retentionPlot,self.lines,self.map,self.frames,*self.graphs,self.histplot,self.resplot,self.compResidual]:g.clear()
            for t in [self.arrTable,self.retentionTable,self.table,*self.tables]:tabledata(t,[])
            self.details.clear()
        elif i<self.active:self.active-=1
        self.sync_checks()
    def register(self,path,index=None,name=None,revision=None):
        p=Path(path).resolve()
        if p.name.lower()=='images' and (p.parent/'experiment.json').exists():p=p.parent
        for i,e in enumerate(self.entries):
            if (p,index)==(e['path'],e['index']):return i
        item=Q.QListWidgetItem();item.setCheckState(C.Qt.CheckState.Unchecked);self.list.addItem(item)
        label=(p.stem+' / '+name if name else p.name)
        self.entries.append(dict(path=p,index=index,label=label,data=None,stamp=None,revision=revision))
        self.style_for(len(self.entries)-1).update(self.styles)
        item.setText('○  '+label);item.setToolTip(str(p))
        return len(self.entries)-1
    def add(self):
        p=Q.QFileDialog.getExistingDirectory(self,'选择实验或图像目录')
        if p:self.activate(self.register(p))
    def scan(self):
        root=Q.QFileDialog.getExistingDirectory(self,'扫描根目录')
        if root:self.run(lambda:sorted(p.parent for p in Path(root).rglob('images') if p.is_dir()),lambda paths:[self.register(p) for p in paths])
    def filter(self,s):
        for i,e in enumerate(self.entries):
            item=self.list.item(i);item.setHidden(s.lower() not in (item.text()+str(e['path'])).lower())
    def update_entry(self,i,d):
        e=self.entries[i];e['data']=d
        self.list.item(i).setText('●  '+e['label']+'   '+d['note']+('   ·  '+d['status'] if d['status'] else ''))
    def annotate(self):
        if self.active>=0:
            d=self.data();d['note']=self.note.text();self.update_entry(self.active,d)
            if self.tabs.currentIndex() in (3,4,5):self.draw_compare()
    def data(self):return self.entries[self.active]['data']
    def select(self,item):self.activate(self.list.row(item))
    def config(self):
        a,b=self.first.value(),self.last.value()
        lim=self.limits.text().strip()
        return dict(source=['auto','occupancy','counts','images','counts'][self.source.currentIndex()],cycle=self.cycle.value() or None,
                    pair=(a,b) if a or b else None,width=self.width.value() or None,roi=options(self.roi.text()),
                    sites=self.sites.value(),threshold='auto' if lim=='auto' or self.source.currentIndex()==4 else options(lim))
    def config_for(self,indices):
        # Project snapshots and loaded data don't use the raw import controls.
        return self.config() if any(self.entries[i]['data'] is None and self.entries[i]['index'] is None for i in indices) else {}
    def read(self,e,config):
        if e['data'] is not None:return e['data']
        if e['index'] is not None:return load_dataset(e['path'],e['index'],expected_revision=e['revision'])
        d=batch_atom_count(e['path'],**config);d['config']=config;return d
    def activate(self,i,force=False,live=False):
        e=self.entries[i]
        if not force and e['data'] is not None:self.display(i,e['data']);return
        if self.worker:
            self.list.setCurrentRow(self.active);self.tell('正在处理，请稍候');return
        try:cfg=e['data'].get('config',{}) if live else (self.config() if e['index'] is None else {})
        except ValueError as exc:self.tell(exc);return
        previous=e['data']
        peer_metric=self.metric.currentData()
        peer_fit=None
        if live and self.active!=i and self.autofit.isChecked():
            try:peer_fit=self.model_args()
            except ValueError as exc:self.tell(exc)
        def job():
            stamp=signature(e['path']) if e['index'] is None else None
            if live and stamp==e['stamp']:return None
            d=self.read(dict(e,data=None),cfg)
            if previous and e['index'] is None:
                if 'all_ID' in previous and len(previous['all_ID'])>len(previous['ID']):
                    d=select_sites(d,previous['ID'])
                if 'gate' in previous:d=filter_atoms(d,**previous['gate'])
            if e['data'] is not None:d['note']=e['data']['note']
            if e['index'] is None:retain_fits(e['data'],d)
            if previous and e['index'] is None:
                d['fit_options']={k:v for k,v in previous.get('fit_options',{}).items() if k in d['fits']}
            if peer_fit and peer_metric not in d['fits']:
                d['fits'][peer_metric]=fit_atom_count(d['Xs'],d[peer_metric],**peer_fit)
                d['fit_options'][peer_metric]=peer_fit
            removed=set((e['data'] or {}).get('fits',{}))-d['fits'].keys()
            return d,stamp,removed
        def done(r):
            if r is None:return
            if live and not self.live.isChecked():return
            d,e['stamp'],removed=r
            if live:
                d['note']=e['data']['note']
                if peer_fit and d['fits'].get(peer_metric) is not previous['fits'].get(peer_metric):
                    try:matches=self.autofit.isChecked() and self.metric.currentData()==peer_metric and self.model_args()==peer_fit
                    except ValueError:matches=False
                    if not matches:
                        d['fits'].pop(peer_metric,None);d['fit_options'].pop(peer_metric,None)
                if self.active!=i:
                    self.update_entry(i,d)
                    if self.tabs.currentIndex() in (3,4,5):self.redraw()
                    return
            self.display(i,d,previous)
            if removed and not self.autofit.isChecked():self.tell('拟合输入已改变，请重新拟合 '+', '.join(sorted(removed)))
        self.run(job,done,quiet=live)
    def reload(self):
        if self.active>=0:self.activate(self.active,True)
    def tick(self):
        if self.closing or self.probe or self.worker or not self.live.isChecked() or self.active<0:return
        e=self.entries[self.active]
        # Checking timestamps should never take focus away from an editor.
        watched=([e] if e['index'] is None else [])+[self.entries[j] for j in self.checked() if j!=self.active
                     and self.entries[j]['index'] is None and (self.entries[j]['data'] or {}).get('status')=='running']
        if not watched:return
        def probe():
            changed=[]
            for entry in watched:
                try:
                    if signature(entry['path'])!=entry['stamp']:changed.append(entry)
                except OSError as err:changed.append(str(err))
            return changed
        self.probe=Worker(probe)
        def checked():
            job=self.probe;self.probe=None
            if self.closing:self.close();return
            if self.worker or not self.live.isChecked() or self.active<0 or self.entries[self.active] is not e:return
            if job.error:self.tell(job.error);return
            targets=[]
            for entry in job.value:
                if isinstance(entry,str):self.tell(entry);continue
                if entry is e or any(self.entries[j] is entry for j in self.checked()):targets.append(entry)
            if not targets:return
            # Refresh the foreground first, then use later ticks for changed peers.
            # Round-robin avoids starvation when the foreground changes every tick.
            cursor=getattr(self,'last_live',None)
            pos=next((j for j,v in enumerate(watched) if v['path']==cursor),-1)
            for target in watched[pos+1:]+watched[:pos+1]:
                if any(t is target for t in targets):
                    self.last_live=target['path']
                    index=next(j for j,v in enumerate(self.entries) if v is target)
                    self.activate(index,True,True)
                    break
        self.probe.finished.connect(checked,C.Qt.ConnectionType.QueuedConnection)
        self.probe.start()
    def choose_gate(self):
        if self.active<0:return self.tell('请先打开实验')
        if self.worker:return self.tell('正在处理，请稍候')
        d=self.data();cycle=d['cycle']
        if cycle<2:return self.tell('需要至少两帧才能分析留存')
        cfg=d.get('gate',{});count=cfg.get('count','varlist')
        dialog=Q.QDialog(self);dialog.setWindowTitle('原子数筛选')
        form=Q.QFormLayout(dialog)
        mode=box(['等于每组的 VarList 值','等于固定数量','关闭原子数筛选','填满全部分析点位（其他位置不限）'])
        mode.setCurrentIndex(3 if count=='filled' else int(count!='varlist'))
        base=spin(1,cycle-1,cfg.get('base',min(2,cycle-1)))
        target=spin(base.value()+1,cycle,cfg.get('target',base.value()+1))
        base.valueChanged.connect(lambda v:target.setMinimum(v+1))
        fixed=spin(0,len(d.get('all_ID',d['ID'])),1 if isinstance(count,str) else count)
        fixed.setEnabled(mode.currentIndex()==1)
        mode.currentIndexChanged.connect(lambda i:fixed.setEnabled(i==1))
        scope=box(['全阵列','分析点位']);scope.setCurrentIndex(int(cfg.get('scope')=='sites'))
        def update_scope(i):
            scope.setEnabled(i<2)
            if i==3:scope.setCurrentIndex(1)
        mode.currentIndexChanged.connect(update_scope);update_scope(mode.currentIndex())
        form.addRow('基准帧',base);form.addRow('计数范围',scope);form.addRow('总原子数',mode)
        form.addRow('固定数量',fixed);form.addRow('扫描与拟合的后续帧',target)
        form.addRow(Q.QLabel('逐帧留存会分别比较基准帧与所有后续帧。'))
        form.addRow(button('应用',dialog.accept,'blue'),button('取消',dialog.reject))
        if dialog.exec():
            self.apply_gate(['varlist',fixed.value(),None,'filled'][mode.currentIndex()],base.value(),target.value(),['all','sites'][scope.currentIndex()])
    def apply_gate(self,count,base=2,target=None,scope='all'):
        i=self.active;d=self.data()
        def done(result):
            if count is not None:
                self.metric.blockSignals(True);self.metric.setCurrentIndex(0);self.metric.blockSignals(False)
            self.display(i,result)
            self.tabs.setCurrentIndex(7 if count is not None else 0)
        self.run(lambda:filter_atoms(d,count,base,target,scope),done)
    def choose_sites(self):
        if self.active<0:return self.tell('请先打开实验')
        if self.worker:return self.tell('正在处理，请稍候')
        d=self.data();full=d.get('all_ID',d['ID']);roi=d.get('all_roi',d['roi'])
        dialog=Q.QDialog(self);dialog.setWindowTitle('分析点位');dialog.resize(340,450)
        layout=Q.QVBoxLayout(dialog)
        layout.addWidget(Q.QLabel('平均、拟合和导出仅使用勾选点位。'))
        choices=Q.QListWidget();layout.addWidget(choices)
        selected=set(d['ID']);state=C.Qt.CheckState
        for j,key in enumerate(full):
            label=f'ID {key}'
            if roi.shape==(len(full),2):label+=f'     ROI ({roi[j,0]:g}, {roi[j,1]:g})'
            it=Q.QListWidgetItem(label,choices)
            it.setCheckState(state.Checked if key in selected else state.Unchecked)
        def mark_all(value):
            for j in range(len(full)):choices.item(j).setCheckState(value)
        layout.addLayout(row(button('全选',lambda:mark_all(state.Checked)),button('清空',lambda:mark_all(state.Unchecked))))
        many=check('应用到勾选的实验');many.setEnabled(bool(self.checked()));layout.addWidget(many)
        layout.addLayout(row(button('应用',dialog.accept,'blue'),button('取消',dialog.reject)))
        if not dialog.exec():return
        ids=[k for j,k in enumerate(full) if choices.item(j).checkState()==state.Checked]
        if not ids:return self.tell('请至少选择一个点位')
        self.apply_sites([] if len(ids)==len(full) else ids,many.isChecked())
    def apply_sites(self,ids,many=False):
        indices=self.checked() if many else [self.active]
        if not indices or min(indices)<0:return self.tell('请先选择实验')
        try:cfg=self.config_for(indices)
        except ValueError as exc:return self.tell(exc)
        def job():
            return [(i,select_sites(self.read(self.entries[i],cfg),ids)) for i in indices]
        def done(items):
            for i,d in items:self.update_entry(i,d)
            if self.active in indices:self.display(self.active,self.data())
            else:self.sync_checks()
        self.run(job,done)
    def reframe(self):
        if self.active<0 or self.worker:return
        d=self.data()
        try:
            pair=(self.first.value(),self.last.value())
            if min(pair)==0:raise ValueError('请填写两个帧号')
            if 'gate' in d:
                d=filter_atoms(d,d['gate']['count'],*pair,d['gate']['scope'])
            else:
                d=analyze(d,pair)
                if 'config' in d:d['config']['pair']=pair
            self.display(self.active,d)
        except ValueError as e:self.tell(e)
    def display(self,i,d,previous=None):
        editing=self.active==i and self.note.hasFocus()
        self.update_entry(i,d);self.active=i;self.list.setCurrentRow(i)
        if not editing:self.note.setText(d['note'])
        self.title.setText(self.entries[i]['label']);self.title.setToolTip(str(self.entries[i]['path']))
        self.selection.setText(f'第 {i+1} 组   ·   {len(d["bits"])} 帧')
        self.details.setText(f"{len(d['Xs'])} 组   {len(d['ID'])} 点   {len(d['bits'])} 帧    F{d['pair'][0]} → F{d['pair'][1]}    {d['source']}   {d['status']}")
        self.hframe.setMaximum(d['cycle'])
        gate=d.get('gate')
        value='全满' if gate and gate['count']=='filled' else (gate or {}).get('count')
        self.gateBtn.setText(f"F{gate['base']} = {value}" if gate else '原子数筛选')
        if gate:
            scope='全阵列' if gate['scope']=='all' else '分析点位'
            self.details.setText(self.details.text()+f"   {scope} F{gate['base']} = {value}")
        subset=len(d.get('all_ID',d['ID']))!=len(d['ID'])
        self.siteScope.setText(f"点位 {len(d['ID'])}/{len(d['all_ID'])}" if subset else '分析点位')
        self.siteScope.setToolTip('参与分析的 ID  '+', '.join(map(str,d['ID'])))
        for w,labels in [(self.site,['所选点位平均' if subset else '全部点位']+[f'ID{j}' for j in d['ID']]),(self.group,[f'{j+1}  ·  {x:g}' for j,x in enumerate(d['Xs'])])]:
            if getattr(w,'_labels',None)==labels:continue
            prev=w.currentIndex()
            if w is self.site:prev=labels.index(w.currentText()) if w.currentText() in labels else 0
            w.blockSignals(True);w.clear();w.addItems(labels);w.setCurrentIndex(max(0,min(len(labels)-1,prev)));w.blockSignals(False)
            w._labels=labels
        if d['cycle']==1 and self.metric.currentIndex()==0:self.metric.setCurrentIndex(1)
        self.clear_hist();self.sync_checks()
        if self.tabs.currentIndex() not in (3,4,5):self.redraw()
        self.request_fit(previous=previous)
    def pick(self,event):
        if self.active<0 or self.worker:return
        pt=self.map.getPlotItem().vb.mapSceneToView(event.scenePos())
        self.site.setCurrentIndex(max(0,min(self.site.count()-1,round(pt.y())+1)))
        x=self.data()['Xs'];self.group.setCurrentIndex(int(np.argmin(abs(x-(10**np.clip(pt.x(),-300,300) if self.scale.currentIndex() else pt.x())))))
    def model_args(self):
        model=MODELS[self.models[self.model.currentIndex()]]
        duration=1.
        if model=='raman':
            duration,valid=self.T.validator().locale().toDouble(self.T.text())
            if not valid or not self.T.hasAcceptableInput() or not np.isfinite(duration) or duration<=0:
                raise ValueError('拉曼脉冲时间 T 需要填写完整的正数')
        return dict(model=model,T=duration,peaks=self.peaks.value() if model.startswith('multi') else 2)
    def request_fit(self,*args,previous=None):
        self.auto_pending=False
        if self.closing or not self.autofit.isChecked() or self.active<0:return
        d=self.data();metric=self.metric.currentData()
        try:kw=self.model_args()
        except ValueError as err:
            d['fits'].pop(metric,None);self.redraw();self.tell(err);return
        if metric in d['fits'] and d.get('fit_options',{}).get(metric)==kw:return
        if metric in d['fits']:
            d['fits'].pop(metric);self.redraw()
        if self.worker:
            self.auto_pending=True;return
        prior=None
        if (previous and previous.get('fit_options',{}).get(metric)==kw and metric in previous['fits']
                and previous['pair']==d['pair'] and previous['cycle']==d['cycle']
                and np.array_equal(previous['ID'],d['ID'])):
            prior=previous['Xs'],previous[metric],previous['fits'][metric]
        self.tell('正在后台拟合…')
        def done(fits):
            if not self.autofit.isChecked() or self.active<0 or self.data() is not d:return
            if self.metric.currentData()!=metric or self.model_args()!=kw:return
            d['fits'][metric]=fits
            d.setdefault('fit_options',{})[metric]=kw
            self.redraw()
            valid=sum(f['params'].get('FitStatus')=='ok' for f in fits[:-1])
            mean=fits[-1]['params']['FitStatus']
            if not valid and mean!='ok':
                text='等待更多数据 · '+mean if '不足' in mean or '常数' in mean else '拟合未通过 · '+mean
                self.tell(text)
                if self.tabs.currentIndex()==0:self.summary.setText(text)
            else:self.tell(f'自动拟合完成 · {valid}/{len(fits)-1} 个点有效 · 平均 {mean}')
        self.run(lambda:fit_atom_count(d['Xs'],d[metric],_previous=prior,**kw),done,quiet=True)
    def checked(self):
        return [i for i in range(self.list.count()) if self.list.item(i).checkState()==C.Qt.CheckState.Checked]
    def check_changed(self,first,last,roles):
        if C.Qt.ItemDataRole.CheckStateRole.value in roles and not getattr(self,'marking',False):self.sync_checks()
    def fit(self,many):
        selected=self.checked() if many else [self.active]
        if not selected or min(selected)<0:self.tell('请选择数据集');return
        try:
            kw=self.model_args();metric=self.metric.currentData()
            cfg=self.config_for(selected)
        except ValueError as exc:self.tell(exc);return
        def job():
            results=[]
            for i in selected:
                d=self.read(self.entries[i],cfg)
                fits=fit_atom_count(d['Xs'],d[metric],**kw)
                results.append((i,dict(d,fits={**d['fits'],metric:fits},
                                       fit_options={**d.get('fit_options',{}),metric:kw})))
            return results
        def done(results):
            for i,d in results:self.update_entry(i,d)
            if self.active<0:self.display(*results[0])
            self.redraw()
        self.run(job,done)
    def arr_changed(self,*args):
        self.arrConfigured=True
        self.arrCount.setVisible(self.arrRule.currentIndex()==1)
        self.redraw()
    def draw_rearrangement(self,d):
        g=self.arrPlot;a=self.arrSuccess;h=self.arrMap
        for chart in (g,a,h):chart.clear()
        h.setTitle('');g.setTitle('条件留存与端到端成功率');a.setTitle('F2 重排列成功率')
        if not self.arrConfigured:
            self.arrRule.blockSignals(True);self.arrCount.blockSignals(True)
            gate=d.get('gate',{})
            if gate.get('base')==2 and gate.get('scope')=='all':
                if gate['count']!='varlist':
                    self.arrCount.setValue(int(gate['count']));self.arrRule.setCurrentIndex(1)
            elif 'all_ID' in d or not np.isin(d['Xs'],np.arange(len(d['ID'])+1)).all():
                self.arrRule.setCurrentIndex(2)
            self.arrConfigured=True
            self.arrRule.blockSignals(False);self.arrCount.blockSignals(False)
        self.arrCount.setVisible(self.arrRule.currentIndex()==1)
        rule=['varlist','fixed','filled','strict'][self.arrRule.currentIndex()]
        key=(rule,self.arrCount.value())
        if getattr(self,'arrData',None) is not d or key!=self.arrKey:
            try:records=rearrangement_rows(d,*key)
            except ValueError as err:
                self.arrData=None;tabledata(self.arrTable,[]);self.arrInfo.setText(str(err));return
            self.arrData=d;self.arrKey=key;self.arrRecords=records
            pos=max(0,self.arrFrame.currentIndex())
            self.arrFrame.blockSignals(True);self.arrFrame.clear()
            self.arrFrame.addItems([f'F{k}' for k in range(3,d['cycle']+1)] or ['仅 F2'])
            self.arrFrame.setCurrentIndex(min(pos,self.arrFrame.count()-1));self.arrFrame.blockSignals(False)
        records=self.arrRecords
        if not records:tabledata(self.arrTable,[]);self.arrInfo.setText('需要 F2 数据');return
        frame=self.arrFrame.currentIndex()+3
        rows=[r for r in records if d['cycle']==2 or r['Frame']==frame]
        n=sum(r['TotalShots'] for r in rows);s=sum(r['SuccessShots'] for r in rows)
        missing=sum(r['MissingF2'] for r in rows)
        invalid=sum(r['InvalidF2'] for r in rows)
        scope='全阵列' if rule in ('varlist','fixed') else f"指定 {len(d['ID'])} 点"
        self.arrInfo.setText(f"{scope}  ·  F2 成功 {s}/{n} ({100*s/n:.2f}%)  ·  缺 F2 {missing}  ·  无效 {invalid}  ·  按原始 shot 统计，导出含各点样本数")
        keys=['RearrangementPct','AtomSurvivalPct','ArraySurvivalPct','EndToEndPct']
        names=['重排列成功','单原子','整阵列','端到端']
        compact=[]
        for r in rows:
            line={'变量':r['VarList'],'成功/总数':f"{r['SuccessShots']}/{r['TotalShots']}"}
            for label,k in zip(['成功%','单原子%','整阵列%','端到端%'],keys):
                v=r.get(k,np.nan);line[label]=f'{v:.2f}' if np.isfinite(v) else '—'
            compact.append(line)
        tabledata(self.arrTable,compact)
        self.arrTable.export_fields=list(records[0]);self.arrTable.export_records=records
        for chart in (a,g):
            chart.setLabel('left','概率 (%)');chart.setLabel('bottom',self.xlabel.text())
            chart.setYRange(-2,104,padding=0)
        x=np.array([r['VarList'] for r in rows])
        for i,key in enumerate(keys):
            values=[r.get(key,np.nan) for r in rows]
            if not np.isfinite(values).any():continue
            chart=g if i else a
            chart.plot(x,values,name=names[i],connect='finite',
                   pen=pg.mkPen(COLORS[i],width=self.widthLine),symbol=['o','s','t','d'][i],
                   symbolBrush=COLORS[i],symbolSize=self.dotSize)
        if d['cycle']==2:h.setTitle('仅有 F2，无后续帧');return
        ids=d.get('all_ID',d['ID']) if rule in ('varlist','fixed') else d['ID']
        den=np.array([[r[f'ID{k}_N'] for k in ids] for r in rows])
        show=den.sum(0)>int(not self.arrRare.isChecked())
        if not show.any():show=den.sum(0)>0
        if not show.any():h.setTitle('无可配对的原子');return
        ids=ids[show];den=den[:,show]
        z=np.array([[r[f'ID{k}'] for k in ids] for r in rows])
        palette=self.palette.currentText()
        scale='log' if self.scale.currentIndex() and np.all(x>0) else 'linear'
        lo=min(90,max(0,int(np.nanmin(z)//5)*5))
        draw_map(h,x,z,scale,ids,palette,self.xlabel.text(),(lo,100))
        h.setTitle(f'F{frame} 原位留存率 (%)  ·  色阶 {lo}–100')
        if len(ids)<=8 and len(x)<=8 and len(np.unique(x))==len(x):
            lut=pg.colormap.get(palette).getLookupTable(0.,1.,256)
            h.setTitle(f'F{frame} 原位留存率 (%)  ·  色阶 {lo}–100  ·  括号为样本数')
            for i,j in zip(*np.where(den>0)):
                v=z[i,j];light=np.dot(lut[round((v-lo)*255/(100-lo)),:3],[.299,.587,.114])
                text=pg.TextItem(f'{v:.1f}\n({den[i,j]})',color='k' if light>135 else 'w',anchor=(.5,.5))
                text.setFont(G.QFont('Arial',8));text.setPos(np.log10(x[i]) if scale=='log' else x[i],j)
                h.addItem(text,ignoreBounds=True)
    def redraw(self,*args):
        if self.tabs.currentIndex() in (3,4,5):self.draw_compare();return
        if self.active<0:return
        d=self.data();x=d['Xs'];ids=d['ID'];metric=self.metric.currentData()
        y=d[metric];site=self.site.currentIndex()-1;fits=d['fits'].get(metric,[])
        tab=self.tabs.currentIndex()
        if tab==8:self.draw_rearrangement(d)
        elif tab==7:
            g=self.retentionPlot;g.clear()
            tabledata(self.retentionTable,retention_rows(d))
            if 'gate' not in d:
                self.retentionInfo.setText('请用“原子数筛选”设置基准帧及原子总数。');return
            base=d['gate']['base'];t=d['retention']
            name='原子加权' if site<0 else f'ID{ids[site]}'
            self.retentionInfo.setText(f"{name}  ·  保留 {int(t[t[:,3]==base+1,5].sum())} 个 shot，缺帧不计入对应分母。")
            g.setLabel('left','原位留存率 (%)  ·  色阶 {lo}–100');g.setLabel('bottom',self.xlabel.text())
            for k in range(base+1,d['cycle']+1):
                a=t[t[:,3]==k];color=COLORS[(k-base-1)%len(COLORS)]
                values=a[:,9 if site<0 else 10+site]
                if not np.isfinite(values).any():continue
                g.plot(a[:,0],values,name=f'F{base} → F{k}',connect='finite',
                       pen=pg.mkPen(color,width=self.widthLine),symbol='o',symbolBrush=color,symbolSize=self.dotSize)
            g.setYRange(-2,102,padding=0)
        elif tab==6:self.fill_results()
        elif tab==1:
            j=self.group.currentIndex();mask=d['index'][:,0]==j
            if not mask.any():self.frames.clear();self.tell('本组无符合条件的帧');return
            draw_map(self.frames,d['index'][mask,1],d['bits'][mask]*100,'linear',ids,self.palette.currentText(),'Frame')
        elif tab==0:
            self.summary.setText('平均   '+'   '.join(f'{k} {v:.6g}' if isinstance(v,float) else f'{k} {v}' for k,v in fits[-1]['params'].items() if not k.endswith('SE')) if fits else '点击热力图选择点位。横轴使用实际扫描值，空白表示未采样或无有效数据。')
            label=self.xlabel.text()
            palette=self.palette.currentText()
            if self.last_palette!=palette:
                self.bar.setColorMap(pg.colormap.get(palette));self.last_palette=palette
            key=(metric,self.scale.currentIndex(),palette,label)
            if not self.last_map or self.last_map[0] is not y or self.last_map[1]!=key:
                try:
                    levels=(0,100)
                    if metric=='P2-P1':levels=(-100,100)
                    elif 'Count' in metric:
                        valid=y[np.isfinite(y)]
                        if not len(valid):raise ValueError('没有可用积分，请改选 ROI 积分或原图并重新读取')
                        lo,hi=float(valid.min()),float(valid.max())
                        levels=(lo,hi) if hi>lo else (lo-.5,hi+.5)
                    self.bar.setLevels(levels)
                    self.bar.getAxis('left').setLabel('count' if 'Count' in metric and '/' not in metric else '' if '/' in metric else '%')
                    draw_map(self.map,x,y,['linear','log'][self.scale.currentIndex()],ids,palette,label,levels)
                    self.last_map=(y,key)
                except ValueError as exc:
                    self.map.clear();self.last_map=None;self.summary.setText(str(exc))
            g=self.lines
            if getattr(self,'curve_labels',None)!=(label,metric):
                g.setLabel('bottom',label);g.setLabel('left',self.plotY or ylabel(metric))
                self.curve_labels=(label,metric)
            keep=set()
            def curve(tag,u,v,**style):
                if not np.isfinite(v).any():return
                keep.add(tag)
                if tag in self.curves:self.curves[tag].setData(u,v)
                else:self.curves[tag]=g.plot(u,v,**style)
            if self.raw.isChecked():
                curve('raw',np.repeat(x,len(ids)),y.ravel(),pen=None,symbol='o',symbolSize=4,symbolBrush='#a3b6c9',symbolPen=None)
            for item in list(g.getPlotItem().items):
                if isinstance(item,pg.ErrorBarItem):g.removeItem(item)
            self.resplot.clear();self.resplot.setVisible(self.scanRes.isChecked())
            if self.scanRes.isChecked():
                self.resplot.addLine(y=0,pen=pg.mkPen('#a9b4bf'));self.resplot.setLabel('left','Residual')
            self.target.setEnabled(site>=0);self.targetfit.setEnabled(site>=0)
            for idx in ([-1,site] if site>=0 else [-1]):
                name='Mean' if idx<0 else f'ID{ids[idx]}'
                color=COLORS[int(idx>=0)]
                points=(self.mean if idx<0 else self.target).isChecked()
                line=(self.showfit if idx<0 else self.targetfit).isChecked()
                _,col,se,fit=series(d,metric,None if idx<0 else ids[idx],points and self.scanError.isChecked())
                if points:
                    curve(name,x,col,pen=None,symbol='o' if idx<0 else 'd',symbolSize=self.dotSize,symbolBrush='w',symbolPen=pg.mkPen(color,width=1.6),name=name)
                    errorbars(g,x,col,se,color)
                if line and fit:
                    curve(name+' fit',fit['x'],fit['y'],pen=pg.mkPen(color,width=self.widthLine),antialias=True)
                    if self.scanRes.isChecked():
                        self.resplot.plot(x,col-fitted_values(x,fit),pen=None,symbol='o',symbolSize=5,symbolBrush=color,symbolPen=None)
            for tag in self.curves.keys()-keep:g.removeItem(self.curves.pop(tag))
            g.enableAutoRange()
    def fill_results(self):
        if self.active<0:return
        d=self.data();fits=d['fits'].get(self.metric.currentData(),[])
        tabledata(self.table,[{'ID':k,**f['params']} for k,f in zip([*d['ID'],'Mean'],fits)])
    def clear_hist(self,*args):
        self.histplot.clear();self.htext.clear()
    def hist(self):
        if self.active<0:return
        d=self.data();i=self.site.currentIndex()-1
        if not d['counts'].size:self.tell('请选 ROI 积分并重新读取');return
        c=d['counts'][(d['index'][:,1]-1)%d['cycle']==self.hframe.value()-1]
        if i>=0:c=c[:,i]
        args=(c,['doublegaussian','doublepoisson','poisson'][self.hm.currentIndex()],self.bins.value(),['count','probability','pdf'][self.norm.currentIndex()])
        def done(res):
            x,y,curve,params=res;self.histplot.clear()
            width=np.diff(x).mean() if len(x)>1 else 1.
            self.histplot.setLabel('bottom','ROI count');self.histplot.setLabel('left',self.norm.currentText())
            self.histplot.addItem(pg.BarGraphItem(x=x,height=y,width=width*.94,brush='#7fb6da',pen=None))
            if len(x)==1:
                self.histplot.plot(x,curve,pen=None,symbol='o',symbolBrush='#c86421')
            else:self.histplot.plot(x,curve,pen=pg.mkPen('#c86421',width=2))
            self.htext.setText('    '.join(f'{k} {v:.5g}' if isinstance(v,float) else str(v) for k,v in params.items()))
        self.run(lambda:histogram(*args),done)
    def show_formula(self,*args):
        i=self.models[self.model.currentIndex()]
        self.formula.setText(FORMULAS[i]);self.peaks.setVisible(i>=10)
        self.T.setVisible(i<10);self.T.setEnabled(i==7);self.tlabel.setText('峰数' if i>=10 else '脉冲 T')
    def focus(self):
        self.focused=not self.focused
        if self.focused:self.oldSizes=self.panel.sizes()
        self.library.setVisible(not self.focused);self.settings.setVisible(not self.focused)
        if not self.focused:self.panel.setSizes(self.oldSizes)
        self.focusBtn.setText('恢复布局' if self.focused else '专注图表')
    def edit_note(self):
        if self.active>=0:self.note.setFocus();self.note.selectAll()
    def set_legend(self,n):
        self.legendMode=n;self.draw_compare()
    def mark(self,visible):
        self.marking=True
        for i in range(self.list.count()):
            item=self.list.item(i)
            if not visible or not item.isHidden():item.setCheckState(C.Qt.CheckState.Checked if visible else C.Qt.CheckState.Unchecked)
        self.marking=False;self.sync_checks()
    def toggle_current(self):
        item=self.list.currentItem()
        if item:item.setCheckState(C.Qt.CheckState.Unchecked if item.checkState()==C.Qt.CheckState.Checked else C.Qt.CheckState.Checked)
    def sync_checks(self):
        selected=self.checked()
        self.batchInfo.setText(f'已选 {len(selected)} 组    已缓存 {sum(e["data"] is not None for e in self.entries)} 组')
        self.toggleBtn.setText('移出比较' if self.list.currentRow() in selected else '加入比较')
        if self.tabs.currentIndex() in (3,4,5):self.draw_compare()
    def compare_selected(self):
        self.tabs.setCurrentIndex(3);self.compare()
    def init_comparisons(self,page):
        self.graphs=[];self.tables=[];self.styles={};self.widthLine=2.;self.dotSize=7
        self.showGrid=True;self.fontSize=10;self.plotY='';self.showLegend=True
        self.scope=box([]);self.scope.setMaximumWidth(185);self.scope.setMinimumContentsLength(9)
        self.scope.setSizeAdjustPolicy(Q.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.lineMode=box(['自动','拟合曲线','数据点连线','仅数据点','拟合与连线'])
        self.lineMode.setToolTip('自动模式逐组选择有效拟合，无拟合时连接数据点')
        self.showPoints=check('数据点',True);self.compErr=check('误差棒');self.compRes=check('残差')
        self.traceSite=box(['点位平均']);self.traceSite.setToolTip('按实际 ID 比较同一原子点位')
        self.lineStyle=box(['实线','虚线','点线','点划线']);self.marker=box(['圆形','方形','三角','菱形','加号','交叉'])
        self.colorBtn=button('颜色',self.pick_color);self.visible=check('显示',True)
        self.param=box(['Center']);self.distParam=box(['Center'])
        modes=['原始参数','相对均值 (%)','相对均值差值','相对参考组差值','相对参考组变化 (%)']
        self.kind=box(modes);self.distKind=box(modes)
        self.references=[box([]),box([])]
        self.trend=box(['均值','标准差','相对标准差 (%)'])
        self.distBins=spin(2,150,12);self.distNorm=box(['点位数','概率','PDF'])
        for j,title in enumerate(['曲线比较','参数比较','参数分布']):
            layout=page(title)
            if j==0:
                layout.addLayout(row('点位',self.traceSite,self.showPoints,self.compErr,self.compRes,button('更新比较',self.compare,'blue')))
                layout.addLayout(row('样式',self.scope,self.lineMode,self.lineStyle,self.marker,self.colorBtn,self.visible))
            elif j==1:layout.addLayout(row('比较参数',self.param,self.kind,button('更新比较',self.compare,'blue')))
            else:layout.addLayout(row('分布参数',self.distParam,self.distKind,'分箱',self.distBins,self.distNorm,button('更新比较',self.compare,'blue')))
            if j:
                ref=self.references[j-1];ref.setMaximumWidth(220)
                ref.currentIndexChanged.connect(self.draw_compare)
                ref.setToolTip('以该组为参考，按实际点位 ID 配对')
                if j==2:
                    layout.addLayout(row('参考组',ref,'原始参数趋势',self.trend))
                else:layout.addLayout(row('参考组',ref,'差值按相同点位 ID 计算。下方统计基于原始参数。'))
            g=plot();legend(g);self.graphs.append(g);layout.addWidget(g,5)
            if j==0:
                self.compResidual=plot();self.compResidual.setXLink(g);layout.addWidget(self.compResidual,2);self.compResidual.hide()
            if j==2:
                self.trendPlot=plot();layout.addWidget(self.trendPlot,3)
            t=Q.QTableWidget();t.setMinimumHeight(78);t.setMaximumHeight(165)
            self.tables.append(t);layout.addWidget(t,2)
        self.complot=self.graphs[0];self.stats=self.tables[0]
        self.scope.currentIndexChanged.connect(self.load_style)
        self.traceSite.currentIndexChanged.connect(self.reflect_site)
        for name,w in [('mode',self.lineMode),('line',self.lineStyle),('symbol',self.marker)]:
            w.currentIndexChanged.connect(lambda value,k=name:self.change_style(k,value))
        self.visible.clicked.connect(lambda value:self.change_style('visible',value))
        for w in [self.traceSite,self.param,self.distParam,self.kind,self.distKind,self.distNorm,self.trend]:
            w.currentIndexChanged.connect(self.draw_compare)
        self.distBins.valueChanged.connect(self.draw_compare)
        for w in (self.showPoints,self.compErr,self.compRes):w.toggled.connect(self.draw_compare)
    def reflect_site(self,*args):
        if self.active<0:return
        value=self.traceSite.currentData()
        idx=self.site.findText(f'ID{value}') if value is not None else 0
        self.site.blockSignals(True);self.site.setCurrentIndex(max(0,idx));self.site.blockSignals(False)
    def style_for(self,i):
        return self.entries[i].setdefault('style',dict(mode=0,line=0,symbol=i%4,color=COLORS[i%len(COLORS)],visible=True))
    def load_style(self,*args):
        i=self.scope.currentData()
        s=self.style_for(i) if i is not None and i<len(self.entries) else self.styles
        for w,k in [(self.lineMode,'mode'),(self.lineStyle,'line'),(self.marker,'symbol')]:
            w.blockSignals(True);w.setCurrentIndex(s.get(k,0));w.blockSignals(False)
        self.visible.setChecked(s.get('visible',True))
        self.colorBtn.setEnabled(i is not None)
        self.colorBtn.setStyleSheet('color:white;background:'+s['color'] if i is not None else '')
    def change_style(self,k,value):
        i=self.scope.currentData()
        if i is None:
            self.styles[k]=value
            for j in self.checked():self.style_for(j)[k]=value
        else:self.style_for(i)[k]=value
        self.load_style();self.draw_compare()
    def pick_color(self):
        i=self.scope.currentData()
        if i is None:return
        c=Q.QColorDialog.getColor(G.QColor(self.style_for(i)['color']),self)
        if c.isValid():self.change_style('color',c.name())
    def configure_choices(self,control,items):
        if getattr(control,'options',None)==items:return
        old=control.currentData()
        control.blockSignals(True);control.clear()
        for name,value in items:control.addItem(name,value)
        control.setCurrentIndex(max(0,control.findData(old)));control.blockSignals(False)
        control.options=items
    def compare(self):
        ids=[i for i in self.checked() if self.entries[i]['data'] is None]
        if not ids:self.draw_compare();return
        try:cfg=self.config_for(ids)
        except ValueError as exc:self.tell(exc);return
        def done(items):
            for i,d in items:self.update_entry(i,d)
            self.sync_checks()
        self.run(lambda:[(i,self.read(self.entries[i],cfg)) for i in ids],done)
    def draw_compare(self,*args):
        page=self.tabs.currentIndex()-3
        if not 0<=page<3:return
        metric=self.metric.currentData();g=self.graphs[page];g.clear()
        ids=self.checked();rows=[];datasets=[];keys=set();sites=set()
        for i in ids:
            entry=self.entries[i];d=entry['data']
            if d is None:continue
            label=entry['label'];note=d['note']
            name=[label,note or label,label+(' · '+note if note else '')][self.legendMode]
            datasets.append((i,d,f'{i+1}  {name}'))
            sites.update(map(int,d['ID']))
            if page:
                for fit in d['fits'].get(metric,[]):
                    keys.update(k for k,v in fit['params'].items() if not isinstance(v,str))
        if page==0:
            self.configure_choices(self.scope,[('全部组',None)]+[(name,i) for i,d,name in datasets])
            self.configure_choices(self.traceSite,[('点位平均',None)]+[(f'ID {i}',i) for i in sorted(sites)])
            self.load_style()
            site=self.traceSite.currentData()
            self.compResidual.clear();self.compResidual.setVisible(self.compRes.isChecked())
            if self.compRes.isChecked():
                self.compResidual.addLine(y=0,pen=pg.mkPen('#a9b4bf'))
                self.compResidual.setLabel('left','Residual')
                self.compResidual.setLabel('bottom',self.xlabel.text())
            bottom=self.xlabel.text() if not self.compRes.isChecked() else ''
            left=self.plotY or ylabel(metric)
        else:
            control=[self.param,self.distParam][page-1]
            names=sorted(keys or {'Center'},key=lambda k:(k!='Center',k))
            self.configure_choices(control,[(k,k) for k in names])
            key=control.currentText();relative=[self.kind,self.distKind][page-1].currentIndex()
            ref=self.references[page-1]
            self.configure_choices(ref,[(name,i) for i,d,name in datasets])
            ref.setEnabled(relative>=3)
            reference={}
            if relative>=3 and ref.currentData() is not None:
                base=self.entries[ref.currentData()]['data']
                reference=dict(zip(base['ID'],parameters(base,metric,key)))
            field=[key,key+' deviation (%)',key+' - mean',key+' - reference',key+' vs reference (%)'][relative]
            bottom,left=('Atom site',field) if page==1 else (field,['Sites','Probability','PDF'][self.distNorm.currentIndex()])
        hist=[]
        for i,d,name in datasets:
            style=self.style_for(i);color=style['color'];symbol=SYMBOLS[style['symbol']]
            pen=pg.mkPen(color,width=self.widthLine,style=LINES[style['line']])
            marker=dict(symbol=symbol,symbolSize=self.dotSize,symbolPen=pg.mkPen(color,width=1.5),symbolBrush='w')
            info=dict(Dataset=name,Frames=str(d['pair']))
            if page==0:
                s=series(d,metric,site,self.compErr.isChecked())
                if s is None:rows.append(dict(**info,Status='无此点位'));continue
                x,y,se,fit=s
                mode=style['mode'] or (1 if fit else 2)
                model=fit['params']['ModelKey'] if fit else ''
                status=['','拟合曲线' if fit else '无有效拟合','数据点连线','仅数据点','拟合与连线' if fit else '数据点连线'][mode]
                if not style['visible']:status='已隐藏'
                rows.append(dict(**info,Display=status,Site='Mean' if site is None else site,Field=metric,Model=model,**summarize(y)))
                if not style['visible']:continue
                if self.compErr.isChecked():errorbars(g,x,y,se,color)
                label=name
                if fit and mode in (1,4):
                    g.plot(fit['x'],fit['y'],pen=pen,name=name,antialias=True)
                    label=None
                if mode in (2,4) or self.showPoints.isChecked() or mode==3:
                    connect=mode in (2,4) and np.isfinite(y).sum()>1
                    points=self.showPoints.isChecked() or mode==3 or not connect
                    line=pg.mkPen(color,width=1,style=LINES[1]) if mode==4 and fit else pen
                    g.plot(x,y,pen=line if connect else None,name=label,connect='finite',antialias=True,**(marker if points else {}))
                if self.compRes.isChecked() and fit:
                    residual=y-fitted_values(x,fit)
                    self.compResidual.plot(x,residual,pen=None,**marker)
            else:
                fits=d['fits'].get(metric,[])
                values=parameters(d,metric,key);summary=summarize(values);mu=summary['Mean']
                status='未拟合' if not fits else '无有效参数' if not summary['N'] else '正常'
                if relative==1:
                    if mu==0:status='均值为零'
                    values=100*(values/mu-1) if mu else np.full_like(values,np.nan)
                elif relative==2:values=values-mu
                elif relative>=3:
                    other=np.array([reference.get(k,np.nan) for k in d['ID']])
                    values=values-other
                    if relative==4:values=np.divide(100*values,other,where=other!=0,out=np.full_like(values,np.nan))
                    if not np.isfinite(values).any() and summary['N']:status='无有效参考点'
                rows.append(dict(**info,Field=key,Model=fits[-1]['params'].get('ModelKey','') if fits else '',Status=status,**summary,
                                 Displayed=int(np.isfinite(values).sum()),Mode=field,Reference=ref.currentText() if relative>=3 else ''))
                finite=values[np.isfinite(values)]
                if not len(finite):continue
                if page==1:g.plot(d['ID'],values,pen=pen if len(finite)>1 else None,name=name,connect='finite',antialias=True,**marker)
                else:hist.append((name,finite,pen,color))
        if hist:
            edges=np.histogram_bin_edges(np.concatenate([v for _,v,_,_ in hist]),bins=self.distBins.value())
            for name,v,pen,color in hist:
                counts=np.histogram(v,edges)[0].astype(float)
                if self.distNorm.currentIndex():counts/=len(v)
                if self.distNorm.currentIndex()==2:counts/=np.diff(edges)
                brush=G.QColor(color);brush.setAlpha(32)
                g.plot(edges,counts,stepMode='center',pen=pen,fillLevel=0,brush=brush,name=name,antialias=True)
        if page==2:
            trend=self.trendPlot;trend.clear()
            stat=['Mean','SD','RSD_pct'][self.trend.currentIndex()]
            trend.setLabel('left',stat);trend.getAxis('bottom').setTicks([[(j,str(i+1)) for j,(i,_,_) in enumerate(datasets)]])
            trend.setLabel('bottom','Dataset')
            values=np.array([r[stat] for r in rows],float)
            if np.isfinite(values).any():
                pens=[pg.mkPen(self.style_for(i)['color'],width=1.5) for i,_,_ in datasets]
                trend.plot(np.arange(len(values)),values,pen=pg.mkPen('#9cafc1',width=1.5) if len(values)>1 else None,
                           symbol='o',symbolPen=pens,symbolBrush='w',symbolSize=self.dotSize+1,connect='finite')
            trend.enableAutoRange()
        for i in ids:
            if self.entries[i]['data'] is None:rows.append(dict(Dataset=self.entries[i]['label'],Status='点击更新比较读取'))
        g.setLabel('bottom',bottom);g.setLabel('left',left);g.enableAutoRange()
        tabledata(self.tables[page],rows)
        if not rows:self.tell('请在左侧勾选要比较的数据集')
    def save(self):
        if not self.entries:return
        path,_=Q.QFileDialog.getSaveFileName(self,'保存全部实验','project.awb','Atom Workbench (*.awb)')
        if not path:return
        try:cfg=self.config_for(range(len(self.entries)))
        except ValueError as exc:self.tell(exc);return
        settings=dict(active=self.active,checked=self.checked(),metric=self.metric.currentIndex(),scale=self.scale.currentIndex(),xlabel=self.xlabel.text(),
                      arrangement=[self.arrRule.currentIndex(),self.arrCount.value(),max(0,self.arrFrame.currentIndex()),self.arrRare.isChecked(),self.arrConfigured],
                      styles=[self.style_for(i).copy() for i in range(len(self.entries))],legend=self.legendMode,
                      chart=dict(font=self.fontSize,width=self.widthLine,size=self.dotSize,grid=self.showGrid,
                                 legend=self.showLegend,ylabel=self.plotY,points=self.showPoints.isChecked()))
        entries=list(self.entries)
        source=Path(path).resolve()
        linked=[(i,e) for i,e in enumerate(entries) if e['path']==source and e['index'] is not None]
        expected=linked[0][1]['revision'] if linked else None
        def job():
            items=[self.read(e,cfg) for e in entries]
            revision=save_project(path,items,settings,expected_revision=expected)
            return items,revision
        def saved(result):
            items,revision=result
            for i,e in linked:e.update(index=i,revision=revision)
            for i,d in enumerate(items):self.update_entry(i,d)
        self.run(job,saved)
    def open_project(self,merge):
        path,_=Q.QFileDialog.getOpenFileName(self,'选择 Python 项目','','Atom Workbench (*.awb)')
        if not path:return
        try:info=project_index(path)
        except Exception as err:self.tell('无法打开项目：'+str(err));return
        w=self
        if not merge:
            w=Window();w.setAttribute(C.Qt.WidgetAttribute.WA_DeleteOnClose);Q.QApplication.instance().projects.append(w);w.destroyed.connect(lambda:Q.QApplication.instance().projects.remove(w));w.show()
        try:w.import_project(path,info,merge)
        except ValueError as err:self.tell(err)
    def import_project(self,path,info,merge=False):
        st=info['settings']
        source=Path(path).resolve()
        for entry in self.entries:
            if entry['path']==source and entry['index'] is not None:
                check_revision(info['revision'],entry['revision'])
        for j,label in enumerate(info['names']):
            i=self.register(path,j,label,info['revision'])
            styles=st.get('styles',[])
            if isinstance(styles,list) and j<len(styles) and isinstance(styles[j],dict):
                style=styles[j]
                for k,n in [('mode',5),('symbol',len(SYMBOLS)),('line',len(LINES))]:
                    if type(style.get(k)) is int and 0<=style[k]<n:self.style_for(i)[k]=style[k]
                if type(style.get('visible')) is bool:self.style_for(i)['visible']=style['visible']
                if isinstance(style.get('color'),str) and G.QColor(style['color']).isValid():self.style_for(i)['color']=style['color']
            if not merge and j in st['checked']:self.list.item(i).setCheckState(C.Qt.CheckState.Checked)
        if not merge:
            saved=st.get('arrangement',[])
            if isinstance(saved,list) and len(saved)==5 and all(type(v) is int for v in saved[:3]) and 0<=saved[0]<4:
                self.arrRule.setCurrentIndex(saved[0]);self.arrCount.setValue(max(0,min(saved[1],100000)))
                self.arrRare.setChecked(bool(saved[3]));self.arrConfigured=bool(saved[4])
                self.arrFrame.addItems([f'F{k+3}' for k in range(min(9999,saved[2]+1))])
                self.arrFrame.setCurrentIndex(self.arrFrame.count()-1)
            chart=st.get('chart',{})
            if isinstance(chart,dict):
                for k,attr,lo,hi in [('font','fontSize',7,22),('width','widthLine',.5,6),('size','dotSize',2,20)]:
                    v=chart.get(k)
                    if isinstance(v,(int,float)) and lo<=v<=hi:setattr(self,attr,v if k=='width' else int(v))
                self.plotY=str(chart.get('ylabel',''));self.showGrid=bool(chart.get('grid',True))
                self.showLegend=bool(chart.get('legend',True));self.showPoints.setChecked(bool(chart.get('points',True)))
                if type(st.get('legend')) is int and st['legend'] in (0,1,2):self.legendMode=st['legend']
                self.apply_style()
            self.metric.setCurrentIndex(st['metric']);self.scale.setCurrentIndex(st['scale']);self.xlabel.setText(st['xlabel'])
            self.list.setCurrentRow(st['active'])
        self.tell('目录已加载，点击实验按需读取')
    def export(self,layout='wide'):
        if self.active<0:self.tell('请先读取一个实验');return
        if not isinstance(layout,str):layout='wide'
        d=self.data();metric=self.metric.currentData()
        name=d['name']+('_scan.csv' if layout=='wide' else '_long.csv')
        path,_=Q.QFileDialog.getSaveFileName(self,'导出扫描数据',name,'CSV (*.csv)')
        if path:
            try:export_csv(d,path,metric,layout=layout)
            except (OSError,ValueError) as exc:self.tell(exc);return
            self.tell('已导出扫描数据  '+path)
    def export_checked(self):
        indices=self.checked()
        if not indices:self.tell('请先勾选需要导出的实验');return
        try:cfg=self.config_for(indices)
        except ValueError as exc:self.tell(exc);return
        path,_=Q.QFileDialog.getSaveFileName(self,'每组实验一份扫描表','scans.zip','ZIP (*.zip)')
        if not path:return
        metric=self.metric.currentData()
        def job():
            items=[self.read(self.entries[i],cfg) for i in indices]
            export_scans(items,path,metric)
            return items
        def done(items):
            for i,d in zip(indices,items):self.update_entry(i,d)
            self.sync_checks();self.tell(f'已导出 {len(items)} 份扫描表  '+path)
        self.run(job,done)
    def export_table(self):
        t=self.tables[self.tabs.currentIndex()-3] if self.tabs.currentIndex() in (3,4,5) else self.table
        if self.tabs.currentIndex()==8:t=self.arrTable
        elif self.tabs.currentIndex()==7:t=self.retentionTable
        elif t is self.table:self.fill_results()
        else:self.draw_compare()
        if not t.rowCount():self.tell('当前没有可导出的结果');return
        fields,records=t.export_fields,t.export_records
        path,_=Q.QFileDialog.getSaveFileName(self,'导出表格','parameters.csv','CSV (*.csv)')
        if path:
            with open(path,'w',encoding='utf-8-sig',newline='') as f:
                out=csv.DictWriter(f,fieldnames=fields)
                out.writeheader();out.writerows(records)
    def chart_style(self):
        dialog=Q.QDialog(self);dialog.setWindowTitle('图片样式');form=Q.QFormLayout(dialog)
        font=spin(7,22,self.fontSize);size=spin(2,20,self.dotSize)
        width=Q.QDoubleSpinBox();width.setRange(.5,6);width.setValue(self.widthLine)
        grid=check('显示网格',self.showGrid);leg=check('显示图例',self.showLegend)
        y=Q.QLineEdit(self.plotY);y.setPlaceholderText('留空使用指标名称')
        for title,w in [('坐标字号',font),('线宽',width),('点大小',size),('扫描纵轴标题',y),('',grid),('',leg)]:form.addRow(title,w)
        accept=Q.QDialogButtonBox(Q.QDialogButtonBox.StandardButton.Ok|Q.QDialogButtonBox.StandardButton.Cancel)
        accept.accepted.connect(dialog.accept);accept.rejected.connect(dialog.reject);form.addRow(accept)
        if dialog.exec():
            self.fontSize=font.value();self.dotSize=size.value();self.widthLine=width.value()
            self.showGrid=grid.isChecked();self.showLegend=leg.isChecked();self.plotY=y.text()
            self.apply_style()
    def apply_style(self):
        for g in [self.arrSuccess,self.arrMap,self.arrPlot,self.retentionPlot,self.lines,self.histplot,self.resplot,self.compResidual,self.trendPlot,*self.graphs,self.map,self.frames]:
            if g not in (self.map,self.frames,self.arrMap):g.showGrid(x=self.showGrid,y=self.showGrid,alpha=.12)
            for edge in ('bottom','left'):
                a=g.getAxis(edge);a.setStyle(tickFont=G.QFont('Arial',self.fontSize))
                a.labelStyle['font-size']=f'{self.fontSize+1}pt'
            legend_item=g.getPlotItem().legend
            if legend_item is not None:legend_item.setVisible(self.showLegend)
        self.curves.clear();self.lines.clear();self.curve_labels=None;self.redraw()
    def image(self):
        tab=self.tabs.currentIndex()
        if tab==6:self.tell('请用导出表格保存拟合结果');return
        plots=[[self.map,self.lines,self.resplot],[self.frames],[self.histplot],[self.complot,self.compResidual],[self.graphs[1]],[self.graphs[2],self.trendPlot],[],[self.retentionPlot],[self.arrSuccess,self.arrMap,self.arrPlot]][tab]
        plots=[g for g in plots if not g.isHidden()]
        path,_=Q.QFileDialog.getSaveFileName(self,'导出图表','figure.png','PNG (*.png);;PDF (*.pdf);;SVG (*.svg);;TIFF (*.tif)')
        if path:self.render_chart(plots,path)
    def render_chart(self,plots,path):
        ext=Path(path).suffix.lower()
        if ext in ('.pdf','.svg'):
            self.render_vector(plots,path,ext)
            return
        from pyqtgraph.exporters import ImageExporter
        parts=[]
        for g in plots:
            exporter=ImageExporter(g.scene())
            exporter.parameters()['width']=3*g.width()
            flag=Q.QGraphicsItem.GraphicsItemFlag.ItemIgnoresTransformations
            key=g.getPlotItem().legend
            fixed=bool(key and key.flags() & flag)
            pens=[]
            try:
                if fixed:key.setFlag(flag,False)
                for item in g.listDataItems():
                    pen=item.opts.get('pen')
                    if isinstance(pen,G.QPen):
                        pens.append((item,pen))
                        thick=G.QPen(pen);thick.setWidthF(pen.widthF()*3)
                        item.setPen(thick)
                parts.append(exporter.export(toBytes=True))
            finally:
                for item,pen in pens:item.setPen(pen)
                if fixed:key.setFlag(flag,True)
        margin=30
        w=max(part.width() for part in parts)+2*margin
        h=sum(part.height() for part in parts)+(len(parts)+1)*margin
        img=G.QImage(w,h,G.QImage.Format.Format_RGB32);img.fill(C.Qt.GlobalColor.white)
        painter=G.QPainter(img)
        try:
            y=margin
            for part in parts:
                painter.drawImage(margin,y,part);y+=part.height()+margin
        finally:painter.end()
        img.setDotsPerMeterX(11811);img.setDotsPerMeterY(11811)
        if ext in ('.tif','.tiff'):
            from PIL import Image
            img=img.convertToFormat(G.QImage.Format.Format_RGB888)
            Image.frombytes('RGB',(w,h),img.bits().asstring(img.sizeInBytes()),'raw','RGB',img.bytesPerLine()).save(path,dpi=(300,300))
            self.tell('已导出 300 dpi TIFF')
        else:self.tell('已导出 300 dpi 图片' if img.save(path,'PNG') else '图片保存失败')
    def render_vector(self,plots,path,ext):
        from PyQt6 import QtSvg
        size=C.QSize(max(g.width() for g in plots)+20,sum(g.height()+10 for g in plots)+10)
        if ext=='.svg':
            out=QtSvg.QSvgGenerator();out.setFileName(path)
            out.setSize(size);out.setViewBox(C.QRect(C.QPoint(),size));out.setResolution(96)
        else:
            out=G.QPdfWriter(path);out.setResolution(96)
            out.setPageSize(G.QPageSize(C.QSizeF(size)*.75,G.QPageSize.Unit.Point))
            out.setPageMargins(C.QMarginsF(0,0,0,0))
        p=G.QPainter(out)
        if not p.isActive():self.tell('无法创建图像文件');return
        try:
            p.setRenderHint(G.QPainter.RenderHint.Antialiasing)
            p.fillRect(C.QRect(C.QPoint(),size),G.QColor('white'))
            top=10
            for g in plots:
                g.scene().render(p,C.QRectF(10,top,g.width(),g.height()),C.QRectF(g.rect()))
                top+=g.height()+10
        finally:p.end()
        self.tell('已导出 '+ext.upper())

def main():
    app=Q.QApplication(sys.argv)
    app.projects=[]
    app.setFont(G.QFont('Microsoft YaHei UI',9))
    pg.setConfigOptions(foreground='#34445b',useOpenGL=False)
    w=Window()
    def report(typ,exc,tb):
        w.tell(str(exc));traceback.print_exception(typ,exc,tb)
    sys.excepthook=report
    w.show()
    if '--test' in sys.argv:
        from .smoke import test
        C.QTimer.singleShot(0,lambda:test(app,w,sys.argv[-1]))
    return app.exec()
