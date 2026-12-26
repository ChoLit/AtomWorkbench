import tempfile,traceback,time
from pathlib import Path
import numpy as np
from PyQt6 import QtCore as C
from .core import save_project,project_index,load_dataset,heatmap,batch_atom_count
def test(app,w,log):
    def wait():
        start=time.monotonic()
        while w.worker is not None or w.probe is not None:
            if time.monotonic()-start>60:raise TimeoutError()
            app.processEvents();time.sleep(.02)
        app.processEvents()
    try:
        with tempfile.TemporaryDirectory() as folder:
            d=Path(folder)
            (d/'experiment.json').write_text('{"cycle":2,"status":"running"}')
            with (d/'occupancy.csv').open('w') as f:
                print('global_index,local_index,var_index,var_value,ID0,ID1',file=f)
                for j,x in enumerate([1,2,3,4,5,6,7,10,11]):
                    for k in range(80):
                        v=int(k%2==0 or k<70*np.exp(-((x-5)/2)**2))
                        print(j*80+k+1,k+1,j,x,v,v,sep=',',file=f)
            w.activate(w.register(d));wait()
            assert w.active==0,w.statusBar().currentMessage()
            w.apply_gate('varlist',1,2);wait()
            assert w.retentionTable.rowCount()==9 and w.tabs.currentIndex()==7
            assert w.retentionTable.export_records[1]['MatchedShots']==40
            w.apply_gate(0,1,2);wait()
            assert not len(w.data()['bits'])
            w.tabs.setCurrentIndex(8)
            assert w.arrTable.export_records[0]['TotalShots']==40
            assert w.arrTable.export_records[0]['SuccessShots']>0
            w.tabs.setCurrentIndex(1)
            w.apply_gate(None);wait()
            assert len(w.data()['bits'])==720
            w.apply_sites([1]);wait()
            assert w.data()['ID'].tolist()==[1] and w.site.count()==2
            w.fit(False);wait()
            assert len(w.data()['fits']['P_1_2'])==2
            w.live.setChecked(True)
            (d/'experiment.json').write_text('{"cycle":2,"status":"running","revision":1}')
            w.tick();wait();w.live.setChecked(False)
            assert w.data()['ID'].tolist()==[1]
            w.apply_sites([]);wait()
            assert w.data()['ID'].tolist()==[0,1] and not w.data()['fits']
            w.autofit.setChecked(True);wait()
            assert w.data()['fits']['P_1_2'][-1]['params']['ModelKey']=='gaussian'
            w.model.setCurrentIndex(1);wait()
            assert w.data()['fits']['P_1_2'][-1]['params']['ModelKey']=='lorentzian'
            w.metric.setCurrentIndex(2);wait()
            assert w.data()['fits']['P2'][-1]['params']['ModelKey']=='lorentzian'
            w.model.setCurrentIndex(w.models.index(7))
            w.T.setText('0.5');w.T.setText('0.8');wait()
            assert w.data()['fit_options']['P2']['T']==.8
            w.model.setCurrentIndex(w.models.index(10));w.peaks.setValue(3);wait()
            assert w.data()['fit_options']['P2']['peaks']==3
            w.model.setCurrentIndex(0);w.model.setCurrentIndex(1);w.model.setCurrentIndex(0);wait()
            assert w.data()['fits']['P2'][-1]['params']['ModelKey']=='gaussian'
            w.metric.setCurrentIndex(0);wait()
            w.live.setChecked(True)
            csvfile=d/'occupancy.csv'
            saved=csvfile.read_bytes()
            csvfile.write_bytes(b''.join(saved.splitlines(True)[:241]))
            w.tick();wait()
            assert len(w.data()['Xs'])==3 and 'Mean fit' not in w.curves
            assert '等待更多数据' in w.statusBar().currentMessage()
            csvfile.write_bytes(saved);w.tick();wait()
            assert 'Mean fit' in w.curves and w.data()['fits']['P_1_2'][-1]['params']['FitStatus']=='ok'
            w.live.setChecked(False);w.autofit.setChecked(False);w.peaks.setValue(2)
            w.scale.setCurrentIndex(1);w.site.setCurrentIndex(1)
            w.list.item(0).setCheckState(C.Qt.CheckState.Checked)
            w.T.setText('1e-')
            w.model.setCurrentIndex(w.models.index(7))
            w.fit(False)
            assert w.worker is None and 'T' in w.statusBar().currentMessage()
            w.model.setCurrentIndex(0)
            w.fit(True);wait()
            w.T.setText('1')
            assert abs(w.data()['fits']['P_1_2'][0]['params']['Center']-5)<.1
            saved_fit=w.data()['fits']['P_1_2'];original=w.data()
            (d/'experiment.json').write_text('{"cycle":2,"status":"complete"}')
            w.live.setChecked(True);w.tick();wait();w.live.setChecked(False)
            assert w.data()['status']=='complete' and w.data()['fits']['P_1_2']==saved_fit
            for i in (1,2,3,4,5,6,0):w.tabs.setCurrentIndex(i);app.processEvents()
            assert w.stats.rowCount()==1
            w.tabs.setCurrentIndex(3)
            w.list.item(0).setCheckState(C.Qt.CheckState.Unchecked)
            assert w.stats.rowCount()==0
            w.list.item(0).setCheckState(C.Qt.CheckState.Checked)
            assert w.stats.rowCount()==1
            w.roi.setText('[')
            w.compare();wait()
            w.roi.clear()
            from PyQt6 import QtWidgets as Q
            import csv
            w.tabs.setCurrentIndex(6)
            export=d/'fit.csv'
            dialog=Q.QFileDialog.getSaveFileName
            try:
                Q.QFileDialog.getSaveFileName=lambda *args:(str(export),'')
                w.export_table()
            finally:
                Q.QFileDialog.getSaveFileName=dialog
            with export.open(encoding='utf-8-sig') as stream:
                rows=list(csv.DictReader(stream))
            assert float(rows[-1]['Center'])==saved_fit[-1]['params']['Center']
            try:
                Q.QFileDialog.getSaveFileName=lambda *args:(str(d/'scan.csv'),'')
                w.export()
            finally:Q.QFileDialog.getSaveFileName=dialog
            with (d/'scan.csv').open(encoding='utf-8-sig') as stream:
                scan=list(csv.reader(stream))
            assert scan[0]==['VarList','Mean','SEM','ID0','ID1','Metric','Note']
            assert len(scan)==10 and float(scan[1][2])==0
            w.tabs.setCurrentIndex(0)
            dest=d/'a.awb';save_project(dest,[w.data(),dict(w.data(),name='second')])
            assert np.allclose(load_dataset(dest,0)['P1'],w.data()['P1'])
            other=type(w)()
            other.import_project(dest,project_index(dest))
            assert other.list.count()==2 and other.active==-1
            other.activate(0)
            deadline=time.monotonic()+30
            while other.worker and time.monotonic()<deadline:
                app.processEvents();time.sleep(.01)
            assert other.active==0 and other.data()['fits']['P_1_2']==saved_fit
            save_project(dest,[w.data(),dict(w.data(),name='replacement')])
            try:other.read(other.entries[1],{})
            except ValueError as exc:assert '替换' in str(exc)
            else:raise AssertionError('mixed project revisions')
            other.close()
            with (d/'occupancy.csv').open('a') as f:
                f.write('721,1,9,12,1,1\n722,2,9,12,1,0\n')
            w.live.setChecked(True);w.tick();wait();w.live.setChecked(False)
            assert len(w.data()['Xs'])==10 and 'P_1_2' not in w.data()['fits']
            # Finish a live read after the user has selected another cached experiment.
            i=w.register(d/'cached')
            alternate=dict(w.data(),name='alternate',P_1_2=100-w.data()['P_1_2'])
            w.update_entry(i,alternate)
            (d/'experiment.json').write_text('{"cycle":2,"status":"running"}')
            w.live.setChecked(True)
            w.activate(0,True,True)
            assert w.centralWidget().isEnabled()
            w.activate(i);wait();w.live.setChecked(False)
            assert w.active==i and w.entries[0]['data']['status']=='running'
            for step in range(12):
                w.activate(step%2);app.processEvents()
                expected=w.data()['P_1_2']
                np.testing.assert_allclose(w.curves['Mean'].yData,expected.mean(axis=1))
                np.testing.assert_allclose(w.curves['ID0'].yData,expected[:,0])
                assert len(w.map._atom_pictures)<=6
            w.tabs.setCurrentIndex(6);assert w.table.rowCount()==0
            # The two selected experiments use different X grids and fit availability.
            w.update_entry(i,original)
            w.list.item(i).setCheckState(C.Qt.CheckState.Checked)
            w.tabs.setCurrentIndex(3)
            assert [r['Display'] for r in w.stats.export_records]==['数据点连线','拟合曲线']
            assert [len(v.xData) for v in w.complot.listDataItems()]==[10,401,9]
            w.scope.setCurrentIndex(2);w.lineMode.setCurrentIndex(2)
            assert [len(v.xData) for v in w.complot.listDataItems()]==[10,9]
            w.visible.click();assert len(w.complot.listDataItems())==1
            w.visible.click();w.lineMode.setCurrentIndex(0)
            w.compRes.setChecked(True);w.compErr.setChecked(True)
            assert len(w.compResidual.listDataItems())==1
            app.processEvents()
            for ext in ('png','pdf','svg','tif'):
                out=d/('curves.'+ext)
                w.render_chart([w.complot,w.compResidual],str(out))
                assert out.stat().st_size>1000,ext
            w.traceSite.setCurrentIndex(1)
            assert all(r['Site']==0 for r in w.stats.export_records)
            w.compErr.setChecked(False)
            w.tabs.setCurrentIndex(4);assert w.tables[1].rowCount()==2
            w.tabs.setCurrentIndex(5);assert w.tables[2].rowCount()==2
            w.distNorm.setCurrentIndex(1)
            assert np.isclose(sum(w.graphs[2].listDataItems()[0].yData),1.)
            w.trend.setCurrentIndex(2)
            w.references[1].setCurrentIndex(1);w.distKind.setCurrentIndex(3)
            assert w.tables[2].export_records[1]['Displayed']==2
            w.focus();w.focus()
            w.update_entry(i,alternate);w.mark(False)
            w.list.item(0).setCheckState(C.Qt.CheckState.Checked)
            w.activate(i)
            (d/'experiment.json').write_text('{"cycle":2,"status":"complete"}')
            w.live.setChecked(True);w.tick();wait();w.live.setChecked(False)
            assert w.active==i and w.entries[0]['data']['status']=='complete'
            w.tabs.setCurrentIndex(0)
            for mode in ['linear','log']:
                x,e,z=heatmap([10,1,3,2],np.arange(8).reshape(4,2),mode)
                assert np.allclose((e.mean(1) if mode=='linear' else np.sqrt(e.prod(1))),[1,2,3,10])
            from PIL import Image
            w.roi.setText('[[1,1]]');w.width.setValue(1);w.limits.setText('5')
            w.scale.setCurrentIndex(0)
            for n,(rel,ext) in enumerate([('','tif'),('1','tiff'),('images/1','png'),('images','bmp')]):
                folder=d/f'raw{n}';target=folder/rel;target.mkdir(parents=True)
                Image.new('L',(4,4),10).save(target/('1.'+ext))
                w.activate(w.register(folder));wait()
                assert len(w.data()['bits'])==1
                Image.new('L',(4,4),0).save(target/('2.'+ext))
                w.live.setChecked(True);w.tick();wait();w.live.setChecked(False)
                assert len(w.data()['bits'])==2 and w.data()['P1'][0,0]==50
            w.tabs.setCurrentIndex(2);w.hm.setCurrentIndex(2)
            w.data()['counts'][:]=3
            w.hist();wait()
            assert w.htext.text() and any(item.opts.get('symbol')=='o' for item in w.histplot.listDataItems())
            w.bins.setValue(30)
            assert not w.htext.text()
            w.close();Path(log).write_text('PASS automatic fitting, model/metric changes, rapid edits, insufficient data and recovery, Qt UI, maps, fits, mixed fit/line comparison, site selection, style and visibility, residuals, parameters and distributions, live cache switching, status-only refresh, changed data, project defaults and replacement, pulse validation, live TIFF/PNG/BMP')
        app.exit(0)
    except Exception:
        Path(log).write_text(traceback.format_exc(),encoding='utf8')
        app.exit(1)
