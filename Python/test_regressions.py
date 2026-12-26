"""Offline regressions for the 1.0.1 fixes."""
import json
import tempfile
import unittest
import zipfile
from pathlib import Path
import numpy as np
import atomworkbench as aw


class Regression(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        (self.root/'experiment.json').write_text('{"cycle":2}')
        (self.root/'occupancy.csv').write_text(
            'global_index,local_index,var_index,var_value,ID0\n1,1,0,1,1\n2,2,0,1,1\n')
        self.data = aw.batch_atom_count(self.root)
        self.path = self.root/'project.awb'

    def test_rearrangement(self):
        (self.root/'experiment.json').write_text('{"cycle":3}')
        with (self.root/'occupancy.csv').open('w') as f:
            print('global_index,local_index,var_index,var_value,ID0,ID1,ID2',file=f)
            for j,row in enumerate('000 111 110 000 110 100 000 110 --- 000 101 111 000 010 010 000 --- 111'.split(),1):
                if row!='---':print(j,j,0,2,*row,sep=',',file=f)
        data=aw.select_sites(aw.batch_atom_count(self.root),[0,1])
        filled=aw.filter_atoms(data,'filled')
        self.assertEqual(aw.retention_rows(filled)[0]['MatchedShots'],3)
        r=aw.rearrangement_rows(filled)[0]
        self.assertEqual(r,aw.rearrangement_rows(aw.filter_atoms(data,0))[0])
        self.assertEqual([r[k] for k in ('TotalShots','MissingF2','SuccessShots','MissingLater','CompleteShots')],[6,1,3,1,1])
        self.assertEqual([r[k] for k in ('RearrangementPct','AtomSurvivalPct','ArraySurvivalPct','EndToEndPct')],[50,75,50,100/6])
        self.assertEqual(aw.rearrangement_rows(filled,'strict')[0]['SuccessShots'],2)
        for mode in ('fixed','varlist'):
            result=aw.rearrangement_rows(filled,mode,2)[0]
            self.assertEqual([result[k] for k in ('TotalShots','SuccessShots','CompleteShots','ID2_N','ID2_Kept')],[6,3,1,1,1])
        aw.save_project(self.path,[filled])
        self.assertEqual(aw.rearrangement_rows(aw.load_dataset(self.path,0)),[r])
        empty=aw.rearrangement_rows(aw.select_sites(data,[1,2]))[0]
        self.assertEqual(empty['SuccessShots'],1)
        none=aw.select_sites(data,[])
        none['bits'][:,2]=False
        zero=aw.rearrangement_rows(none)[0]
        self.assertEqual(zero['EndToEndPct'],0)
        self.assertTrue(np.isnan(zero['ArraySurvivalPct']))

    def test_atom_gate(self):
        (self.root/'experiment.json').write_text('{"cycle":4}')
        with (self.root/'occupancy.csv').open('w') as f:
            print('global_index,local_index,var_index,var_value,ID0,ID1',file=f)
            for j,row in enumerate('00 10 01 10 00 11 11 11 00 01 01 00 11 10 00'.split(),1):
                group=int(j>11)
                print(j,j-11*group,group,group+1,*row,sep=',',file=f)
        full=aw.batch_atom_count(self.root)
        d=aw.filter_atoms(full,'varlist')
        t=aw.retention_rows(d)
        self.assertEqual([r['PairedShots'] for r in t],[2,1,1,1])
        self.assertEqual([r['InitialAtoms'] for r in t],[2,1,2,2])
        self.assertEqual([r['SurvivalPct'] for r in t],[50,100,50,0])
        self.assertTrue(np.isnan(t[1]['ID1']))
        d=aw.select_sites(d,[0])
        self.assertEqual(d['retention'][:,9].tolist(),[0,100,100,0])
        d=aw.filter_atoms(d,1,2,4,'sites')
        self.assertEqual(d['P_1_2'].tolist(),[[100],[0]])
        aw.save_project(self.path,[d])
        loaded=aw.load_dataset(self.path,0)
        np.testing.assert_equal(loaded['retention'],d['retention'])
        d=aw.filter_atoms(loaded,0)
        self.assertTrue(np.isnan(d['retention'][:,9]).all())
        restored=aw.select_sites(aw.filter_atoms(d),[])
        for key in ('ID','index','bits','P_1_2','pair'):np.testing.assert_equal(restored[key],full[key])

    def test_analysis_sites(self):
        (self.root/'experiment.json').write_text('{"cycle":2,"roi":[[1,2],[3,4],[5,6]],"threshold":[1,2,3]}')
        (self.root/'roi_counts.csv').write_text(
            'global_index,local_index,var_index,var_value,ID0,ID1,ID2\n1,1,0,1,5,6,7\n2,2,0,1,2,3,0\n')
        full=aw.batch_atom_count(self.root,source='counts')
        subset=aw.select_sites(full,[2,0])
        self.assertEqual(subset['ID'].tolist(),[0,2])
        self.assertEqual(subset['P_1_2'].tolist(),[[100,0]])
        self.assertEqual(subset['roi'].tolist(),[[1,2],[5,6]])
        self.assertEqual(subset['threshold'].tolist(),[1,3])
        aw.export_csv(subset,self.root/'scan.csv')
        scan=(self.root/'scan.csv').read_text(encoding='utf-8-sig').splitlines()
        self.assertEqual(scan[0].split(',')[3:5],['ID0','ID2'])
        self.assertEqual(float(scan[1].split(',')[1]),50)
        with self.assertRaises(ValueError):aw.select_sites(subset,[0,4])
        aw.save_project(self.path,[subset])
        loaded=aw.load_dataset(self.path,0)
        self.assertEqual(loaded['ID'].tolist(),[0,2])
        self.assertEqual(aw.select_sites(loaded,[1])['counts'].tolist(),[[6],[3]])
        np.testing.assert_equal(aw.select_sites(loaded,[])['bits'],full['bits'])

    def test_manifest_gap_and_roi(self):
        from PIL import Image
        folder=self.root/'images'/'1'
        folder.mkdir(parents=True)
        lines=['global_index,local_index,var_index,var_value,filename']
        for j in (1,3,4):
            image=Image.new('L',(6,6))
            image.putpixel((1,1),10 if j!=4 else 0)
            image.putpixel((4,4),10 if j==3 else 0)
            image.save(folder/f'{j}.tif')
            lines.append(f'{j},{j},0,1,images/1/{j}.tif')
        (self.root/'frames.csv').write_text('\n'.join(lines)+'\n')
        (self.root/'ROI.csv').write_text('id,x,y,width_px\n0,1,1,1\n')
        (self.root/'Threshold.csv').write_text('id,threshold\n0,5\n')
        raw=aw.batch_atom_count(self.root,source='images')
        np.testing.assert_array_equal(raw['index'][:,1],[1,3,4])
        self.assertEqual(raw['P_1_2'][0,0],0)
        for kw in [dict(roi=[[4,4]]),dict(width=3)]:
            data=aw.batch_atom_count(self.root,**kw)
            self.assertEqual(data['source'],'images')
            self.assertEqual(data['P_1_2'][0,0],0)
            for source in ('occupancy','counts'):
                with self.assertRaises(ValueError):
                    aw.batch_atom_count(self.root,source=source,**kw)

    def test_partial_folder_and_replacement(self):
        for n in (1,2):
            folder=self.root/'images'/str(n)
            folder.mkdir(parents=True)
            (folder/'occupancy.csv').write_text(
                'global_index,local_index,var_index,var_value,ID0\n'
                f'1,1,0,{n},1\n2,2,0,{n},1\n')
            if n==2:
                with self.assertRaisesRegex(ValueError,'group.json'):
                    aw.batch_atom_count(self.root)
            (folder/'group.json').write_text(json.dumps(dict(var_value=n,var_index=0,cycle=2)))
        np.testing.assert_array_equal(aw.batch_atom_count(self.root)['Xs'],[1,2])

    def test_variable_recovery_and_index_conflicts(self):
        (self.root/'experiment.json').write_text('{"cycle":2,"variables":[41]}')
        head='global_index,local_index,var_index,var_value,ID0\n'
        file=self.root/'occupancy.csv'
        file.write_text(head+'1,1,0,,1\n2,2,0,NaN,1\n')
        self.assertEqual(aw.batch_atom_count(self.root)['Xs'].tolist(),[41])
        for second in ('1,2,0,1,1','2,2,0,2,1'):
            file.write_text(head+'1,1,0,1,1\n'+second+'\n')
            with self.assertRaises(ValueError):
                aw.batch_atom_count(self.root)

    def test_project_calibration_arrays(self):
        self.data['config']=dict(roi=np.array([[1,2],[2,3]]),threshold=np.array([5.,7.]))
        aw.save_project(self.path,[self.data])
        saved=aw.load_dataset(self.path,0)
        for key,value in self.data['config'].items():
            np.testing.assert_array_equal(saved['config'][key],value)

    def test_incremental_site_fits(self):
        x=np.linspace(-4,4,15)
        y=np.column_stack([np.exp(-x*x),np.exp(-(x-1)**2)])
        old=aw.fit_atom_count(x,y)
        updated=y.copy()
        updated[6,1]+=.01
        new=aw.fit_atom_count(x,updated,_previous=(x,y,old))
        self.assertIs(new[0],old[0])
        self.assertIsNot(new[1],old[1])
        self.assertIsNot(new[2],old[2])
        self.assertEqual(new,aw.fit_atom_count(x,updated))

    def test_scan_shape_and_gaussian(self):
        x = np.linspace(-8,8,101)
        y = 4+73*np.exp(-4*np.log(2)*((x-1.5)/3.2)**2)
        matrix = np.column_stack([y,y+10])
        for f in aw.fit_atom_count(x,matrix):
            self.assertAlmostEqual(f['params']['Center'],1.5,places=6)
            self.assertAlmostEqual(f['params']['FWHM'],3.2,places=6)
        for fn in (aw.fit_atom_count,aw.heatmap,aw.plot_atom_count):
            with self.assertRaises(ValueError):
                fn(x,matrix.T)
        with self.assertRaises(ValueError):
            aw.fit_atom_count(x.reshape(1,101,1),y)

    def test_comparison_by_id_and_fit_basis(self):
        from atomworkbench.comparison import series,fitted_values
        x=np.linspace(-5,5,21)
        y=10+80*np.exp(-4*np.log(2)*((x-1)/3)**2)
        data=dict(Xs=x,ID=np.array([17,3]),P1=np.column_stack([y,y+1]),fits={})
        data['fits']['P1']=aw.fit_atom_count(x,data['P1'])
        _,v,se,f=series(data,'P1',None,True)
        np.testing.assert_allclose(se,.5)
        np.testing.assert_allclose(fitted_values(x,f),v,atol=1.e-5)
        _,v,_,f=series(data,'P1',3)
        np.testing.assert_allclose(v,y+1)
        np.testing.assert_allclose(fitted_values(x,f),v,atol=1.e-5)
        self.assertIsNone(series(data,'P1',0))
        data['fits']['P1'][1]['params']['FitStatus']='failed'
        self.assertIsNone(series(data,'P1',3)[3])

    def test_matlab_export(self):
        import csv
        y=np.array([[10,20,30],[10,np.nan,30],[10,np.nan,np.nan],[np.nan]*3])
        d=dict(self.data,Xs=np.array([1,2,3,10]),ID=np.array([3,7,20]),P1=y,note='测试, abc')
        path=self.root/'scan.csv'
        aw.export_csv(d,path,'P1')
        with path.open(encoding='utf-8-sig') as f:rows=list(csv.reader(f))
        self.assertEqual(rows[0],['VarList','Mean','SEM','ID3','ID7','ID20','Metric','Note'])
        self.assertEqual(rows[1][-2:],['F1  占据率 (%)',d['note']])
        np.testing.assert_allclose(np.asarray([r[:3] for r in rows[1:]],float),
            [[1,20,10/np.sqrt(3)],[2,20,10],[3,10,np.nan],[10,np.nan,np.nan]],equal_nan=True)
        aw.export_scans([d,self.data],self.root/'all.zip','P1')
        with zipfile.ZipFile(self.root/'all.zip') as z:
            self.assertEqual(len(z.namelist()),2)
            self.assertEqual(z.read(z.namelist()[0]),path.read_bytes())
        aw.export_csv(self.data,path,layout='long')
        self.assertEqual(path.read_text(encoding='utf-8-sig').splitlines()[0],'VarList,ID,P1,P2,P_1_2,Note')

    def test_derived_metrics_and_legacy_snapshot(self):
        d=dict(self.data,counts=np.array([[2.],[5.]]))
        d=aw.analyze(d,(1,2))
        self.assertEqual(d['Count2-Count1'][0,0],3)
        self.assertEqual(d['Count2/Count1'][0,0],2.5)
        old={k:v for k,v in d.items() if 'Count' not in k}
        aw.save_project(self.path,[old])
        restored=aw.load_dataset(self.path,0)
        self.assertEqual(restored['Count2'][0,0],5)
        d['counts'][0]=0
        self.assertTrue(np.isnan(aw.analyze(d,(1,2))['Count2/Count1'][0,0]))

    def test_integer_rules(self):
        for key,values in [('width',[0,4,5.9,True]),('cycle',[0,2.9,-2,False]),
                           ('pair',[(1.2,2),(0,1),(2,2),(1,3),()])]:
            for value in values:
                with self.subTest(key=key,value=value),self.assertRaises(ValueError):
                    aw.batch_atom_count(self.root,**{key:value})
        with self.assertRaises(ValueError):
            aw.analyze(self.data,(1,1.5))
        self.assertEqual(aw.batch_atom_count(self.root,width='5',cycle=2.0)['width'],5)
        (self.root/'experiment.json').write_text('{"cycle":2.9}')
        with self.assertRaises(ValueError):
            aw.batch_atom_count(self.root)

    def test_equivalent_frames(self):
        self.data['fits']={'P1':['fit']}
        self.assertEqual(aw.analyze(self.data,(1,2))['fits'],self.data['fits'])
        self.assertEqual(aw.analyze(self.data,(2,1))['fits'],{})

    def test_project_revision_and_defaults(self):
        rev = aw.save_project(self.path,[self.data])
        settings = aw.project_index(self.path)['settings']
        self.assertEqual(settings['checked'],[])
        self.assertEqual(settings['active'],0)
        new = aw.save_project(self.path,[self.data],expected_revision=rev)
        self.assertNotEqual(new,rev)
        with self.assertRaises(ValueError):
            aw.load_dataset(self.path,0,expected_revision=rev)
        with self.assertRaises(ValueError):
            aw.save_project(self.path,[self.data],expected_revision=rev)
        self.assertEqual(aw.project_index(self.path)['revision'],new)

    def test_legacy_archive_without_id(self):
        aw.save_project(self.path,[self.data])
        with zipfile.ZipFile(self.path) as z:
            payload = z.read('0.npz')
        def legacy(name):
            with zipfile.ZipFile(self.path,'w') as z:
                z.writestr('0.npz',payload)
                z.writestr('index.json',json.dumps(dict(names=[name],version=1,settings={})))
        legacy('a')
        info = aw.project_index(self.path)
        self.assertEqual(info['settings']['scale'],0)
        aw.load_dataset(self.path,0,expected_revision=info['revision'])
        legacy('b')
        with self.assertRaises(ValueError):
            aw.load_dataset(self.path,0,expected_revision=info['revision'])


if __name__=='__main__':
    unittest.main()
