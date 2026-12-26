from pathlib import Path
import numpy as np
from PIL import Image
import tempfile,sys
import atomworkbench as aw

def run():
    with tempfile.TemporaryDirectory() as folder:
        p=Path(folder)
        for name in ('1','2','3','10'):
            d=p/name;d.mkdir()
            for i in range(6):
                im=np.zeros((64,64),np.uint16)
                im[22,20]=100 if i%2==0 else 0
                im[42,40]=300 if i%2 else 0
                Image.fromarray(im).save(d/f'frame{i}.tif')
        r=aw.batch_atom_count(p,sites=2)
        assert np.array_equal(r['Xs'],[1,2,3,10])
        np.testing.assert_allclose(r['P1'],50)
        assert np.array_equal(r['roi'],[[20,22],[40,42]])
        r=aw.batch_atom_count(p,cycle=2,pair=(1,2),width=5,threshold=[[20,20],[100,200]],roi=[[20,22],[40,42]])
        assert r['P_1_2'][0,0]==0 and np.isnan(r['P_1_2'][0,1])
        aw.export_csv(r,p/'test.csv')
        try:aw.batch_atom_count(p,width=4)
        except ValueError:pass
        else:raise AssertionError()
        random=np.random.default_rng(5)
        counts=np.r_[random.poisson(20,500),random.poisson(70,500)]
        for model in ('doublegaussian','doublepoisson','poisson'):
            x,y,curve,params=aw.histogram(counts,model,30,'probability')
            assert np.isclose(y.sum(),1) and np.all(np.isfinite(curve))
        x,e,z=aw.heatmap([10,1,3,2],np.array([[10],[1],[3],[2]]))
        assert np.allclose(z[:,0],x) and e[2,1]<e[3,0]
        assert np.allclose(aw.heatmap([1,2,2],[[5],[10],[20]])[2][:,0],[5,15])
        print('PASS image integration, detection, site/frame thresholds, heatmap coordinates, histogram, export')
if __name__=='__main__':run()
