import numpy as np
from collections import OrderedDict
import pyqtgraph as pg
from PyQt6 import QtCore as C, QtGui as G
from .core import heatmap

class Cells(pg.GraphicsObject):
    def __init__(self,bounds,z,cmap):
        super().__init__()
        self.area=C.QRectF(bounds[0,0],-.5,bounds[-1,1]-bounds[0,0],z.shape[1])
        self.pic=G.QPicture()
        brush=G.QPainter(self.pic)
        brush.setPen(C.Qt.PenStyle.NoPen)
        lut=cmap.getLookupTable(0.,1.,256)
        try:
            colors=[G.QColor(*map(int,rgb)) for rgb in lut]
            levels=np.clip(np.nan_to_num(z)*2.55,0,255).astype(np.uint8)
            for i,(lo,hi) in enumerate(bounds):
                for j in np.flatnonzero(np.isfinite(z[i])):
                    brush.setBrush(colors[levels[i,j]])
                    brush.drawRect(C.QRectF(lo,j-.5,hi-lo,1))
        finally:brush.end()
    def boundingRect(self):return self.area
    def paint(self,painter,*args):self.pic.play(painter)

def draw_map(plot,x,y,scale='linear',ids=None,palette='viridis',label='VarList',levels=(0,100)):
    xs,edges,z=heatmap(x,y,scale)
    if levels!=(0,100):z=(z-levels[0])*(100/(levels[1]-levels[0]))
    if scale=='log':edges=np.log10(edges)
    u=edges.mean(axis=1)
    ids=np.arange(z.shape[1]) if ids is None else ids
    axiskey=(scale,xs.tobytes(),tuple(ids),label)
    previous=getattr(plot,'_atom_image',None)
    if len(xs)>1 and np.allclose(edges[1:,0],edges[:-1,1],rtol=0,atol=1e-12) and np.allclose(np.diff(u),np.diff(u)[0]):
        img=previous if isinstance(previous,pg.ImageItem) else pg.ImageItem(axisOrder='col-major')
        img.setImage(z,autoLevels=False,levels=(0,100))
        if getattr(img,'_palette',None)!=palette:
            img.setColorMap(pg.colormap.get(palette))
            img._palette=palette
        img.setRect(C.QRectF(edges[0,0],-.5,edges[-1,1]-edges[0,0],z.shape[1]))
    else:
        # Cache only small sparse pictures. Include values, not just the dataset name.
        cache=plot.__dict__.setdefault('_atom_pictures',OrderedDict())
        key=(axiskey,palette,z.tobytes()) if z.size<=8192 else None
        img=cache.pop(key,None)
        if img is None:img=Cells(edges,z,pg.colormap.get(palette))
        if key is not None:
            cache[key]=img
            if len(cache)>6:cache.popitem(last=False)
    if previous is not img or img.scene() is None:
        plot.clear()
        plot.addItem(img)
        plot._atom_image=img
    if getattr(plot,'_atom_axes',None)!=axiskey:
        ticks=np.unique(np.linspace(0,len(u)-1,min(10,len(u)),dtype=int))
        plot.getAxis('bottom').setTicks([[(u[i],f'{xs[i]:g}') for i in ticks]])
        plot.getAxis('left').setTicks([[(j,str(ids[j])) for j in range(0,len(ids),max(1,len(ids)//12))]])
        plot.setLabel('bottom',label+('  (log)' if scale=='log' else ''))
        plot.setLabel('left','Atom site')
        plot._atom_axes=axiskey
    plot.setRange(xRange=(edges[0,0],edges[-1,1]),yRange=(-.5,len(ids)-.5),padding=0)
    return img
