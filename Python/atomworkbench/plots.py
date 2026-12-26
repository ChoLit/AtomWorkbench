def plot_atom_count(x, y, mode='both', fits=None, scale='linear', xlabel='VarList', ids=None, cmap='viridis'):
    """Publication figure; requires matplotlib. Fits are ordered sites then mean."""
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.collections import PolyCollection
    from .core import heatmap,average,scan_arrays
    if mode not in ('both','imagesc','curves'):raise ValueError(mode)
    x,y=scan_arrays(x,y)
    ids=np.arange(y.shape[1]) if ids is None else ids
    if len(ids)!=y.shape[1]:raise ValueError('IDs must match site columns')
    fig,ax=plt.subplots(2 if mode=='both' else 1,1,figsize=(8,6 if mode=='both' else 4),squeeze=False,constrained_layout=True)
    if mode!='curves':
        xs,edges,z=heatmap(x,y,scale)
        a=ax[0,0]
        polygons=[[(l,j-.5),(r,j-.5),(r,j+.5),(l,j+.5)] for l,r in edges for j in range(len(ids))]
        coll=PolyCollection(polygons,cmap=cmap,edgecolors='none')
        coll.set_array(z.ravel());coll.set_clim(0,100)
        a.add_collection(coll);a.set_xscale(scale)
        a.set_xlim(edges[0,0],edges[-1,1]);a.set_ylim(-.5,len(ids)-.5)
        a.set_yticks(np.arange(len(ids)));a.set_yticklabels(ids)
        a.set_ylabel('Atom site');a.set_xlabel(xlabel)
        fig.colorbar(coll,ax=a,label='Probability (%)')
    if mode!='imagesc':
        a=ax[-1,0];a.plot(x,y,'.',color='#97afc7',alpha=.55)
        a.plot(x,average(y),'o',color='#12579c',label='Mean')
        if fits:
            for result in fits[:-1]:a.plot(result['x'],result['y'],color='#97afc7',lw=.7,alpha=.6)
            a.plot(fits[-1]['x'],fits[-1]['y'],color='#12579c',lw=2,label='Mean fit')
        a.set_xlabel(xlabel);a.set_ylabel('Probability (%)');a.legend()
    return fig
