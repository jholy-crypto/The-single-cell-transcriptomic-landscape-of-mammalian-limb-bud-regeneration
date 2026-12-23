"""SOX10 bilateral projection analysis. Run in Spyder or as a script."""
import sys, json, csv, io, tempfile, shutil, os
from scipy.stats import pearsonr, spearmanr
from pathlib import Path
import numpy as np
import tifffile
from scipy.ndimage import affine_transform, distance_transform_edt
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.backends.qt_compat import QtWidgets as Q, QtCore, QtGui
from matplotlib.path import Path as MPath
from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgb
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
from matplotlib.font_manager import FontProperties
from matplotlib.transforms import Bbox
from matplotlib import colormaps


SIDE_NAMES = ('cut', 'contralateral')
SIDE_COLORS = ('#ff00ff', '#00d900')
METHODS = ('Landmark → signal', 'Contralateral pattern (include self)',
           'Contralateral pattern (exclude own pixel)', 'Injury correlation — selected tissue',
           'Injury correlation — whole image')


def load_sox10(path, load_stacks=True, load_measurements=True):
    """Read an editable .sox10 archive into ordinary Python dictionaries and NumPy arrays.

    Set load_stacks=False or load_measurements=False for large datasets. The manifest
    always includes metadata, ROI coordinates, analysis definitions and figure styles.
    No pickle or executable objects are loaded.
    """
    import zipfile
    with zipfile.ZipFile(path) as z:
        manifest=json.loads(z.read('manifest.json'))
        if manifest.get('version')!=12:raise ValueError('Unsupported session version.')
        result={'manifest':manifest,'arrays':{},'measurements':{}}
        for name in z.namelist():
            if name.endswith('.npy') and (load_stacks or name.startswith(('projection','base'))):
                with z.open(name) as f:result['arrays'][name[:-4]]=np.load(f,allow_pickle=False)
        if load_measurements:
            for run in manifest['runs']:
                with np.load(io.BytesIO(z.read('runs/'+run['id']+'.npz')),allow_pickle=False) as a:
                    result['measurements'][run['id']]={k:a[k] for k in a.files}
    return result


def panel_norm(data):
    finite = np.asarray(data)[np.isfinite(data)]
    if not finite.size: return Normalize(0, 1)
    lo, hi = float(finite.min()), float(finite.max())
    return Normalize(lo, hi)

def distance_image(ax, data, **kwargs):
    norm = panel_norm(data)
    # Constant maps have no distance gradient. Use a single actual-value tick.
    constant = norm.vmin == norm.vmax
    value = norm.vmin
    if constant:
        delta = max(abs(value)*.01, 1e-6)
        norm = Normalize(value-delta, value+delta)
    cmap=colormaps['viridis'].copy(); cmap.set_bad('black'); im = ax.imshow(np.ma.masked_invalid(data), cmap=cmap, norm=norm, **kwargs)
    if constant: im._constant_distance = value
    return im

def distance_colorbar(fig, im, ax, label='Distance (µm)'):
    cb = fig.colorbar(im, ax=ax, label=label)
    if hasattr(im, '_constant_distance'): cb.set_ticks([im._constant_distance])
    return cb


def scale_length(width_um):
    target = width_um * .24
    decade = 10 ** np.floor(np.log10(target))
    return max(v * decade for v in (.5, 1, 2, 5, 10) if v * decade <= target)

def add_scale(ax, sx, requested=0):
    width = abs(np.diff(ax.get_xlim())[0]) * sx
    if width <= 0:return
    length = requested if 0 < requested <= width * .8 else scale_length(width)
    bar = AnchoredSizeBar(ax.transData, length / sx, f'{length:g} µm', 'lower right', pad=.45, borderpad=.5, sep=4, color='white', frameon=True, size_vertical=0, fontproperties=FontProperties(size=10, weight='bold'), label_top=True)
    bar.patch.set_facecolor('black'); bar.patch.set_edgecolor('none'); bar.patch.set_alpha(.75)
    bar.set_zorder(20); ax.add_artist(bar)


def transform(vol, spacing, angles, shift):
    if not np.any(angles) and not np.any(shift):return vol
    # Coordinate order Z,Y,X; rotation vector components about array axes.
    s = np.diag(spacing)
    r = Rotation.from_euler('xyz', angles, degrees=True).as_matrix()
    m = np.linalg.inv(s) @ r.T @ s
    c = (np.array(vol.shape)-1)/2
    offset = c-m@c-np.linalg.inv(s)@r.T@np.asarray(shift)
    return affine_transform(vol, m, offset=offset, order=1, mode='constant', cval=0, output=np.float32, prefilter=False)


def read_stack(path, channel=0):
    with tifffile.TiffFile(path) as t:
        a=t.series[0].asarray(); axes=t.series[0].axes
    for ax in ('T','C','S'):
        if ax in axes:
            i=axes.index(ax); idx=channel if ax in ('C','S') else 0
            if idx>=a.shape[i]: raise ValueError(f'Channel {idx} unavailable in {axes} {a.shape}')
            a=np.take(a,idx,axis=i); axes=axes[:i]+axes[i+1:]
    if a.ndim==2: a=a[None]; axes='ZYX'
    if a.ndim!=3: raise ValueError(f'Expected one ZYX stack, got {axes} {a.shape}')
    if set(axes)==set('ZYX'): a=np.transpose(a,[axes.index(k) for k in 'ZYX'])
    elif axes not in ('QYX','IYX'): raise ValueError(f'Unsupported TIFF axes {axes}; convert to ZYX first.')
    if np.issubdtype(a.dtype,np.floating) and not np.isfinite(a).all(): raise ValueError('Stack contains non-finite values.')
    return a








def injury_mask(shape, vertices, filled=False):
    v=np.asarray(vertices,dtype=float)
    if len(v)<(3 if filled else 2):raise ValueError('Draw at least 3 polygon vertices or 2 line vertices.')
    mask=np.zeros(shape,bool)
    if filled:
        y,x=np.indices(shape); mask=MPath(v).contains_points(np.column_stack((x.ravel(),y.ravel())),radius=1e-8).reshape(shape)
        v=np.vstack((v,v[0]))
    for a,b in zip(v[:-1],v[1:]):
        n=max(2,int(np.ceil(np.max(np.abs(b-a))*2))+1)
        xy=np.rint(np.linspace(a,b,n)).astype(int); x,y=xy.T
        valid=(x>=0)&(x<shape[1])&(y>=0)&(y<shape[0]); mask[y[valid],x[valid]]=True
    if not mask.any():raise ValueError('Injury annotation is outside the image.')
    return mask


def rectangle_vertices(a,b,spacing,square=False):
    a=np.asarray(a,float); delta=np.asarray(b,float)-a
    if square:
        scale=np.asarray(spacing[1:])[::-1]; length=min(abs(delta)*scale)
        delta=np.sign(delta)*length/scale
    x,y=a; u,v=a+delta
    if x==u or y==v: raise ValueError('Drag a nonzero rectangle.')
    return [(x,y),(u,y),(u,v),(x,v)]






def correlation_summary(x,y):
    good=np.isfinite(x)&np.isfinite(y); x=x[good]; y=y[good]
    if len(x)<2 or np.ptp(x)==0 or np.ptp(y)==0:return len(x),None,None
    return len(x),float(pearsonr(x,y).statistic),float(spearmanr(x,y).statistic)




def median_profile(x, y, width):
    """Fixed physical bins [k*w,(k+1)*w); width=0 groups exact distances."""
    if not np.isfinite(width) or width < 0: raise ValueError('Invalid bin width.')
    x=np.asarray(x); y=np.asarray(y)
    good=np.isfinite(x)&np.isfinite(y)&(x>=0); x=x[good]; y=y[good]
    if not len(x): return np.empty((0,7))
    keys=np.floor(x/width).astype(np.int64) if width else x
    order=np.argsort(keys,kind='stable'); keys=keys[order]; y=y[order]
    starts=np.r_[0,np.flatnonzero(keys[1:]!=keys[:-1])+1]; ends=np.r_[starts[1:],len(keys)]
    rows=[]
    for start,end in zip(starts,ends):
        k=keys[start]; lo=float(k*width if width else k); hi=lo+width
        q1,med,q3=np.percentile(y[start:end],[25,50,75])
        rows.append((lo,hi,(lo+hi)/2,end-start,med,q1,q3))
    return np.asarray(rows,dtype=float)


def draw_median_profile(ax, rows, width, color, label='Median profile', band=False):
    if not len(rows): return
    # Do not connect across unoccupied physical bins.
    cuts=np.flatnonzero(rows[1:,0]-rows[:-1,0]>width*1.00001)+1 if width else []
    for j,part in enumerate(np.split(rows,cuts)):
        ax.plot(part[:,2],part[:,4],color=color,linewidth=2,marker='o',markersize=3,label=label if j==0 else None,zorder=5)
        if band: ax.fill_between(part[:,2],part[:,5],part[:,6],color=color,alpha=.16,label='25–75% interval' if j==0 else None)


def csv_to_excel(folder):
    from openpyxl import Workbook
    wb=Workbook(write_only=True)
    for path in sorted(folder.glob('*.csv')):
        with path.open(newline='',encoding='utf-8-sig') as f:
            reader=csv.reader(f); header=next(reader,None)
            if header is None:continue
            part=1; ws=wb.create_sheet(path.stem[:26]); ws.append(header); count=1
            for row in reader:
                if count>=1048576:
                    part+=1; ws=wb.create_sheet(path.stem[:24]+'_'+str(part)); ws.append(header); count=1
                def convert(v):
                    if not v:return None
                    try:return int(v)
                    except ValueError:
                        try:
                            n=float(v); return n if np.isfinite(n) else None
                        except ValueError:return v
                ws.append([convert(v) for v in row]); count+=1
    wb.save(folder/'measurements.xlsx')


def transform_projection(im, spacing, angle, shift):
    a=np.deg2rad(angle); r=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
    scale=np.diag(spacing[1:]); m=np.linalg.inv(scale)@r.T@scale
    c=(np.array(im.shape)-1)/2
    return affine_transform(im,m,offset=c-m@c-np.linalg.inv(scale)@r.T@shift,order=1,output=np.float32,prefilter=False)


def reduce_stack(a, factors, method):
    fz,fy,fx=map(int,factors); nz,ny,nx=np.array(a.shape)//factors
    out=np.empty((nz,ny,nx),np.float32)
    for z in range(nz):
        block=a[z*fz:(z+1)*fz,:ny*fy,:nx*fx].reshape(fz,ny,fy,nx,fx)
        out[z]=block.max(axis=(0,2,4)) if method=='Maximum' else block.mean(axis=(0,2,4),dtype=np.float32)
    return out


def cloud(a,spacing):
    step=max(1,int(np.ceil((a.size/700000)**(1/3))))
    b=a[::step,::step,::step]; positive=b[b>0]
    if not len(positive):return np.empty((0,3))
    t=np.percentile(positive,75); pts=np.argwhere((b>=t)&(b>0))
    if len(pts)>12000:pts=pts[np.random.default_rng(42).choice(len(pts),12000,replace=False)]
    return ((pts*step-(np.array(a.shape)-1)/2)*spacing)[:,::-1]


class Alignment3D(Q.QDialog):
    def __init__(self,parent):
        super().__init__(parent); self.owner=parent; self.setWindowTitle('Direct 3D tissue alignment'); self.resize(1000,760)
        self.setModal(True); layout=Q.QVBoxLayout(self); row=Q.QHBoxLayout(); layout.addLayout(row)
        self.mode=Q.QComboBox(); self.mode.addItems(['Rotate tissue','Move tissue','Orbit camera','Roll tissue']); row.addWidget(self.mode)
        parent.button(row,'Apply alignment and close',self.commit); parent.button(row,'Cancel',self.reject)
        layout.addWidget(Q.QLabel('Left-drag to rotate/move tissue. Orbit mode changes camera only.\nIn bilateral mode: cut = movable, contralateral = fixed (chosen tissue colors).'))
        self.fig=Figure(); self.canvas=FigureCanvasQTAgg(self.fig); layout.addWidget(self.canvas); parent.enable_copy_menu(self.canvas)
        self.ax=self.fig.add_subplot(111,projection='3d'); self.ax.set_proj_type('ortho'); self.ax.set(xlabel='X µm',ylabel='Y µm',zlabel='Z µm'); self.ax.view_init(25,-60)
        o=parent; self.stage=o.stage
        if self.stage:
            mid=o.split.value(); n=min(mid,o.vol.shape[2]-mid); left=o.vol[:,:,mid-n:mid][:,:,::-1]; right=o.vol[:,:,mid:mid+n]; a,b=(left,right) if o.inj.currentIndex()==0 else (right,left)
            q=cloud(b,o.spacing); template=self.ax.scatter(*q.T,c=o.side_colors[1],s=2,alpha=.35,depthshade=False)
            toggle=Q.QCheckBox('Show control template'); toggle.setChecked(True); row.addWidget(toggle); toggle.toggled.connect(lambda v:(template.set_visible(v),self.canvas.draw_idle()))
        else:a=o.raw
        self.points=cloud(a,o.spacing); self.r=Rotation.from_euler('xyz',(o.sideangles if self.stage else o.angles),degrees=True); self.t=(o.sideshift if self.stage else o.shift).copy()
        self.artist=self.ax.scatter(*self.current().T,c=o.side_colors[0],s=2,alpha=.65,depthshade=False)
        self.extent=max(float(np.max(np.array(a.shape)*o.spacing))/2,1); self.ax.set(xlim=(-self.extent,self.extent),ylim=(-self.extent,self.extent),zlim=(-self.extent,self.extent)); self.ax.set_box_aspect((1,1,1)); self.ax.disable_mouse_rotation(); self.drag=None
        for ev,fn in [('button_press_event',self.press),('motion_notify_event',self.move),('button_release_event',self.release),('scroll_event',self.zoom)]:self.canvas.mpl_connect(ev,fn)
    def current(self):return (self.r.apply(self.points[:,::-1])+self.t)[:,::-1] if len(self.points) else self.points
    def basis(self):
        az,el=np.deg2rad([self.ax.azim,self.ax.elev]); right=np.array([-np.sin(az),np.cos(az),0]); up=np.array([-np.sin(el)*np.cos(az),-np.sin(el)*np.sin(az),np.cos(el)]); normal=np.cross(right,up); return right,up,normal
    def press(self,e):
        if e.inaxes==self.ax and e.button==1:self.drag=(e.x,e.y)
    def move(self,e):
        if self.drag is None or e.x is None:return
        dx,dy=e.x-self.drag[0],e.y-self.drag[1]; self.drag=(e.x,e.y); right,up,normal=self.basis(); mode=self.mode.currentIndex()
        if mode==2:self.ax.view_init(self.ax.elev-dy*.35,self.ax.azim-dx*.35)
        elif mode==1:self.t+=(dx*right+dy*up)[::-1]*(2*self.extent/max(self.ax.bbox.width,1))
        else:
            v=(up*dx-right*dy) if mode==0 else normal*dx
            # Reversal of XYZ to ZYX changes handedness of rotation vectors.
            self.r=Rotation.from_rotvec(-v[::-1]*.008)*self.r
        self.artist._offsets3d=tuple(self.current().T); self.canvas.draw_idle()
    def release(self,e):self.drag=None
    def zoom(self,e):
        self.extent*=.85 if e.step>0 else 1.18; self.ax.set(xlim=(-self.extent,self.extent),ylim=(-self.extent,self.extent),zlim=(-self.extent,self.extent)); self.canvas.draw_idle()
    def commit(self):
        o=self.owner; angles=self.r.as_euler('xyz',degrees=True)
        if self.stage:o.sideangles=angles; o.sideshift=self.t.copy()
        else:o.angles=angles; o.shift=self.t.copy()
        o.refresh(); self.accept()


class App(Q.QMainWindow):
    def button(self,layout,label,fn):
        b=Q.QPushButton(label); b.clicked.connect(fn); layout.addWidget(b); return b

    def side_cmap(self,i):
        return LinearSegmentedColormap.from_list(SIDE_NAMES[i], ['black', self.side_colors[i]])

    def update_color_buttons(self):
        for i,b in enumerate(self.color_buttons):
            b.setText(SIDE_NAMES[i]+' color: '+self.side_colors[i])

    def choose_color(self,i):
        color=Q.QColorDialog.getColor(QtGui.QColor(self.side_colors[i]),self,'Choose '+SIDE_NAMES[i]+' color')
        if color.isValid():
            self.side_colors[i]=color.name(); self.refresh_colors()

    def reset_colors(self):
        self.side_colors=list(SIDE_COLORS); self.refresh_colors()

    def error(self,e): Q.QMessageBox.warning(self,'SOX10',str(e))

    def load(self):
        if not self.confirm_replace():return
        p,_=Q.QFileDialog.getOpenFileName(self,'Open Z stack','','TIFF (*.tif *.tiff)')
        if not p:return
        try:
            ch,ok=Q.QInputDialog.getInt(self,'Channel','SOX10 channel (zero-based; ignored for scalar TIFF)',0,0,99)
            if not ok:return
            vals=[]
            defaults = {'X': 1.1364, 'Y': 1.1364, 'Z': 2.0014}
            for k in ('Z','Y','X'):
                v,ok=Q.QInputDialog.getDouble(self,'Calibration',f'{k} spacing (µm per voxel)',defaults[k],0.000001,100000,6)
                if not ok:return
                vals.append(v)
            a=read_stack(p,ch)
            options=['Full resolution (1×)','XY 2×, Z unchanged','XY 4×, Z unchanged','XYZ 2×','XYZ 4×','XY 8×, Z 2×']
            choice,ok=Q.QInputDialog.getItem(self,'Working resolution','Choose resolution for alignment AND quantification:',options,2,False)
            if not ok:return
            factors=np.array([(1,1,1),(1,2,2),(1,4,4),(2,2,2),(4,4,4),(2,8,8)][options.index(choice)])
            factors=np.minimum(factors,np.maximum(1,np.array(a.shape)//np.array([1,1,2])))
            method,ok=Q.QInputDialog.getItem(self,'Downsampling','Block reduction (mean preserves average intensity; max preserves bright peaks):',['Mean','Maximum'],0,False) if np.any(factors>1) else ('None',True)
            if not ok:return
            self.original_shape=list(a.shape); self.original_spacing=np.array(vals); self.factors=factors; self.reduction=method
            a=reduce_stack(a,factors,method)
            if a.shape[2]<2:raise ValueError('Need at least two X columns.')
            self.projs=None; self.cropped=None; self.new_data(); self.adraw(); self.roi_draw()
            self.raw=a; self.source=p; self.channel=ch; self.spacing=np.array(vals)*self.factors; self.vmax=max(float(np.percentile(a[::max(1,a.shape[0]//12)],99.8)),1e-9); self.angles[:]=0; self.shift[:]=0; self.sideangles[:]=0; self.sideshift[:]=0
            self.vol=a; self.stage=0; self.stagebox.blockSignals(True); self.stagebox.setCurrentIndex(0); self.stagebox.blockSignals(False)
            self.split.blockSignals(True); self.split.setRange(1,a.shape[2]-1); self.split.setValue(a.shape[2]//2); self.split.blockSignals(False)
            for j,w in enumerate(self.crop):w.setRange(0,a.shape[0]-1); w.setValue(0 if j%2==0 else a.shape[0]-1)
            self.refresh()
        except Exception as e:self.error(e)

    def crop_changed(self,*args):
        if self.raw is not None:self.invalidate()

    def preview3d(self):
        if self.raw is None or self.vol is None:return
        self.previewwin=Alignment3D(self); self.previewwin.show()

    def split_changed(self,*args):
        if self.raw is not None:self.sideangles[:]=0; self.sideshift[:]=0; self.refresh()

    def change_stage(self,i):
        self.stage=i
        if self.raw is not None:
            dirty=getattr(self,"stack_dirty",False); self.refresh(); self.stack_dirty=dirty

    def reset(self):
        if self.stage:self.sideangles[:]=0; self.sideshift[:]=0
        else:self.angles[:]=0; self.shift[:]=0
        if self.raw is not None:self.refresh()

    def make_sides(self):
        # Equal widths, aligned at midline. Both panels use medial-to-lateral X.
        mid=self.split.value(); n=min(mid,self.vol.shape[2]-mid)
        left=self.vol[:,:,mid-n:mid][:,:,::-1]; right=self.vol[:,:,mid:mid+n]
        a,b=(left,right) if self.inj.currentIndex()==0 else (right,left)
        return transform(a,self.spacing,self.sideangles,self.sideshift), np.ascontiguousarray(b)

    def refresh(self,*args):
        if self.raw is None:return
        try:
            if not self.stage or self.vol is None:self.vol=transform(self.raw,self.spacing,self.angles,self.shift)
            self.sides=self.make_sides(); self.invalidate()
            shape=(self.sides[0] if self.stage else self.vol).shape
            for k,w in enumerate(self.sliders):
                w.blockSignals(True); w.setRange(0,shape[k]-1); self.indices[k]=shape[k]//2; w.setValue(self.indices[k]); w.blockSignals(False)
            self.draw()
        except Exception as e:self.error(e)

    def slice_change(self,k,v):
        self.indices[k]=v
        if self.vol is not None:self.draw()

    def draw(self):
        if self.raw is None or self.vol is None:return
        self.fig.clear(); self.axmap={}; arrays=self.sides if self.stage else [self.vol]; vmax=self.vmax
        for r,a in enumerate(arrays):
            for k in range(3):
                ax=self.fig.add_subplot(len(arrays),3,r*3+k+1); self.axmap[ax]=(r,k); p=np.take(a,self.indices[k],axis=k); dims=[i for i in range(3) if i!=k]
                ax.imshow(p,cmap='gray',vmin=0,vmax=vmax,aspect=self.spacing[dims[0]]/self.spacing[dims[1]],origin='upper'); ax.set_title((['Injured','Control'][r]+' · ' if self.stage else '')+['XY','XZ','YZ'][k]+f'  #{self.indices[k]}'); ax.set_axis_off()
                if not self.stage and k!=2:ax.axvline(self.split.value()-.5,color='cyan',lw=1)
        self.info.setText(f'Working voxel ZYX {self.spacing} µm; reduction {self.factors}×. Whole rotation {np.round(self.angles,1)}°; injured rotation {np.round(self.sideangles,1)}°; translations µm {np.round(self.shift,1)} / {np.round(self.sideshift,1)}. Drag to edit; release to resample.')
        self.canvas.draw_idle()

    def press(self,e):
        if self.raw is None or e.inaxes not in getattr(self,"axmap",{}) or e.button!=1:return
        r,k=self.axmap[e.inaxes]
        if self.stage and r==1:return
        self.drag=(k,e.x,e.y,e.inaxes.transData.inverted().frozen())

    def motion(self,e):
        if self.drag is not None:self.statusBar().showMessage('Release mouse to apply rotation / translation')

    def release(self,e):
        if self.drag is None:return
        k,x,y,inv=self.drag; self.drag=None; dx=e.x-x; dy=e.y-y
        if abs(dx)+abs(dy)<2:return
        angles=self.sideangles if self.stage else self.angles; shift=self.sideshift if self.stage else self.shift
        if self.mode.currentIndex()==0:angles[k]+=dx*.35-dy*.15
        else:
            dims=[i for i in range(3) if i!=k]; dd=inv.transform((e.x,e.y))-inv.transform((x,y)); shift[dims[1]]+=dd[0]*self.spacing[dims[1]]; shift[dims[0]]+=dd[1]*self.spacing[dims[0]]
        # Keep slice positions on successive edits.
        if not self.stage:self.vol=transform(self.raw,self.spacing,self.angles,self.shift)
        self.sides=self.make_sides(); self.invalidate(); self.draw()

    def scroll(self,e):
        if self.raw is not None and e.inaxes in getattr(self,"axmap",{}):
            _,k=self.axmap[e.inaxes]; self.sliders[k].setValue(self.indices[k]+(1 if e.step>0 else -1))


    def image_scale(self,ax):
        if self.show_scales.isChecked():add_scale(ax,self.spacing[2],self.scale_um.value())

    def projection_figure(self):
        f=Figure(figsize=(10,5),layout='constrained'); vmax=max(float(max(np.percentile(p,99.8) for p in self.projs)),1e-9)
        for i,p in enumerate(self.projs):
            ax=f.add_subplot(1,2,i+1); ax.imshow(p,cmap=self.side_cmap(i) if self.color_projections.isChecked() else 'gray',norm=panel_norm(p),aspect=self.spacing[1]/self.spacing[2]); ax.set_title(SIDE_NAMES[i],fontweight='bold'); ax.set_axis_off(); self.image_scale(ax)
        return f

    def enable_copy_menu(self,canvas):
        def menu(point):
            # Qt positions are logical pixels; Matplotlib uses device pixels.
            ratio=canvas.devicePixelRatioF(); x=point.x()*ratio; y=(canvas.height()-point.y())*ratio
            ax=next((a for a in canvas.figure.axes if a.in_axes(type('Point',(),{'x':x,'y':y})())),None)
            m=Q.QMenu(canvas); whole=m.addAction('Copy entire figure (PNG)'); panel=m.addAction('Copy this panel (PNG)'); panel.setEnabled(ax is not None); selected=(getattr(m,'exec',None) or m.exec_)(canvas.mapToGlobal(point))
            if selected==whole:self.copy_figure(canvas.figure)
            elif selected==panel and ax is not None:self.copy_figure(canvas.figure,ax)
        # Use Qt's context-menu signal without interfering with left-drag tools.
        canvas.setContextMenuPolicy(QtCore.Qt.ContextMenuPolicy.CustomContextMenu)
        canvas.customContextMenuRequested.connect(menu)

    def copy_figure(self,fig,ax=None):
        buf=io.BytesIO(); bbox=None
        if ax is not None:
            fig.canvas.draw(); renderer=fig.canvas.get_renderer(); boxes=[ax.get_tightbbox(renderer)]
            for im in ax.images:
                cb=getattr(im,'colorbar',None)
                if cb is not None:boxes.append(cb.ax.get_tightbbox(renderer))
            bbox=Bbox.union(boxes).transformed(fig.dpi_scale_trans.inverted()).padded(.08)
        engine=fig.get_layout_engine()
        try:
            if bbox is not None:fig.set_layout_engine('none')
            fig.savefig(buf,format='png',dpi=300,bbox_inches=bbox)
        finally:
            if bbox is not None:fig.set_layout_engine(engine)
        img=QtGui.QImage.fromData(buf.getvalue(),'PNG'); Q.QApplication.clipboard().setImage(img); self.statusBar().showMessage('Plot copied as high-resolution PNG',5000)

    def __init__(self):
        super().__init__(); self.setWindowTitle('SOX10 V12.2 | Bilateral spatial analysis'); self.resize(1450,900)
        self.side_colors=list(SIDE_COLORS); self.color_buttons=[]
        self.work=tempfile.TemporaryDirectory(prefix="sox10_v12_"); self.runs=[]; self.rois=[]; self.styles={}; self.figure=None; self.batch_paths=[]
        self.raw=None; self.vol=None; self.sides=None; self.projs=None; self.cropped=None; self.stack_dirty=False
        self.original_spacing=np.ones(3); self.factors=np.ones(3,dtype=int); self.spacing=np.ones(3); self.angles=np.zeros(3); self.shift=np.zeros(3); self.sideangles=np.zeros(3); self.sideshift=np.zeros(3)
        self.stage=0; self.indices=[0,0,0]; self.drag=None
        self.tabs=Q.QTabWidget(); self.setCentralWidget(self.tabs)
        self.align=Q.QWidget(); self.analysis=Q.QWidget(); self.tabs.addTab(self.align,'1 · 3D orientation'); self.steps=Q.QTabWidget(); self.tabs.addTab(self.steps,'2 · 2D analysis'); self.steps.addTab(self.analysis,'1 · Align projections')
        l=Q.QVBoxLayout(self.align); row=Q.QHBoxLayout(); l.addLayout(row)
        self.button(row,'Import TIFF',self.load); self.stagebox=Q.QComboBox(); self.stagebox.addItems(['Whole embryo','Injured side vs mirrored control']); row.addWidget(self.stagebox); self.stagebox.currentIndexChanged.connect(self.change_stage)
        self.mode=Q.QComboBox(); self.mode.addItems(['Rotate (drag)','Translate (drag)']); row.addWidget(self.mode)
        self.button(row,'Interactive 3D alignment',self.preview3d); self.button(row,'Reset transform',self.reset); self.button(row,'Refresh working stack',self.refresh); self.button(row,'Build projections',self.build)
        row=Q.QHBoxLayout(); l.addLayout(row); row.addWidget(Q.QLabel('Split X (midline):')); self.split=Q.QSpinBox(); row.addWidget(self.split); self.split.valueChanged.connect(self.split_changed)
        self.inj=Q.QComboBox(); self.inj.addItems(['Injury on left (low X)','Injury on right (high X)']); row.addWidget(self.inj); self.inj.currentIndexChanged.connect(self.split_changed)
        self.crop=[]
        for label in ('Injured first Z','last Z','Control first Z','last Z'):
            row.addWidget(Q.QLabel(label)); w=Q.QSpinBox(); row.addWidget(w); self.crop.append(w); w.valueChanged.connect(self.crop_changed)
        row=Q.QHBoxLayout(); l.addLayout(row); self.sliders=[]
        for k,label in enumerate(('Axial Z','Coronal Y','Sagittal X')):
            row.addWidget(Q.QLabel(label)); w=Q.QSlider(QtCore.Qt.Orientation.Horizontal); row.addWidget(w); self.sliders.append(w); w.valueChanged.connect(lambda v,k=k:self.slice_change(k,v))
        self.info=Q.QLabel('Import TIFF → Interactive 3D alignment → select midline and injured side → Build projections.'); l.addWidget(self.info)
        self.fig=Figure(figsize=(12,7),layout='constrained'); self.canvas=FigureCanvasQTAgg(self.fig); l.addWidget(self.canvas,1)
        for ev,fn in [('button_press_event',self.press),('button_release_event',self.release),('motion_notify_event',self.motion),('scroll_event',self.scroll)]: self.canvas.mpl_connect(ev,fn)
        row=Q.QHBoxLayout(); l.insertLayout(0,row)
        self.button(row,'Save stacks',self.save_stacks); self.button(row,'Import prepared halves',self.import_halves); self.button(row,'Open session',self.open_session); self.button(row,'Save session',self.save_session); row.addStretch()
        l=Q.QVBoxLayout(self.analysis); row=Q.QHBoxLayout(); l.addLayout(row)
        self.button(row,'Import aligned projections',self.import_projections); self.button(row,'Save projections',self.save_projections)
        self.projmode=Q.QComboBox(); self.projmode.addItems(['Rotate (drag)','Translate (drag)']); row.addWidget(self.projmode)
        self.overlay=Q.QCheckBox('Control overlay'); row.addWidget(self.overlay); self.overlay.toggled.connect(self.adraw)
        self.opacity=Q.QSlider(QtCore.Qt.Orientation.Horizontal); self.opacity.setRange(0,100); self.opacity.setValue(35); row.addWidget(self.opacity); self.opacity.valueChanged.connect(self.adraw)
        self.button(row,'Reset alignment',self.reset_projection)
        row=Q.QHBoxLayout(); l.addLayout(row)
        self.color_projections=Q.QCheckBox('Color'); self.color_projections.setChecked(True); row.addWidget(self.color_projections); self.color_projections.toggled.connect(self.adraw)
        self.show_scales=Q.QCheckBox('Scale bars'); self.show_scales.setChecked(True); row.addWidget(self.show_scales); self.show_scales.toggled.connect(self.adraw)
        self.scale_um=Q.QDoubleSpinBox(); self.scale_um.setRange(0,100000); self.scale_um.setSpecialValueText('Auto'); row.addWidget(self.scale_um); self.scale_um.valueChanged.connect(self.adraw)
        for i in range(2):self.color_buttons.append(self.button(row,SIDE_NAMES[i],lambda _,i=i:self.choose_color(i)))
        self.update_color_buttons(); self.button(row,'Reset colors',self.reset_colors); self.button(row,'Clean figure',self.clean_view)
        self.af=Figure(layout='constrained'); self.ac=FigureCanvasQTAgg(self.af); l.addWidget(self.ac,1); self.enable_copy_menu(self.ac); self.enable_copy_menu(self.canvas)
        self.ac.mpl_connect('button_press_event',self.proj_press); self.ac.mpl_connect('button_release_event',self.proj_release)
        page=Q.QWidget(); self.steps.addTab(page,'2 · ROIs'); l=Q.QVBoxLayout(page); row=Q.QHBoxLayout(); l.addLayout(row)
        self.tools=Q.QButtonGroup(self); self.tools.setExclusive(True)
        for i,(icon,name) in enumerate([('▭','Rectangle'),('□','Square'),('⬠','Polygon'),('╌','Polyline'),('+','Landmark'),('↔','Move')]):
            b=Q.QToolButton(); b.setText(icon); b.setToolTip(name); b.setAccessibleName(name); b.setMinimumWidth(32); b.setCheckable(True); self.tools.addButton(b,i); row.addWidget(b)
            if i==0:b.setChecked(True)
        self.button(row,'Finish shape',self.finish_shape); self.button(row,'Cancel drawing',self.cancel_shape); self.button(row,'Copy to other side',lambda:self.copy_shape(False)); self.button(row,'Flip + copy',lambda:self.copy_shape(True)); self.button(row,'Delete',self.delete_shape); self.button(row,'Rename / category',self.rename_shape)
        row=Q.QHBoxLayout(); l.addLayout(row); self.mask_preview=Q.QCheckBox('Threshold preview'); row.addWidget(self.mask_preview); self.mask_preview.toggled.connect(self.roi_draw); row.addWidget(Q.QLabel('Threshold')); self.roi_threshold=Q.QDoubleSpinBox(); self.roi_threshold.setDecimals(4); self.roi_threshold.setRange(0,1e15); row.addWidget(self.roi_threshold); row.addStretch()
        self.roilist=Q.QListWidget(); self.roilist.setMaximumHeight(120); l.addWidget(self.roilist); self.roilist.currentRowChanged.connect(self.roi_draw)
        l.addWidget(Q.QLabel('Drag rectangles/squares; click polygon/line vertices then Finish. Double-click or Finish to close a shape. Click once for a landmark. Shapes are stored by name and category.'))
        self.rf=Figure(layout='constrained'); self.rc=FigureCanvasQTAgg(self.rf); l.addWidget(self.rc,1); self.enable_copy_menu(self.rc)
        self.pending=[]; self.pending_side=None; self.rodrag=None; self.drag_artist=None
        self.rc.mpl_connect('button_press_event',self.roi_press); self.rc.mpl_connect('button_release_event',self.roi_release); self.rc.mpl_connect('motion_notify_event',self.roi_motion)
        page=Q.QWidget(); self.steps.addTab(page,'3 · Calculate'); l=Q.QVBoxLayout(page)
        form=Q.QFormLayout(); l.addLayout(form); self.kind=Q.QComboBox(); self.kind.addItems(list(METHODS)); form.addRow('Analysis',self.kind)
        self.threshold=Q.QDoubleSpinBox(); self.threshold.setDecimals(4); self.threshold.setRange(0,1e15); form.addRow('Shared raw intensity threshold',self.threshold); self.roi_threshold.valueChanged.connect(self.threshold.setValue); self.threshold.valueChanged.connect(self.roi_threshold.setValue); self.threshold.valueChanged.connect(self.roi_draw)
        self.profile_width=Q.QDoubleSpinBox(); self.profile_width.setDecimals(3); self.profile_width.setRange(0,100000); self.profile_width.setValue(10); form.addRow('Median bin width (µm; 0 = exact)',self.profile_width)
        self.selectors={}
        for key,label in [('area0','Cut sampling area'),('area1','Contralateral sampling area'),('ref0','Cut landmark'),('ref1','Contralateral landmark'),('pattern','Contralateral reference area'),('front','Injury line / area (cut)')]:
            w=Q.QComboBox(); self.selectors[key]=w; form.addRow(label,w)
        self.kind.currentIndexChanged.connect(self.update_analysis_fields); self.input_form=form
        row=Q.QHBoxLayout(); l.addLayout(row); self.button(row,'Calculate and keep result',self.run_analysis); self.both_button=self.button(row,'Run both injury correlations',self.run_both_correlations); self.button(row,'Export selected tables',self.export_tables); self.button(row,'Delete selected result',self.delete_run); self.button(row,'View selected result',self.view_selected_run)
        self.runlist=Q.QListWidget(); l.addWidget(self.runlist,1); self.calcinfo=Q.QLabel('Choose the inputs for the selected analysis. Every run is retained independently.'); l.addWidget(self.calcinfo)
        page=Q.QWidget(); self.steps.addTab(page,'4 · Results / export'); l=Q.QVBoxLayout(page); row=Q.QHBoxLayout(); l.addLayout(row)
        self.result_select=Q.QComboBox(); row.addWidget(self.result_select,1); self.result_select.currentIndexChanged.connect(self.show_result)
        self.plot_select=Q.QComboBox(); self.plot_select.addItems(['Distribution / correlation','Median profile','Distance maps','Clean projections','Selected tissue']); row.addWidget(self.plot_select); self.plot_select.currentIndexChanged.connect(self.show_result)
        self.panel_select=Q.QComboBox(); row.addWidget(self.panel_select); self.panel_select.currentIndexChanged.connect(self.read_style)
        grid=Q.QGridLayout(); l.addLayout(grid); self.style_fields={}
        for j,(k,label) in enumerate([('title_text','Panel title'),('xlabel','X title'),('ylabel','Y title'),('title','Title font'),('ticks','Tick font'),('xmin','X min'),('xmax','X max'),('ymin','Y min'),('ymax','Y max'),('cmin','Color min'),('cmax','Color max')]):
            w=Q.QLineEdit(); w.setPlaceholderText('unchanged'); self.style_fields[k]=w; grid.addWidget(Q.QLabel(label),j//3,(j%3)*2); grid.addWidget(w,j//3,(j%3)*2+1)
        row=Q.QHBoxLayout(); l.addLayout(row); self.button(row,'Apply style',self.apply_style); self.button(row,'Export figure',self.export_figure); self.button(row,'Export all to folders',self.export_all); self.button(row,'Save session',self.save_session); self.button(row,'Open session',self.open_session)
        self.result_layout=l; self.result_canvas=None
        page=Q.QWidget(); self.tabs.addTab(page,'3 · Across embryos'); l=Q.QVBoxLayout(page); row=Q.QHBoxLayout(); l.addLayout(row)
        self.button(row,'Add session files',self.batch_add); self.button(row,'Rename sample',self.batch_rename); self.button(row,'Remove selected',self.batch_remove); self.button(row,'Clear',self.batch_clear)
        self.button(row,'Compare selected analyses',self.batch_plot); self.button(row,'Export figure',self.batch_export); self.button(row,'Export combined tables',self.batch_tables)
        self.batchlist=Q.QListWidget(); self.batchlist.setSelectionMode(Q.QAbstractItemView.SelectionMode.ExtendedSelection); self.batchlist.setDragDropMode(Q.QAbstractItemView.DragDropMode.InternalMove); l.addWidget(self.batchlist,1)
        self.batchlist.setToolTip('Drag rows to reorder. Ctrl/Shift-click to select analyses. Rename changes every analysis from that sample.')
        self.batch_names={}; self.batch_colors={}; self.batch_next=0; self.batch_fields={}
        grid=Q.QGridLayout(); l.addLayout(grid)
        for j,(key,label,default) in enumerate([('title','Figure title',''),('xlabel','X title',''),('ylabel','Y title',''),('font','Title / axis font','12'),('ticks','Tick font','10'),('legend','Legend font','9'),('xmin','X min',''),('xmax','X max',''),('ymin','Y min',''),('ymax','Y max',''),('line','Line width','2'),('marker','Marker size','3'),('rotation','Label rotation','35')]):
            w=Q.QLineEdit(default); w.setPlaceholderText('Auto'); self.batch_fields[key]=w; grid.addWidget(Q.QLabel(label),j//4,2*(j%4)); grid.addWidget(w,j//4,2*(j%4)+1)
        row=Q.QHBoxLayout(); l.addLayout(row)
        self.batch_band=Q.QCheckBox('IQR shading'); self.batch_band.setChecked(True); row.addWidget(self.batch_band)
        self.batch_mean=Q.QCheckBox('Show mean'); self.batch_mean.setChecked(True); row.addWidget(self.batch_mean)
        self.batch_legend=Q.QCheckBox('Legend'); self.batch_legend.setChecked(True); row.addWidget(self.batch_legend)
        self.batch_short=Q.QCheckBox('Sample names only'); self.batch_short.setChecked(True); row.addWidget(self.batch_short)
        self.button(row,'Sample color',self.batch_color); self.button(row,'Apply aesthetics / refresh',self.batch_plot)
        self.bf=Figure(layout='constrained'); self.bc=FigureCanvasQTAgg(self.bf); l.addWidget(self.bc,3); self.enable_copy_menu(self.bc)
        self.tabs.currentChanged.connect(lambda i:self.tab_changed(self.steps.currentIndex()+1) if i==1 else None); self.steps.currentChanged.connect(lambda i:self.tab_changed(i+1) if self.tabs.currentIndex()==1 else None); self.update_analysis_fields(); self.statusBar().showMessage('Ready')

    def go_to(self,step):
        if step==0:self.tabs.setCurrentIndex(0)
        elif step==5:self.tabs.setCurrentIndex(2)
        else:
            self.steps.setCurrentIndex(step-1); self.tabs.setCurrentIndex(1)
    def tab_changed(self,i):
        if i==2:self.roi_draw()
        if i==3:self.update_selectors()
        if i==4:self.show_result()
    def invalidate(self):
        self.stack_dirty=True
        if self.projs is not None:self.statusBar().showMessage("3D changes are pending. Build projections to replace the current analysis images.",7000)
    def confirm_replace(self):
        if not (self.rois or self.runs):return True
        return Q.QMessageBox.question(self,'Replace current data','This clears current annotations and measurements. Save the session first if needed. Continue?')==Q.QMessageBox.StandardButton.Yes
    def new_data(self):
        self.rois=[]; self.runs=[]; self.styles={}; self.pending=[]; self.pending_side=None; self.rodrag=None; self.drag_artist=None; self.refresh_rois(); self.refresh_runs(); self.clear_result_view()
    def crop_halves(self):
        if self.raw is None or self.sides is None:
            if self.cropped is not None:return self.cropped
            raise ValueError('Import an embryo or prepared halves first.')
        ranges=[(self.crop[0].value(),self.crop[1].value()),(self.crop[2].value(),self.crop[3].value())]
        if any(lo>hi for lo,hi in ranges):raise ValueError('First Z must be ≤ last Z.')
        return [a[lo:hi+1] for a,(lo,hi) in zip(self.sides,ranges)]
    def build(self):
        try:
            if not self.confirm_replace():return
            self.cropped=self.crop_halves(); self.start_projections([a.max(axis=0) for a in self.cropped]); self.go_to(1)
        except Exception as e:self.error(e)
    def start_projections(self,images):
        if len(images)!=2 or any(a.ndim!=2 for a in images) or images[0].shape!=images[1].shape:raise ValueError('Both projections must have identical YX dimensions.')
        if not all(np.isfinite(a).all() for a in images):raise ValueError('Nonfinite image values.')
        self.new_data(); self.stack_dirty=False; self.baseprojs=list(images); self.projs=list(images); self.pangles=[0.,0.]; self.pshifts=np.zeros((2,2)); self.threshold.setValue(float(np.percentile(np.concatenate([v.ravel()[::max(1,v.size//200000)] for v in images]),90))); self.overlay.setChecked(False); self.adraw(); self.roi_draw()
    def write_tiff(self,path,a,spacing=None):
        s=self.spacing if spacing is None else spacing
        a=np.asarray(a); axes='ZYX' if a.ndim==3 else 'YX'
        # ImageJ uses uint8/uint16/int16/float32; OME keeps other numeric types and very large images.
        if a.dtype in (np.dtype('uint8'),np.dtype('uint16'),np.dtype('int16'),np.dtype('float32')) and a.nbytes<2**32-2**25:
            tifffile.imwrite(path,a,imagej=True,photometric='minisblack',metadata={'axes':axes,'spacing':float(s[0]),'spacing_zyx_um':json.dumps(list(map(float,s))),'unit':'um'},resolution=(1/s[2],1/s[1]))
        else:
            md={'axes':axes,'PhysicalSizeX':float(s[2]),'PhysicalSizeXUnit':'µm','PhysicalSizeY':float(s[1]),'PhysicalSizeYUnit':'µm','PhysicalSizeZ':float(s[0]),'PhysicalSizeZUnit':'µm'}
            tifffile.imwrite(path,a,ome=True,photometric='minisblack',metadata=md,resolution=(1/s[2],1/s[1]),bigtiff=a.nbytes>=2**32-2**25)
    def save_stacks(self):
        try:
            p=Q.QFileDialog.getExistingDirectory(self,'Save modified stack and prepared halves')
            if not p:return
            out=Path(p); halves=self.crop_halves() if self.raw is not None else getattr(self,'cropped',None)
            if halves is None:raise ValueError('No stacks available.')
            if self.vol is not None:self.write_tiff(out/'oriented_embryo.tif',self.vol)
            for i,a in enumerate(halves):self.write_tiff(out/(SIDE_NAMES[i]+'_prepared.tif'),a)
            self.statusBar().showMessage('Stacks saved',5000)
        except Exception as e:self.error(e)
    def tiff_spacing(self,path):
        with tifffile.TiffFile(path) as t:
            try:
                v=t.imagej_metadata['spacing_zyx_um']; return np.asarray(json.loads(v),float)
            except Exception:pass
            try:return np.asarray(json.loads(t.pages[0].description)['spacing_zyx_um'],float)
            except Exception:pass
            if t.ome_metadata:
                try:
                    import xml.etree.ElementTree as ET
                    px=ET.fromstring(t.ome_metadata).find('.//{*}Pixels'); out=[]
                    for k in 'ZYX':
                        unit=px.attrib.get('PhysicalSize'+k+'Unit','µm'); factor={'µm':1,'um':1,'nm':.001,'mm':1000,'m':1e6}[unit]; out.append(float(px.attrib['PhysicalSize'+k])*factor)
                    return np.asarray(out)
                except Exception:pass
        return None
    def select_pair(self,stack):
        paths=[]
        for name in SIDE_NAMES:
            p,_=Q.QFileDialog.getOpenFileName(self,'Select '+name+' '+('stack' if stack else 'projection'),'','TIFF (*.tif *.tiff)')
            if not p:return None
            paths.append(p)
        arrays=[read_stack(p) if stack else tifffile.imread(p) for p in paths]; ss=[]
        for p in paths:
            ss.append(self.tiff_spacing(p))
        if all(v is not None for v in ss):
            if not np.allclose(ss[0],ss[1]):raise ValueError('The TIFF calibrations differ.')
            spacing=ss[0]
        else:
            vals=[]
            for k,v in zip('ZYX',next((x for x in ss if x is not None),[2.0014,1.1364,1.1364])):
                val,ok=Q.QInputDialog.getDouble(self,'Working calibration',k+' spacing (µm; already downsampled)',v,.000001,100000,6)
                if not ok:return None
                vals.append(val)
            spacing=np.array(vals)
            if any(v is not None and not np.allclose(v,spacing) for v in ss):raise ValueError('Entered calibration disagrees with a saved TIFF calibration.')
        if spacing.shape!=(3,) or not np.isfinite(spacing).all() or np.any(spacing<=0):raise ValueError('Invalid calibration.')
        return arrays,spacing,paths
    def import_halves(self):
        try:
            if not self.confirm_replace():return
            item=self.select_pair(True)
            if item is None:return
            a,s,p=item
            if a[0].shape[1:]!=a[1].shape[1:] or not all(np.isfinite(v).all() for v in a):raise ValueError('Halves must share the same finite YX grid.')
            self.spacing=s; self.source='; '.join(p); self.raw=self.vol=self.sides=None; self.cropped=a; self.fig.clear(); self.canvas.draw_idle(); self.start_projections([x.max(axis=0) for x in a]); self.go_to(1)
        except Exception as e:self.error(e)
    def import_projections(self):
        try:
            if not self.confirm_replace():return
            item=self.select_pair(False)
            if item is None:return
            a,s,p=item
            if a[0].ndim!=2 or a[0].shape!=a[1].shape or not all(np.isfinite(v).all() for v in a):raise ValueError('Choose two matching finite 2D grayscale TIFFs.')
            self.spacing=s; self.source='; '.join(p); self.raw=self.vol=self.sides=None; self.cropped=None; self.fig.clear(); self.canvas.draw_idle(); self.start_projections(a); self.go_to(1)
        except Exception as e:self.error(e)
    def save_projections(self):
        if self.projs is None:return self.error('Build projections first.')
        p=Q.QFileDialog.getExistingDirectory(self,'Save aligned projections')
        if p:
            for i,a in enumerate(self.projs):self.write_tiff(Path(p)/(SIDE_NAMES[i]+'_projection.tif'),a)
    def refresh_colors(self):self.update_color_buttons(); self.adraw(); self.roi_draw(); self.show_result()
    def draw_images(self,f,overlay=False,annotations=False):
        f.clear(); mapping={}
        if self.projs is None:return mapping
        for i,p in enumerate(self.projs):
            ax=f.add_subplot(1,2,i+1); mapping[ax]=i; ax.imshow(p,cmap=self.side_cmap(i) if self.color_projections.isChecked() else 'gray',norm=panel_norm(p),aspect=self.spacing[1]/self.spacing[2]); ax.set_title(SIDE_NAMES[i]); ax.set_axis_off()
            if overlay and i==0 and self.overlay.isChecked():
                q=self.projs[1]; rgba=np.zeros((*q.shape,4),np.float32); rgba[:,:,:3]=to_rgb(self.side_colors[1]); rgba[:,:,3]=panel_norm(q)(q)*self.opacity.value()/100; ax.imshow(rgba,aspect=self.spacing[1]/self.spacing[2])
            if annotations:
                if self.mask_preview.isChecked():
                    mask=(p>=self.threshold.value())&(p>0); ax.imshow(mask,cmap='gray',vmin=0,vmax=1,aspect=self.spacing[1]/self.spacing[2])
                for j,r in enumerate(self.rois):
                    if r['side']!=i:continue
                    v=np.asarray(r['vertices']); v=np.vstack((v,v[0])) if r['kind']=='area' else v; color='yellow' if j==self.roilist.currentRow() else 'cyan'; ax.plot(v[:,0],v[:,1],'-o' if r['kind']!='point' else '+',color=color,ms=7 if r['kind']=='point' else 3); ax.text(*v[0],r['name'],color=color,fontsize=8)
                if self.pending_side==i and self.pending:
                    v=np.array(self.pending); ax.plot(v[:,0],v[:,1],'w-o',ms=4)
            ax.set_xlim(-.5,p.shape[1]-.5); ax.set_ylim(p.shape[0]-.5,-.5); self.image_scale(ax)
        return mapping
    def adraw(self,*args):
        self.amap=self.draw_images(self.af,True); self.ac.draw_idle()
    def clean_view(self):
        if self.projs is None:return
        self.plot_select.setCurrentIndex(3); self.go_to(4)
    def proj_press(self,e):
        self.pdrag=None
        if e.button==1 and e.inaxes in getattr(self,'amap',{}):self.pdrag=(self.amap[e.inaxes],e.x,e.y,e.inaxes.transData.inverted().frozen())
    def proj_release(self,e):
        d=getattr(self,'pdrag',None); self.pdrag=None
        if d is None or e.button!=1 or e.x is None:return
        i,x,y,inv=d
        if abs(e.x-x)+abs(e.y-y)<2:return
        if (self.rois or self.runs) and not self.confirm_replace():return
        if self.rois or self.runs:self.new_data()
        if self.projmode.currentIndex()==0:self.pangles[i]+=(e.x-x)*.35
        else:self.pshifts[i]+=(inv.transform((e.x,e.y))-inv.transform((x,y)))[::-1]*self.spacing[1:]
        self.projs[i]=transform_projection(self.baseprojs[i],self.spacing,self.pangles[i],self.pshifts[i]); self.adraw(); self.roi_draw()
    def reset_projection(self):
        if self.projs is None or not self.confirm_replace():return
        self.new_data(); self.pangles=[0.,0.]; self.pshifts=np.zeros((2,2)); self.projs=list(self.baseprojs); self.adraw(); self.roi_draw()
    def roi_draw(self,*args):
        self.rmap=self.draw_images(self.rf,annotations=True); self.rc.draw_idle()
    def refresh_rois(self):
        self.roilist.blockSignals(True); self.roilist.clear()
        for r in self.rois:self.roilist.addItem(f"{SIDE_NAMES[r['side']]} | {r['category']} | {r['name']} ({r['kind']})")
        self.roilist.blockSignals(False); self.update_selectors()
    def store_shape(self,side,kind,vertices):
        name,ok=Q.QInputDialog.getText(self,'Name ROI','Name')
        if not ok or not name.strip():return
        choices=['Tissue','Injury','Region','Landmark','Reference pattern']
        cat,ok=Q.QInputDialog.getItem(self,'ROI category','Category (or type a new one)',choices,3 if kind=='point' else 1 if kind=='line' else 2,True)
        if not ok:return
        import uuid
        self.rois.append(dict(id=uuid.uuid4().hex,name=name.strip(),category=cat,side=side,kind=kind,vertices=np.asarray(vertices,float).tolist())); self.refresh_rois(); self.roilist.setCurrentRow(len(self.rois)-1); self.roi_draw()
    def roi_press(self,e):
        if e.button!=1 or e.inaxes not in self.rmap or e.xdata is None:return
        i=self.rmap[e.inaxes]; p=(e.xdata,e.ydata); mode=self.tools.checkedId()
        if self.pending and (mode not in (2,3) or self.pending_kind!=('line' if mode==3 else 'area')):return self.error('Finish or cancel the current drawing first.')
        if mode in (0,1):self.rodrag=(i,p,mode)
        elif mode==4:self.store_shape(i,'point',[p])
        elif mode==5:
            j=self.roilist.currentRow()
            if j>=0 and self.rois[j]['side']==i:self.rodrag=(i,p,mode,j)
        else:
            if self.pending and self.pending_side!=i:return self.error('Finish the current shape first.')
            self.pending_side=i; self.pending_kind='line' if mode==3 else 'area'
            if not self.pending or np.linalg.norm(np.asarray(self.pending[-1])-p)>1e-6:self.pending.append(p)
            if getattr(e,'dblclick',False) and len(self.pending)>=(3 if self.pending_kind=='area' else 2):self.finish_shape()
            else:self.roi_draw()
    def roi_motion(self,e):
        d=self.rodrag
        if d is None or e.inaxes not in self.rmap or self.rmap[e.inaxes]!=d[0] or e.xdata is None:return
        i,p,mode=d[:3]; q=(e.xdata,e.ydata)
        try:
            if mode==5:
                r=self.rois[d[3]]; v=np.asarray(r['vertices'])+np.asarray(q)-p; close=r['kind']=='area'
            else:v=np.asarray(rectangle_vertices(p,q,self.spacing,mode==1)); close=True
            if close:v=np.vstack((v,v[0]))
            if self.drag_artist is None:self.drag_artist=e.inaxes.plot(v[:,0],v[:,1],'w--o',ms=3,zorder=30)[0]
            else:self.drag_artist.set_data(v[:,0],v[:,1])
            self.rc.draw_idle()
        except ValueError:pass
    def roi_release(self,e):
        d=self.rodrag; self.rodrag=None
        if self.drag_artist is not None:
            try:self.drag_artist.remove()
            except (ValueError,NotImplementedError):pass
            self.drag_artist=None; self.rc.draw_idle()
        if d is None or e.button!=1 or e.inaxes not in self.rmap or self.rmap[e.inaxes]!=d[0] or e.xdata is None:return
        try:
            i,p,mode=d[:3]; q=(e.xdata,e.ydata)
            if mode==5:self.rois[d[3]]['vertices']=(np.asarray(self.rois[d[3]]['vertices'])+np.asarray(q)-p).tolist(); self.roi_draw()
            else:self.store_shape(i,'area',rectangle_vertices(p,q,self.spacing,mode==1))
        except Exception as exc:self.error(exc)
    def finish_shape(self):
        if not self.pending:return
        if len(self.pending)<(3 if self.pending_kind=='area' else 2):return self.error('Not enough vertices.')
        self.store_shape(self.pending_side,self.pending_kind,self.pending); self.cancel_shape()
    def cancel_shape(self):self.pending=[]; self.pending_side=None; self.roi_draw()
    def copy_shape(self,flip):
        j=self.roilist.currentRow()
        if j<0:return
        import copy,uuid
        r=copy.deepcopy(self.rois[j]); r['id']=uuid.uuid4().hex; r['side']=1-r['side']
        if flip:
            for p in r['vertices']:p[0]=self.projs[r['side']].shape[1]-1-p[0]
        self.rois.append(r); self.refresh_rois(); self.roilist.setCurrentRow(len(self.rois)-1); self.roi_draw()
    def rename_shape(self):
        j=self.roilist.currentRow()
        if j<0:return
        r=self.rois[j]; name,ok=Q.QInputDialog.getText(self,'Rename ROI','Name',text=r['name'])
        if not ok or not name.strip():return
        category,ok=Q.QInputDialog.getText(self,'ROI category','Category',text=r['category'])
        if ok:r.update(name=name.strip(),category=category.strip()); self.refresh_rois(); self.roilist.setCurrentRow(j); self.roi_draw()
    def delete_shape(self):
        j=self.roilist.currentRow()
        if j>=0:self.rois.pop(j); self.refresh_rois(); self.roi_draw()
    def update_selectors(self):
        for key,w in self.selectors.items():
            old=w.currentData(); w.clear(); w.addItem('Whole image' if key.startswith('area') or key=='pattern' else 'Select…',None)
            side=0 if key in ('area0','ref0','front') else 1; kinds=('point',) if key.startswith('ref') else ('line','area') if key=='front' else ('area',)
            for r in self.rois:
                if r['side']==side and r['kind'] in kinds:w.addItem(r['category']+' / '+r['name'],r['id'])
            j=w.findData(old)
            if j>=0:w.setCurrentIndex(j)
    def update_analysis_fields(self,*args):
        k=self.kind.currentIndex()
        for key,w in self.selectors.items():
            visible=(key.startswith('area') and k!=4) or (key.startswith('ref') and k==0) or (key=='pattern' and k in (1,2)) or (key=='front' and k>=3)
            w.setVisible(visible); label=self.input_form.labelForField(w)
            if label:label.setVisible(visible)
        self.both_button.setVisible(k>=3); self.profile_width.setVisible(k>=3); self.input_form.labelForField(self.profile_width).setVisible(k>=3)
    def selected_roi(self,key):
        v=self.selectors[key].currentData(); return next((r for r in self.rois if r['id']==v),None)
    def domain(self,r,shape):return np.ones(shape,bool) if r is None else injury_mask(shape,r['vertices'],True)
    def view_selected_run(self):
        j=self.runlist.currentRow()
        if j>=0:self.result_select.setCurrentIndex(j); self.plot_select.setCurrentIndex(0); self.go_to(4)
    def run_both_correlations(self):
        if self.projs is None:return self.error('Import or build projections first.')
        self.kind.setCurrentIndex(3)
        if any(self.selected_roi(k) is None for k in ('area0','area1','front')):return self.error('Select both tissue areas and the cut injury front, then click Run both again.')
        name,ok=Q.QInputDialog.getText(self,'Name both correlations','Base name',text='Injury correlation')
        if not ok or not name.strip():return
        if self.run_analysis(name.strip()+' — tissue',False):
            self.kind.setCurrentIndex(4); self.run_analysis(name.strip()+' — whole image',False)
            self.calcinfo.setText('Both injury analyses retained. View selected result or continue measuring.')
    def run_analysis(self, name_override=None, show=False):
        if self.projs is None:return self.error('Import or build projections first.')
        try:
            import copy,uuid
            k=self.kind.currentIndex(); sel={key:copy.deepcopy(self.selected_roi(key)) for key in self.selectors}; shape=self.projs[0].shape
            for key in list(sel):
                if (key.startswith('ref') and k!=0) or (key=='pattern' and k not in (1,2)) or (key=='front' and k<3) or (key.startswith('area') and k==4):sel[key]=None
            domains=[self.domain(sel['area'+str(i)] if k!=4 else None,shape) for i in range(2)]
            if k==3 and any(sel['area'+str(i)] is None for i in range(2)):raise ValueError('Select tissue areas on both sides.')
            masks=[(p>=self.threshold.value())&(p>0)&d for p,d in zip(self.projs,domains)]; ds=[]; injury=None; ref=None
            if k==0:
                for i in range(2):
                    r=sel['ref'+str(i)]
                    if r is None:raise ValueError('Select a landmark for each side.')
                    x,y=r['vertices'][0]; yy,xx=np.ogrid[:shape[0],:shape[1]]; ds.append(np.hypot((xx-x)*self.spacing[2],(yy-y)*self.spacing[1]))
            elif k in (1,2):
                ref=(self.projs[1]>=self.threshold.value())&(self.projs[1]>0)&self.domain(sel['pattern'],shape)
                if not ref.any():raise ValueError('No positive contralateral reference pixels.')
                d=distance_transform_edt(~ref,sampling=self.spacing[1:]); ds=[d,d.copy()]
                if k==2:
                    if ref.sum()<2:raise ValueError('Self-exclusion needs at least two reference pixels.')
                    same=masks[1]&ref; pts=np.argwhere(ref)*self.spacing[1:]; ds[1][same]=cKDTree(pts).query(np.argwhere(same)*self.spacing[1:],k=2)[0][:,1] if same.any() else []
            else:
                r=sel['front']
                if r is None:raise ValueError('Select the injury line or area.')
                if not any(m.any() for m in masks):raise ValueError('No positive pixels in either sampling area.')
                front=injury_mask(shape,r['vertices'],r['kind']=='area'); injury=distance_transform_edt(~front,sampling=self.spacing[1:]); ds=[distance_transform_edt(~masks[1-i],sampling=self.spacing[1:]) if masks[1-i].any() else np.full(shape,np.nan) for i in range(2)]
            if isinstance(name_override,str):name=name_override
            else:
                name,ok=Q.QInputDialog.getText(self,'Name analysis','Result name',text=self.kind.currentText())
                if not ok or not name.strip():return False
            rid=uuid.uuid4().hex; path=Path(self.work.name)/(rid+'.npz'); arrays={}
            for i in range(2):
                arrays[f'd{i}']=np.where(masks[i],ds[i],np.nan); arrays[f'm{i}']=masks[i]; arrays[f't{i}']=domains[i]; arrays[f'p{i}']=self.projs[i][masks[i]]
            if injury is not None:arrays['injury']=injury; arrays['front']=front
            if ref is not None:arrays['reference_mask']=ref
            np.savez_compressed(path,**arrays)
            self.runs.append(dict(id=rid,name=name.strip(),kind=k,method=METHODS[k],threshold=self.threshold.value(),width=self.profile_width.value(),inputs=sel,spacing=self.spacing.tolist())); self.refresh_runs(); self.runlist.setCurrentRow(len(self.runs)-1); self.result_select.setCurrentIndex(len(self.runs)-1); self.calcinfo.setText('Saved '+name+' — '+str(sum(m.sum() for m in masks))+' positive pixels.'); self.plot_select.setCurrentIndex(0)
            if show:self.go_to(4)
            return True
        except Exception as e:self.error(e); return False
    def refresh_runs(self):
        self.runlist.clear(); self.result_select.blockSignals(True); self.result_select.clear()
        for r in self.runs:self.runlist.addItem(r['name']); self.result_select.addItem(r['name'])
        self.result_select.blockSignals(False)
    def clear_result_view(self):
        self.figure=None
        if self.result_canvas is not None:self.result_layout.removeWidget(self.result_canvas); self.result_canvas.deleteLater(); self.result_canvas=None
        self.panel_select.clear()
    def delete_run(self):
        j=self.runlist.currentRow()
        if j>=0:
            self.runs.pop(j); self.refresh_runs(); self.clear_result_view(); self.show_result()
    def data(self,r):
        with np.load(Path(self.work.name)/(r['id']+'.npz'),allow_pickle=False) as z:return {k:z[k] for k in z.files}
    def figure_for(self,r,kind):
        f=Figure(figsize=(10,5),layout='constrained')
        if kind==3:return self.projection_figure()
        a=self.data(r); sp=r['spacing']; rng=np.random.default_rng(42)
        if kind==4:
            for i in range(2):
                ax=f.add_subplot(1,2,i+1); p=np.where(a[f't{i}'],self.projs[i],0); ax.imshow(p,cmap=self.side_cmap(i) if self.color_projections.isChecked() else 'gray',norm=panel_norm(p),aspect=sp[1]/sp[2]); ax.set_title(SIDE_NAMES[i]); ax.set_axis_off(); self.image_scale(ax)
        elif kind==2:
            for i in range(2):
                ax=f.add_subplot(2 if 'injury' in a else 1,2,i+1); im=distance_image(ax,a[f'd{i}'],aspect=sp[1]/sp[2]); distance_colorbar(f,im,ax); ax.set_title(SIDE_NAMES[i]+' · '+('nearest opposite pattern' if r['kind']>=3 else 'landmark distance' if r['kind']==0 else 'nearest control pattern')); ax.set_axis_off(); self.image_scale(ax)
                if 'injury' in a and a['front'].any() and not a['front'].all():ax.contour(a['front'],levels=[.5],colors='white',linewidths=.6)
                if not np.isfinite(a[f'd{i}']).any():ax.text(.5,.5,'No defined distances',transform=ax.transAxes,ha='center',color='white',bbox={'facecolor':'black','alpha':.7})
                if 'injury' in a:
                    ax=f.add_subplot(2,2,i+3); im=distance_image(ax,np.where(a[f't{i}'],a['injury'],np.nan),aspect=sp[1]/sp[2]); distance_colorbar(f,im,ax); ax.set_title(SIDE_NAMES[i]+' · injury distance'); ax.set_axis_off(); self.image_scale(ax)
                    if a['front'].any() and not a['front'].all():ax.contour(a['front'],levels=[.5],colors='white',linewidths=.6)
        elif 'injury' in a:
            for i in range(2):
                ax=f.add_subplot(1,2,i+1); m=a[f'm{i}']; x=a['injury'][m]; y=a[f'd{i}'][m]; rows=median_profile(x,y,r['width']); n,pr,sr=correlation_summary(x,y)
                if kind==0:
                    good=np.flatnonzero(np.isfinite(x)&np.isfinite(y)); j=rng.choice(good,min(len(good),50000),replace=False); ax.scatter(x[j],y[j],s=3,alpha=.2,color=self.side_colors[i],rasterized=True)
                    if pr is not None:
                        q=np.array([x[good].min(),x[good].max()]); ax.plot(q,np.polyval(np.polyfit(x[good],y[good],1),q),color='black',label='Linear fit')
                    draw_median_profile(ax,rows,r['width'],'darkorange'); ax.set_title(SIDE_NAMES[i]+f' · n={n:,}'+(f'\nr={pr:.3f}; ρ={sr:.3f}' if pr is not None else '\nCorrelation undefined'))
                else:draw_median_profile(ax,rows,r['width'],self.side_colors[i],band=True); ax.set_title(SIDE_NAMES[i])
                if not n:ax.text(.5,.5,'No valid distance pairs',transform=ax.transAxes,ha='center')
                ax.set(xlabel='Distance to injury (µm)',ylabel=('Median ' if kind==1 else '')+'nearest opposite-pattern distance (µm)'); ax.set_ylim(bottom=0)
                if ax.get_legend_handles_labels()[0]:ax.legend()
        elif kind==0:
            ax=f.add_subplot(111)
            for i in range(2):
                v=a[f'd{i}'][a[f'm{i}']];
                if len(v):
                    ax.boxplot([v],positions=[i+1],showmeans=True,showfliers=False); q=rng.choice(v,min(len(v),30000),replace=False); ax.scatter(i+1+rng.uniform(-.15,.15,len(q)),q,s=2,alpha=.2,color=self.side_colors[i],rasterized=True)
            ax.set_xticks([1,2],SIDE_NAMES); ax.set_ylabel('Distance (µm)'); ax.set_title(r['name'])
        else:f.add_subplot(111).text(.5,.5,'Median spatial profiles require injury correlation',ha='center')
        return f
    def show_result(self,*args):
        if not hasattr(self,'result_layout') or self.tabs.currentIndex()!=1 or self.steps.currentIndex()!=3:return
        j=self.result_select.currentIndex(); k=self.plot_select.currentIndex()
        if self.projs is None:self.clear_result_view(); return
        if k==3:f=self.projection_figure(); key='clean'
        elif j<0 or j>=len(self.runs):self.clear_result_view(); return
        else:
            r=self.runs[j]; f=self.figure_for(r,k); key=r['id']+':'+str(k)
        self.figure=f; self.figure_key=key
        for i,style in self.styles.get(key,{}).items():
            if int(i)<len(f.axes):self.set_style(f.axes[int(i)],style)
        if self.result_canvas is not None:self.result_layout.removeWidget(self.result_canvas); self.result_canvas.deleteLater()
        self.result_canvas=FigureCanvasQTAgg(f); self.result_layout.addWidget(self.result_canvas,1); self.enable_copy_menu(self.result_canvas)
        self.panel_select.blockSignals(True); self.panel_select.clear()
        for i,ax in enumerate(f.axes):self.panel_select.addItem(str(i+1)+' · '+(ax.get_title().split('\n')[0] or 'Panel / colorbar'))
        self.panel_select.blockSignals(False); self.read_style(); self.result_canvas.draw_idle()
    def read_style(self,*args):
        if self.figure is None:return
        s=self.styles.get(getattr(self,'figure_key',''),{}).get(str(self.panel_select.currentIndex()),{})
        for k,w in self.style_fields.items():w.setText(str(s.get(k,'')))
    def set_style(self,ax,s):
        for k,fn in [('title_text',ax.set_title),('xlabel',ax.set_xlabel),('ylabel',ax.set_ylabel)]:
            if k in s:fn(s[k])
        if 'title' in s:ax.title.set_fontsize(s['title']); ax.xaxis.label.set_size(s['title']); ax.yaxis.label.set_size(s['title'])
        if 'ticks' in s:ax.tick_params(labelsize=s['ticks'])
        if 'xmin' in s or 'xmax' in s:ax.set_xlim(s.get('xmin',ax.get_xlim()[0]),s.get('xmax',ax.get_xlim()[1]))
        if 'ymin' in s or 'ymax' in s:ax.set_ylim(s.get('ymin',ax.get_ylim()[0]),s.get('ymax',ax.get_ylim()[1]))
        if ax.images and ('cmin' in s or 'cmax' in s):
            im=ax.images[0]; lo,hi=im.get_clim(); lo=s.get('cmin',lo); hi=s.get('cmax',hi)
            if lo>=hi:raise ValueError('Color min must be below max.')
            im.set_clim(lo,hi)
            if im.colorbar is not None:
                from matplotlib.ticker import AutoLocator
                im.colorbar.locator=AutoLocator(); im.colorbar.update_ticks()
    def apply_style(self):
        try:
            if self.figure is None:return
            i=self.panel_select.currentIndex(); s={k:(w.text() if k in ('title_text','xlabel','ylabel') else float(w.text())) for k,w in self.style_fields.items() if w.text().strip()}
            if any(not np.isfinite(v) for v in s.values() if isinstance(v,float)):raise ValueError('Use finite numbers.')
            if any(s.get(k,1)<=0 for k in ('title','ticks')):raise ValueError('Font must be positive.')
            self.set_style(self.figure.axes[i],s); self.styles.setdefault(self.figure_key,{}).setdefault(str(i),{}).update(s); self.result_canvas.draw_idle()
        except Exception as e:self.error(e)
    def export_figure(self):
        if self.figure is None:return
        p,_=Q.QFileDialog.getSaveFileName(self,'Export figure','','PNG (*.png);;PDF (*.pdf)')
        if p:self.figure.savefig(p if Path(p).suffix else p+'.png',dpi=300)
    def write_tables(self,r,out):
        a=self.data(r); sp=r['spacing']; out.mkdir(parents=True,exist_ok=True)
        with (out/'pixels.csv').open('w',newline='',encoding='utf-8-sig') as f,(out/'summary.csv').open('w',newline='',encoding='utf-8-sig') as g,(out/'median_profile.csv').open('w',newline='',encoding='utf-8-sig') as h:
            w=csv.writer(f); z=csv.writer(g); b=csv.writer(h); w.writerow(['side','x_px','y_px','x_um','y_um','intensity','distance_um','injury_distance_um']); z.writerow(['side','n_positive_pixels','n_valid_distances','mean_um','median_um','sd_um','pearson_r','spearman_rho']); b.writerow(['side','bin_start_um','bin_end_um','center_um','n','median_um','q25_um','q75_um'])
            for i in range(2):
                m=a[f'm{i}']; y,x=np.where(m); v=a[f'd{i}'][m]; injury=a['injury'][m] if 'injury' in a else None
                w.writerows((SIDE_NAMES[i],int(xx),int(yy),xx*sp[2],yy*sp[1],float(p),float(d) if np.isfinite(d) else '',float(injury[j]) if injury is not None else '') for j,(xx,yy,p,d) in enumerate(zip(x,y,a[f'p{i}'],v)))
                pr,sr=correlation_summary(injury,v)[1:] if injury is not None else (None,None); valid=v[np.isfinite(v)]; z.writerow([SIDE_NAMES[i],len(v),len(valid),float(valid.mean()) if len(valid) else '',float(np.median(valid)) if len(valid) else '',float(valid.std(ddof=1)) if len(valid)>1 else '',pr,sr])
                if injury is not None:b.writerows([SIDE_NAMES[i],*row] for row in median_profile(injury,v,r['width']))
        csv_to_excel(out)
    def export_tables(self):
        j=self.runlist.currentRow()
        if j<0:return self.error('Select a result.')
        p=Q.QFileDialog.getExistingDirectory(self,'Export selected tables')
        if p:
            try:self.write_tables(self.runs[j],Path(p))
            except Exception as e:self.error(e)
    def safe_name(self,name):
        import re
        return re.sub(r'[^\w.-]+','_',name).strip('._')[:70] or 'analysis'
    def export_all(self):
        if self.projs is None:return self.error('No projections.')
        p=Q.QFileDialog.getExistingDirectory(self,'Choose export parent')
        if not p:return
        name,ok=Q.QInputDialog.getText(self,'Export folder','Folder name',text='SOX10_results')
        if not ok:return
        try:
            root=Path(p)/self.safe_name(name)
            names=[]
            for default in ('Images','ROIs','Analyses'):
                n,ok=Q.QInputDialog.getText(self,'Subfolder','Name for '+default,text=default)
                if not ok:return
                names.append(self.safe_name(n))
            if len(set(names))!=3:raise ValueError('Choose distinct folder names.')
            root.mkdir(exist_ok=False)
            images,rois,analyses=[root/n for n in names]
            for d in (images,rois,analyses):d.mkdir()
            for i,a in enumerate(self.projs):self.write_tiff(images/(SIDE_NAMES[i]+'_projection.tif'),a)
            if self.vol is not None and not getattr(self,'stack_dirty',False):self.write_tiff(images/'oriented.tif',self.vol)
            for i,a in enumerate(getattr(self,'cropped',None) or []):self.write_tiff(images/(SIDE_NAMES[i]+'_prepared.tif'),a)
            (rois/'annotations.json').write_text(json.dumps(self.rois,indent=2),encoding='utf-8'); shape=self.projs[0].shape
            for j,r in enumerate(self.rois):
                if r['kind']!='point':
                    try:mask=injury_mask(shape,r['vertices'],r['kind']=='area')
                    except ValueError:mask=np.zeros(shape,bool)
                    self.write_tiff(rois/(f'{j+1:03d}_'+self.safe_name(r['name'])+'.tif'),mask.astype(np.uint8)*255)
            f=self.projection_figure()
            for i,style in self.styles.get('clean',{}).items():self.set_style(f.axes[int(i)],style)
            f.savefig(images/'clean_projections.png',dpi=300); f.savefig(images/'clean_projections.pdf')
            with (root/'analysis_index.csv').open('w',newline='',encoding='utf-8-sig') as f:
                w=csv.writer(f); w.writerow(['id','name','analysis','folder','threshold','bin_width_um'])
                for j,r in enumerate(self.runs):w.writerow([r['id'],r['name'],r.get('method',METHODS[r['kind']]),str(Path(names[2])/(f'{j+1:03d}_'+self.safe_name(r['name']))),r['threshold'],r['width']])
            self.write_session(root/'session.sox10')
            for j,r in enumerate(self.runs):
                self.statusBar().showMessage(f'Exporting {j+1}/{len(self.runs)}: '+r['name'])
                out=analyses/(f'{j+1:03d}_'+self.safe_name(r['name'])); self.write_tables(r,out); a=self.data(r)
                for i in range(2):self.write_tiff(out/(SIDE_NAMES[i]+'_selected_tissue.tif'),np.where(a[f't{i}'],self.projs[i],0),r['spacing'])
                for key,val in a.items():
                    if val.ndim==2:
                        self.write_tiff(out/(key+'.tif'),val.astype(np.uint8)*255 if val.dtype==bool else val.astype(np.float32) if np.issubdtype(val.dtype,np.floating) else val,r['spacing'])
                        if key.startswith('d') or key=='injury':
                            norm=panel_norm(val); scaled=norm(np.nan_to_num(val)) if norm.vmin!=norm.vmax else np.full(val.shape,.5); rgb=colormaps['viridis'](scaled,bytes=True)[...,:3].copy(); rgb[~np.isfinite(val)]=0; tifffile.imwrite(out/(key+'_viridis.tif'),rgb,photometric='rgb')
                (out/'settings.json').write_text(json.dumps(r,indent=2),encoding='utf-8')
                for k in ([0,1,2,4] if r['kind']>=3 else [0,2,4]):
                    f=self.figure_for(r,k)
                    for i,s in self.styles.get(r['id']+':'+str(k),{}).items():self.set_style(f.axes[int(i)],s)
                    stem=['plot','median_profile','maps','clean','selected_tissue'][k]; f.savefig(out/(stem+'.png'),dpi=300); f.savefig(out/(stem+'.pdf'))
            self.statusBar().showMessage('Exported '+str(root),10000)
        except Exception as e:self.error(e)
    def write_session(self,path):
        import zipfile
        if self.projs is None and self.raw is None:raise ValueError('No images.')
        st=dict(version=12,source=getattr(self,'source',''),spacing=self.spacing.tolist(),rois=self.rois,runs=self.runs,styles=self.styles,colors=self.side_colors,threshold=self.threshold.value(),width=self.profile_width.value(),scale=self.scale_um.value(),pangles=getattr(self,'pangles',[0.,0.]),pshifts=getattr(self,'pshifts',np.zeros((2,2))).tolist(),color_projections=self.color_projections.isChecked(),show_scales=self.show_scales.isChecked(),stack_dirty=getattr(self,'stack_dirty',False))
        if self.raw is not None:st['orientation']=dict(angles=self.angles.tolist(),shift=self.shift.tolist(),sideangles=self.sideangles.tolist(),sideshift=self.sideshift.tolist(),original_spacing=self.original_spacing.tolist(),factors=self.factors.tolist(),split=self.split.value(),inj=self.inj.currentIndex(),crop=[w.value() for w in self.crop],stage=self.stage)
        tmp=Path(str(path)+'.partial')
        with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=1,allowZip64=True) as z:
            z.writestr('manifest.json',json.dumps(st));
            if self.raw is not None:
                with z.open('raw.npy','w',force_zip64=True) as f:np.save(f,self.raw,allow_pickle=False)
            for key,seq in [('projection',self.projs or []),('base',getattr(self,'baseprojs',[]) if self.projs is not None else []),('cropped',getattr(self,'cropped',None) or [])]:
                for i,a in enumerate(seq):
                    with z.open(f'{key}{i}.npy','w',force_zip64=True) as f:np.save(f,a,allow_pickle=False)
            for r in self.runs:z.write(Path(self.work.name)/(r['id']+'.npz'),'runs/'+r['id']+'.npz',compress_type=zipfile.ZIP_STORED)
        os.replace(tmp,path)
    def save_session(self):
        p,_=Q.QFileDialog.getSaveFileName(self,'Save editable session','','SOX10 session (*.sox10)')
        if p:
            try:
                self.write_session(p if p.endswith('.sox10') else p+'.sox10'); self.statusBar().showMessage('Session saved',5000); return True
            except Exception as e:self.error(e)
        return False
    def open_session(self):
        import zipfile,re
        if not self.confirm_replace():return
        p,_=Q.QFileDialog.getOpenFileName(self,'Open session','','SOX10 session (*.sox10)')
        if not p:return
        try:
            with zipfile.ZipFile(p) as z:
                st=json.loads(z.read('manifest.json'))
                if st['version']!=12:raise ValueError('Unsupported session version.')
                def arr(k):
                    with z.open(k+'.npy') as f:return np.load(f,allow_pickle=False)
                projs=[arr('projection'+str(i)) for i in range(2)] if 'projection0.npy' in z.namelist() else None; base=[arr('base'+str(i)) for i in range(2)] if projs is not None else None; cropped=[arr('cropped'+str(i)) for i in range(2)] if 'cropped0.npy' in z.namelist() else None
                raw=arr('raw') if 'raw.npy' in z.namelist() else None
                for r in st['runs']:
                    rid=r['id']
                    if not re.fullmatch('[0-9a-f]{32}',rid):raise ValueError('Invalid run ID.')
                    with z.open('runs/'+rid+'.npz') as src,(Path(self.work.name)/(rid+'.npz')).open('wb') as dst:shutil.copyfileobj(src,dst)
            self.raw=self.vol=self.sides=None; self.cropped=cropped; self.source=st['source']; self.spacing=np.asarray(st['spacing']);
            if projs is not None:self.start_projections(projs)
            else:self.projs=None; self.new_data(); self.adraw(); self.roi_draw()
            self.baseprojs=base; self.pangles=st['pangles']; self.pshifts=np.asarray(st['pshifts']); self.rois=st['rois']; self.runs=st['runs']; self.styles=st['styles']; self.side_colors=st['colors']; self.threshold.setValue(st['threshold']); self.profile_width.setValue(st['width']); self.scale_um.setValue(st['scale']); self.refresh_rois(); self.refresh_runs(); self.color_projections.setChecked(st.get('color_projections',True)); self.show_scales.setChecked(st.get('show_scales',True)); self.refresh_colors(); self.restore_orientation(raw,st.get('orientation')); self.stack_dirty=st.get('stack_dirty',False); self.go_to(1 if projs is not None else 0)
        except Exception as e:self.error(e)
    def restore_orientation(self,raw,st):
        if raw is None or st is None:
            self.fig.clear(); self.canvas.draw_idle(); self.info.setText('Prepared images loaded; 3D source unavailable.'); return
        self.raw=raw
        for k in ('angles','shift','sideangles','sideshift','original_spacing','factors'):setattr(self,k,np.array(st[k]))
        self.stage=st['stage']; self.stagebox.blockSignals(True); self.stagebox.setCurrentIndex(self.stage); self.stagebox.blockSignals(False)
        for w in [self.split,self.inj,*self.crop]:w.blockSignals(True)
        self.split.setRange(1,raw.shape[2]-1); self.split.setValue(st['split']); self.inj.setCurrentIndex(st['inj'])
        for w,v in zip(self.crop,st['crop']):w.setRange(0,raw.shape[0]-1); w.setValue(v)
        for w in [self.split,self.inj,*self.crop]:w.blockSignals(False)
        self.vmax=max(float(np.percentile(raw[::max(1,raw.shape[0]//12)],99.8)),1e-9); self.vol=transform(raw,self.spacing,self.angles,self.shift); self.refresh()
    def batch_add(self):
        import zipfile
        paths,_=Q.QFileDialog.getOpenFileNames(self,'Add sessions','','SOX10 session (*.sox10)')
        for p in paths:
            try:
                p=str(Path(p).resolve())
                if p in self.batch_names:continue
                with zipfile.ZipFile(p) as z:st=json.loads(z.read('manifest.json'))
                if st.get('version')!=12:raise ValueError('Unsupported session version.')
                if not st['runs']:raise ValueError('No saved analyses in '+p)
                name=Path(p).stem; base=name; n=2
                while name in self.batch_names.values():name=f'{base} ({n})'; n+=1
                self.batch_names[p]=name; self.batch_colors[p]=colormaps['tab10'](len(self.batch_names)-1 if len(self.batch_names)<=10 else (len(self.batch_names)-1)%10)
                for r in st['runs']:
                    idx=len(self.batch_paths); self.batch_paths.append((p,r)); item=Q.QListWidgetItem(name+' | '+r['name']); item.setData(QtCore.Qt.ItemDataRole.UserRole,idx); self.batchlist.addItem(item)
            except Exception as e:self.error(e)
    def batch_items(self,all_if_empty=False):
        selected=set(self.batchlist.row(i) for i in self.batchlist.selectedItems())
        return [self.batch_paths[self.batchlist.item(j).data(QtCore.Qt.ItemDataRole.UserRole)] for j in range(self.batchlist.count()) if j in selected or (all_if_empty and not selected)]
    def batch_rename(self):
        items=self.batch_items(); paths=list(dict.fromkeys(p for p,r in items))
        if len(paths)!=1:return self.error('Select one sample (one or more of its analyses).')
        p=paths[0]; name,ok=Q.QInputDialog.getText(self,'Rename sample','Sample name',text=self.batch_names[p]); name=name.strip()
        if not ok or not name:return
        if name in [v for k,v in self.batch_names.items() if k!=p]:return self.error('Choose a unique sample name.')
        self.batch_names[p]=name
        for j in range(self.batchlist.count()):
            item=self.batchlist.item(j); path,r=self.batch_paths[item.data(QtCore.Qt.ItemDataRole.UserRole)]
            if path==p:item.setText(name+' | '+r['name'])
    def batch_color(self):
        from matplotlib.colors import to_hex
        paths=list(dict.fromkeys(p for p,r in self.batch_items()))
        if len(paths)!=1:return self.error('Select analyses from one sample to change its color.')
        p=paths[0]; c=Q.QColorDialog.getColor(QtGui.QColor(to_hex(self.batch_colors[p])),self,'Sample color')
        if c.isValid():self.batch_colors[p]=c.name()
    def batch_remove(self):
        for j in sorted([self.batchlist.row(i) for i in self.batchlist.selectedItems()],reverse=True):self.batchlist.takeItem(j)
        active={self.batch_paths[self.batchlist.item(j).data(QtCore.Qt.ItemDataRole.UserRole)][0] for j in range(self.batchlist.count())}
        for p in list(self.batch_names):
            if p not in active:self.batch_names.pop(p); self.batch_colors.pop(p)
    def batch_clear(self):
        self.batch_paths=[]; self.batch_names.clear(); self.batch_colors.clear(); self.batchlist.clear(); self.bf.clear(); self.bc.draw_idle()
    def batch_plot(self):
        import zipfile
        try:
            items=self.batch_items(True)
            if not items:raise ValueError('Add and select analyses to compare.')
            if len({r['kind']>=3 for _,r in items})>1:raise ValueError('Compare correlation analyses or ROI analyses separately.')
            fields={k:w.text().strip() for k,w in self.batch_fields.items()}; nums={k:float(v) for k,v in fields.items() if v and k not in ('title','xlabel','ylabel')}
            if any(not np.isfinite(v) for v in nums.values()):raise ValueError('Enter finite aesthetic values.')
            if any(nums.get(k,1)<=0 for k in ('font','ticks','legend','line','marker')):raise ValueError('Font and line sizes must be positive.')
            for k in ('x','y'):
                if k+'min' in nums and k+'max' in nums and nums[k+'min']>=nums[k+'max']:raise ValueError('Minimum must be below maximum.')
            self.bf.clear(); corr=items[0][1]['kind']>=3; axes=[self.bf.add_subplot(1,2,i+1) for i in range(2)]
            counts={p:sum(q==p for q,_ in items) for p,_ in items}
            labels=[self.batch_names[p] if self.batch_short.isChecked() and counts[p]==1 else self.batch_names[p]+' / '+r['name'] for p,r in items]
            for j,(p,r) in enumerate(items):
                color=self.batch_colors[p]
                with zipfile.ZipFile(p) as z, np.load(io.BytesIO(z.read('runs/'+r['id']+'.npz')),allow_pickle=False) as a:
                    for i,ax in enumerate(axes):
                        m=a[f'm{i}']; v=a[f'd{i}'][m]; label=labels[j]
                        if corr:
                            rows=median_profile(a['injury'][m],v,r['width']); before=len(ax.lines); draw_median_profile(ax,rows,r['width'],color,label,False)
                            for line in ax.lines[before:]:line.set_linewidth(nums.get('line',2)); line.set_markersize(nums.get('marker',3))
                            if self.batch_band.isChecked() and len(rows):
                                cuts=np.flatnonzero(rows[1:,0]-rows[:-1,0]>r['width']*1.00001)+1 if r['width'] else []
                                for part in np.split(rows,cuts):ax.fill_between(part[:,2],part[:,5],part[:,6],color=color,alpha=.16)
                        else:
                            v=v[np.isfinite(v)]
                            if len(v):
                                ax.boxplot([v],positions=[j+1],showmeans=self.batch_mean.isChecked(),showfliers=False,patch_artist=True,boxprops={'facecolor':color,'alpha':.4},medianprops={'color':color,'linewidth':nums.get('line',2)})
            for i,ax in enumerate(axes):
                ax.set_title(SIDE_NAMES[i]); ax.set_ylabel(fields['ylabel'] or ('Median nearest opposite-pattern distance (µm)' if corr else 'Distance (µm)')); ax.set_xlabel(fields['xlabel'] or ('Distance to injury (µm)' if corr else 'Sample'))
                if not corr:ax.set_xticks(range(1,len(items)+1),labels,rotation=nums.get('rotation',35),ha='right'); ax.set_xlim(.5,len(items)+.5)
                elif self.batch_legend.isChecked() and ax.get_legend_handles_labels()[0]:ax.legend(fontsize=nums.get('legend',9))
                self.set_style(ax,{k:v for k,v in nums.items() if k in ('xmin','xmax','ymin','ymax','ticks') } | {'title':nums.get('font',12)})
            if fields['title']:self.bf.suptitle(fields['title'],fontsize=nums.get('font',12))
            self.bc.draw_idle()
        except Exception as e:self.error(e)
    def batch_tables(self):
        import zipfile
        items=self.batch_items(True)
        if not items:return self.error('Add analyses to export.')
        p=Q.QFileDialog.getExistingDirectory(self,'Export across-embryo tables')
        if not p:return
        try:
            import contextlib
            out=Path(p)/'across_embryos'; n=2
            while out.exists():out=Path(p)/f'across_embryos_{n}'; n+=1
            out.mkdir()
            raw=Q.QMessageBox.question(self,'Combined tables','Include every individual pixel? This can make the Excel workbook very large.',Q.QMessageBox.StandardButton.Yes|Q.QMessageBox.StandardButton.No)==Q.QMessageBox.StandardButton.Yes
            with contextlib.ExitStack() as stack:
                def writer(name,header):
                    w=csv.writer(stack.enter_context((out/(name+'.csv')).open('w',newline='',encoding='utf-8-sig'))); w.writerow(header); return w
                prefix=['sample_order','sample','session','analysis','run_id','method','side']
                w=writer('embryo_summary',prefix+['positive_pixels','valid_distances','mean_um','median_um','sd_um','pearson_r','spearman_rho']); b=writer('median_profiles',prefix+['bin_width_um','bin_start_um','bin_end_um','center_um','n','median_um','q25_um','q75_um'])
                pix=writer('all_pixels',prefix+['x_px','y_px','x_um','y_um','intensity','distance_um','injury_distance_um']) if raw else None
                wide=writer('paired_summary',['sample_order','sample','analysis','run_id','method','cut_n','contralateral_n','cut_mean_um','contralateral_mean_um','cut_median_um','contralateral_median_um'])
                for j,(path,r) in enumerate(items,1):
                    stats=[]; method=METHODS[r['kind']]; sample=self.batch_names[path]
                    with zipfile.ZipFile(path) as z, np.load(io.BytesIO(z.read('runs/'+r['id']+'.npz')),allow_pickle=False) as a:
                        for i in range(2):
                            m=a[f'm{i}']; v=a[f'd{i}'][m]; vv=v[np.isfinite(v)]; x=a['injury'][m] if 'injury' in a else None; pr,sr=correlation_summary(x,v)[1:] if x is not None else (None,None); label=[j,sample,path,r['name'],r['id'],method,SIDE_NAMES[i]]
                            mean=float(vv.mean()) if len(vv) else ''; med=float(np.median(vv)) if len(vv) else ''; stats.append((len(vv),mean,med)); w.writerow([*label,len(v),len(vv),mean,med,float(vv.std(ddof=1)) if len(vv)>1 else '',pr,sr])
                            if x is not None:b.writerows([*label,r['width'],*row] for row in median_profile(x,v,r['width']))
                            if pix is not None:
                                yy,xx=np.where(m); sp=r['spacing']; pix.writerows([*label,int(px),int(py),px*sp[2],py*sp[1],float(intensity),float(d) if np.isfinite(d) else '',float(x[k]) if x is not None else ''] for k,(px,py,intensity,d) in enumerate(zip(xx,yy,a[f'p{i}'],v)))
                    wide.writerow([j,sample,r['name'],r['id'],method,stats[0][0],stats[1][0],stats[0][1],stats[1][1],stats[0][2],stats[1][2]])
            csv_to_excel(out); self.statusBar().showMessage('Combined tables saved: '+str(out),10000)
        except Exception as e:self.error(e)
    def batch_export(self):
        p,_=Q.QFileDialog.getSaveFileName(self,'Export comparison','','PNG (*.png);;PDF (*.pdf)')
        if p:self.bf.savefig(p if Path(p).suffix else p+'.png',dpi=300)
    def closeEvent(self,event):
        if self.raw is None and self.projs is None:event.accept(); return
        opts=Q.QMessageBox.StandardButton
        ans=Q.QMessageBox.question(self,'Close SOX10','Save your editable session before closing?',opts.Save|opts.Discard|opts.Cancel,opts.Save)
        if ans==opts.Discard or (ans==opts.Save and self.save_session()):event.accept()
        else:event.ignore()


def main():
    app=Q.QApplication.instance() or Q.QApplication(sys.argv); window=App(); window.show(); return app,window

if __name__=='__main__':
    app,window=main()
    if not getattr(sys,'ps1',None) and 'IPython' not in sys.modules:sys.exit(app.exec())
