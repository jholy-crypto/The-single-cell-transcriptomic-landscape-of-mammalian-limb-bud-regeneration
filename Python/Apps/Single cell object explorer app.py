"""Run in Spyder after %gui qt, or launch as a standalone Python script. Open an H5AD file or reuse an existing adata object."""
import sys
import traceback
import re
from pathlib import Path
from io import BytesIO
import numpy as np
import pandas as pd
from scipy.sparse import issparse
from scipy.cluster.hierarchy import linkage, leaves_list
from matplotlib import colormaps, rc_context
from matplotlib.figure import Figure
from matplotlib import patheffects
from matplotlib.colors import to_rgb, to_hex
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from qtpy.QtCore import Qt, QTimer
from qtpy.QtGui import QColor, QImage, QKeySequence
from qtpy.QtWidgets import (QApplication, QWidget, QVBoxLayout, QHBoxLayout,
    QFormLayout, QComboBox, QLabel, QPushButton, QListWidget, QListWidgetItem,
    QAbstractItemView, QDoubleSpinBox, QSpinBox, QFileDialog, QCheckBox,
    QMessageBox, QSplitter, QCompleter, QScrollArea, QStackedWidget, QButtonGroup, QGridLayout, QSlider,
    QDialog, QDialogButtonBox, QLineEdit, QColorDialog, QMenu, QShortcut, QPlainTextEdit, QToolButton, QSizePolicy, QTableWidget, QTableWidgetItem)


def load_h5ad_file(filename):
    import anndata as ad
    try:
        return ad.read_h5ad(filename)
    except Exception as exc:
        # AnnData 0.11 cannot decode the null dataset encoding used by 0.12.
        if type(exc).__name__ != 'IORegistryError' or "encoding_type='null'" not in str(exc):
            raise
        import h5py
        from anndata._io.specs.registry import _REGISTRY
        from anndata._io.specs import IOSpec

        @_REGISTRY.register_read(h5py.Dataset, IOSpec('null', '0.1.0'))
        def read_null(elem, *, _reader):
            return None

        return ad.read_h5ad(filename)


def choose_h5ad(parent=None, directory=''):
    filename, _ = QFileDialog.getOpenFileName(
        parent, 'Open AnnData dataset', str(directory),
        'AnnData files (*.h5ad);;All files (*)')
    return filename


def validate_dataset(data):
    if not data.obs.columns.is_unique: raise ValueError('Observation column names must be unique.')
    if data.n_obs == 0 or data.n_vars == 0:
        raise ValueError('The dataset must contain cells and genes.')
    if not data.var_names.is_unique:
        raise ValueError('Gene names must be unique for this app.')


def response_mean(matrix, mode):
    """Return pooled cell mean on linear scale, or pooled counts per million."""
    mat=matrix.astype(float,copy=True)
    vals=mat.data if issparse(mat) else np.asarray(mat)
    if not np.isfinite(vals).all() or (vals<0).any(): raise ValueError('Response input must be finite and nonnegative.')
    if mode=='Raw counts (pooled CPM)':
        if not np.allclose(vals,np.round(vals),rtol=0,atol=1e-6): raise ValueError('Raw counts must be integer-valued.')
        sums=np.asarray(mat.sum(axis=0)).ravel(); total=sums.sum()
        if total<=0: raise ValueError('Zero total library count in an arm.')
        out=1e6*sums/total
    else:
        if mode=='Natural log1p normalized expression':
            with np.errstate(over='raise'): np.expm1(vals,out=vals)
        out=np.asarray(mat.mean(axis=0)).ravel()
    if not np.isfinite(out).all(): raise ValueError('Nonfinite group mean.')
    return out


def response_effects(genes,means,pseudocount,min_mean):
    a,b,c,d=np.asarray(means,dtype=float)
    R=np.log2(b+pseudocount)-np.log2(a+pseudocount)
    NR=np.log2(d+pseudocount)-np.log2(c+pseudocount)
    mx=np.maximum.reduce([a,b,c,d])
    return pd.DataFrame(dict(gene=list(map(str,genes)),R_ref_mean=a,R_post_mean=b,NR_ref_mean=c,NR_post_mean=d,R_log2FC=R,NR_log2FC=NR,interaction=R-NR,baseline_stage_log2FC=np.log2(a+pseudocount)-np.log2(c+pseudocount),post_stage_log2FC=np.log2(b+pseudocount)-np.log2(d+pseudocount),eligible=(mx>0)&(mx>=min_mean)))


class GeneKineticsExplorer(QWidget):
    def __init__(self, adata=None, source_path=None):
        super().__init__()
        self.adata = None
        self.source_path = None
        self.results = None
        self._building = True
        self.setWindowTitle('Gene kinetics explorer — V22 (cluster labels)')
        self.resize(1450, 900)
        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.timeout.connect(self.plot_data)
        self.build_shell()
        # Empty schema only: no synthetic cells or genes, and no analysis enabled.
        from types import SimpleNamespace
        empty = SimpleNamespace(obs=pd.DataFrame(columns=['stade','group','sample']),
            var_names=pd.Index([]), layers={}, obsm={}, uns={})
        self.install_controls(empty, None, loaded=False)
        if adata is not None:
            self.open_dataset(adata, source_path=source_path)

    def choose_metadata(self, data, defaults=None):
        dialog = QDialog(self)
        dialog.setWindowTitle('Map dataset metadata')
        layout = QVBoxLayout(dialog)
        note = QLabel('Choose the observation columns for your experiment. All three are optional. '
                      'Unassigned roles pool all cells; they do not represent real stages, timepoints or samples. '
                      'Only assign a timepoint column if it really describes time or ordered conditions.')
        note.setWordWrap(True); layout.addWidget(note)
        form = QFormLayout(); layout.addLayout(form)
        columns = [c for c in data.obs.columns if isinstance(c, str) and data.obs[c].notna().any()]
        aliases = [('stade','stage','developmental_stage','condition','treatment'),
                   ('group','timepoint','time_point','time','day','age'),
                   ('samples','sample','sample_id','donor','donor_id','orig.ident','replicate')]
        labels = ('Stage / condition (plot series)', 'Timepoint / ordered condition (X axis)', 'Sample / replicate')
        boxes = []
        for i, (label, names) in enumerate(zip(labels, aliases)):
            box = QComboBox(); box.addItem('Not assigned — pool all cells', None)
            for col in columns: box.addItem(col, col)
            guess = defaults[i] if defaults is not None else next((c for n in names for c in columns if c.casefold()==n.casefold()), None)
            if guess is not None:
                index = box.findData(guess)
                if index >= 0: box.setCurrentIndex(index)
            boxes.append(box); form.addRow(label, box)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(dialog.accept); buttons.rejected.connect(dialog.reject)
        layout.addWidget(buttons)
        while dialog.exec_():
            roles = tuple(box.currentData() for box in boxes)
            assigned = [c for c in roles if c is not None]
            if len(set(assigned)) == len(assigned): return roles
            QMessageBox.warning(dialog, 'Metadata mapping', 'Please select distinct columns for assigned roles.')
        return None

    def remap_metadata(self):
        if self.adata is None: return
        roles = self.choose_metadata(self.adata, self.metadata_roles)
        if roles is None or roles == self.metadata_roles: return
        if QMessageBox.question(self, 'Remap metadata', 'Reset analysis controls and computed results? Export results first.',
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes: return
        try: self.install_controls(self.adata, self.source_path, roles=roles)
        except Exception as exc:
            traceback.print_exc(); QMessageBox.critical(self, 'Cannot remap metadata', str(exc))

    def install_controls(self, data, source_path, loaded=True, roles=None):
        # Stage a fresh set of dataset-dependent controls offscreen. The main
        # window, navigation, splitter, plot canvas and toolbar never change.
        old_tabs = self.tabs
        active = max(0, old_tabs.currentIndex())
        snapshot = self.__dict__.copy()
        new_tabs = QStackedWidget()
        self._building = True
        self.timer.stop()
        try:
            self.tabs = new_tabs
            self.adata = data
            self.metadata_roles = roles if roles is not None else ('stade', 'group', 'sample')
            self.obs = data.obs.copy()
            mapped = []
            for role, col in zip(('stage', 'timepoint', 'sample'), self.metadata_roles):
                if col is None:
                    col = 'Unassigned ' + role
                    while col in self.obs.columns: col += '_'
                    self.obs[col] = 'All cells (no ' + role + ' assigned)'
                mapped.append(col)
            self.stage_col, self.time_col, self.sample_col = mapped
            self.results = None
            self._velocity_cache = {}
            self.custom_colors = {}
            self.score_values = {}
            self.de_results = None
            self.response_results = None
            self.response_go_background = None
            self.go_results = None
            self.__dict__.pop('de_background', None)
            self.build_controls()
            new_tabs.setMinimumHeight(180)
            new_tabs.setCurrentIndex(min(active, new_tabs.count()-1))
            new_tabs.currentChanged.connect(self.sync_navigation)
        except Exception:
            new_tabs.deleteLater()
            self.__dict__.clear()
            self.__dict__.update(snapshot)
            raise
        self.setUpdatesEnabled(False)
        try:
            self.left_layout.replaceWidget(old_tabs, new_tabs)
            old_tabs.hide()
            old_tabs.deleteLater()
            new_tabs.show()
            # Keep navigation accessible even before import, but disable its
            # data-dependent contents and the plotting/export actions.
            new_tabs.setEnabled(loaded)
            self.sync_navigation(new_tabs.currentIndex())
            self.adata = data if loaded else None
            self.source_path = Path(source_path) if source_path else None
            self.batch_selector.blockSignals(True)
            self.batch_selector.clear()
            self.batch_selector.blockSignals(False)
            for widget in self.analysis_actions:
                widget.setEnabled(loaded)
            self.canvas.setEnabled(loaded)
            self.toolbar.setEnabled(loaded)
            self.shortcut.setEnabled(loaded)
            self.figure.clear()
            if loaded:
                label = self.source_path.name if self.source_path else 'In-memory AnnData'
                self.dataset_label.setText(f'{label} | {data.n_obs:,} cells × {data.n_vars:,} genes\n' + ' | '.join(f'{r}: {c or "not assigned"}' for r,c in zip(('Stage','Time','Sample'),self.metadata_roles)))
                self.dataset_label.setToolTip(str(self.source_path) if self.source_path else 'Existing Python object')
                self.setWindowTitle('Gene kinetics explorer — V22 (cluster labels) — ' + label)
                self.status.setText('Dataset loaded. Choose a plot and settings.')
            else:
                ax = self.figure.add_subplot(111)
                ax.set_axis_off()
                ax.text(.5,.5,'Import an AnnData dataset to begin',ha='center',va='center',
                        transform=ax.transAxes,fontsize=16,color='gray')
                self.status.setText('No dataset loaded. Click Import dataset (.h5ad).')
            self.canvas.draw_idle()
        finally:
            self._building = False
            self.setUpdatesEnabled(True)
        if loaded:
            self.plot_data()

    def sync_navigation(self, index):
        button = self.nav_buttons.button(index)
        if button is not None:
            button.setChecked(True)

    def browse_dataset(self):
        start = self.source_path.parent if self.source_path else Path.home()
        filename = choose_h5ad(self, start)
        if not filename:
            return
        if self.adata is not None:
            answer = QMessageBox.question(
                self, 'Switch dataset',
                'Open a new dataset? This resets app settings, computed scores, '
                'DE/GO results and cached velocity projections. Export any results '
                'you want to keep first. Source files will not be modified.',
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No)
            if answer != QMessageBox.Yes:
                return
        self.open_dataset(filename=filename)

    def open_dataset(self, data=None, filename=None, source_path=None):
        self.timer.stop()
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            if filename is not None:
                data = load_h5ad_file(filename)
            validate_dataset(data)
            roles = self.choose_metadata(data)
            if roles is None: return
            self.install_controls(data, filename or source_path, roles=roles)
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, 'Cannot open dataset', str(exc))
        finally:
            QApplication.restoreOverrideCursor()

    def reuse_dataset(self):
        data = globals().get('adata')
        if data is None:
            QMessageBox.information(self, 'No AnnData', 'No adata object is available in this namespace.')
            return
        if self.adata is not None and QMessageBox.question(self, 'Switch dataset',
                'Switch to the in-memory AnnData? Current settings and results will be reset.',
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
            return
        self.open_dataset(data)

    def categories(self, col):
        s = self.obs[col].dropna()
        if isinstance(s.dtype, pd.CategoricalDtype):
            seen = set(s.astype(str))
            return list(dict.fromkeys(str(x) for x in s.cat.categories if str(x) in seen))
        return list(dict.fromkeys(s.astype(str)))

    def schedule(self, *args):
        if not self._building and self.adata is not None:
            self.timer.start(180)

    def combo(self, form, label, values, default=None):
        w = QComboBox(); w.addItems(list(map(str, values)))
        if default is not None: w.setCurrentText(str(default))
        form.addRow(label, w); w.currentIndexChanged.connect(self.schedule)
        return w

    def check(self, form, label, default=False):
        w = QCheckBox(label); w.setChecked(default)
        form.addRow(w); w.toggled.connect(self.schedule)
        return w

    def field(self, form, label, hint='', default=''):
        w = QLineEdit(default); w.setPlaceholderText(hint)
        form.addRow(label, w); w.editingFinished.connect(self.schedule)
        return w

    def number(self, form, label, lo, hi, default, decimals=3):
        w = QDoubleSpinBox(); w.setDecimals(decimals); w.setRange(lo, hi)
        w.setValue(default); w.setSingleStep(0.1)
        form.addRow(label, w); w.valueChanged.connect(self.schedule)
        return w

    def slider(self, form, label, lo, hi, default, scale=1):
        row = QWidget(); layout = QHBoxLayout(row); layout.setContentsMargins(0,0,0,0)
        w = QSlider(Qt.Horizontal); w.setRange(lo, hi); w.setValue(default)
        value = QLabel(f'{default/scale:g}'); value.setMinimumWidth(44)
        w.valueChanged.connect(lambda v: value.setText(f'{v/scale:g}'))
        w.valueChanged.connect(self.schedule)
        layout.addWidget(w); layout.addWidget(value); form.addRow(label, row)
        return w

    def tab(self, title):
        scroll = QScrollArea(); scroll.setWidgetResizable(True)
        body = QWidget(); form = QFormLayout(body)
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        scroll.setWidget(body)
        index = self.tabs.addWidget(scroll)
        # Navigation buttons are permanent and created by build_shell.
        if self.nav_buttons.button(index).text() != title:
            raise RuntimeError('Unexpected module order: ' + title)
        return form

    def order_list(self, form, label, col):
        w = QListWidget(); w.setDragDropMode(QAbstractItemView.InternalMove)
        w.setDefaultDropAction(Qt.MoveAction)
        w.setSelectionMode(QAbstractItemView.SingleSelection)
        for name in self.categories(col):
            item = QListWidgetItem(name); item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
            item.setCheckState(Qt.Checked); w.addItem(item)
        w.setMinimumHeight(145)
        form.addRow(QLabel(label + ' — drag to order, check to include'))
        form.addRow(w)
        row = QWidget(); box = QHBoxLayout(row); box.setContentsMargins(0,0,0,0)
        for text, state in [('All', Qt.Checked), ('None', Qt.Unchecked)]:
            b = QPushButton(text)
            b.clicked.connect(lambda _, s=state, widget=w: self.set_checks(widget,s))
            box.addWidget(b)
        form.addRow(row)
        w.itemChanged.connect(self.schedule); w.model().rowsMoved.connect(self.schedule)
        return w

    def set_checks(self, w, state):
        w.blockSignals(True)
        for i in range(w.count()): w.item(i).setCheckState(state)
        w.blockSignals(False); self.schedule()

    @staticmethod
    def order(w, checked=True):
        return [w.item(i).text() for i in range(w.count())
                if not checked or w.item(i).checkState() == Qt.Checked]

    def build_shell(self):
        root = QVBoxLayout(self)
        split = QSplitter(Qt.Horizontal); root.addWidget(split)
        split.setChildrenCollapsible(False)
        left = QWidget(); left_layout = QVBoxLayout(left); split.addWidget(left)
        self.left_layout = left_layout
        left.setMinimumWidth(320)
        browse = QPushButton('Import / switch dataset (.h5ad)…')
        browse.clicked.connect(self.browse_dataset)
        left_layout.addWidget(browse)
        reuse = QPushButton('Use AnnData already in Spyder')
        reuse.clicked.connect(self.reuse_dataset); left_layout.addWidget(reuse)
        remap = QPushButton('Map / change metadata columns…')
        remap.clicked.connect(self.remap_metadata); left_layout.addWidget(remap)
        self.dataset_label = QLabel('No dataset loaded')
        self.dataset_label.setWordWrap(True); left_layout.addWidget(self.dataset_label)
        left_layout.addWidget(QLabel('Analysis modules'))
        navigation = QWidget(); self.nav_grid = QGridLayout(navigation)
        self.nav_grid.setContentsMargins(0, 0, 0, 0)
        self.nav_grid.setSpacing(5)
        self.nav_grid.setColumnStretch(0, 1); self.nav_grid.setColumnStretch(1, 1)
        navigation.setStyleSheet('QPushButton { padding: 5px; } QPushButton:checked { background-color: #285D91; color: white; font-weight: bold; }')
        self.nav_buttons = QButtonGroup(self); self.nav_buttons.setExclusive(True)
        left_layout.addWidget(navigation)
        modules = ['Data','Order / filters','Clusters','Population dynamics','UMAP / features',
                   'Velocity','Scores / heatmap','Violin / dotplot','DE / GO','Differential response','Metadata / identities']
        for index,title in enumerate(modules):
            button = QPushButton(title); button.setCheckable(True); button.setMinimumHeight(32)
            button.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
            self.nav_buttons.addButton(button,index)
            self.nav_grid.addWidget(button,index//2,index%2)
            button.clicked.connect(lambda checked=False,i=index: self.tabs.setCurrentIndex(i))
        self.nav_buttons.button(0).setChecked(True)
        self.tabs = QStackedWidget(); left_layout.addWidget(self.tabs, 1)
        self.analysis_actions = []
        for label, callback in [('Generate plot',self.plot_data),('Copy plot (600 DPI)',lambda: self.copy_plot(600)),('Save figure',self.save_figure),('Export CSV',self.save_csv)]:
            b=QPushButton(label); b.clicked.connect(callback); left_layout.addWidget(b); self.analysis_actions.append(b)
        right = QWidget(); right_layout = QVBoxLayout(right); split.addWidget(right)
        self.figure = Figure(figsize=(8,6),dpi=110,constrained_layout=True)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.toolbar = NavigationToolbar2QT(self.canvas,self)
        right_layout.addWidget(self.toolbar)
        nav = QHBoxLayout()
        for label, cb in [('Previous gene', lambda: self.step_gene(-1)), ('Next gene', lambda: self.step_gene(1)), ('Save all plots', self.save_batch), ('Export all CSV', self.export_batch_csv)]:
            b = QPushButton(label); b.clicked.connect(cb); nav.addWidget(b); self.analysis_actions.append(b)
        self.batch_selector = QComboBox(); self.batch_selector.currentTextChanged.connect(self.select_batch_gene)
        self.analysis_actions.append(self.batch_selector); nav.addWidget(self.batch_selector, 1); right_layout.addLayout(nav)
        scroll = QScrollArea(); scroll.setWidgetResizable(False); scroll.setAlignment(Qt.AlignCenter)
        scroll.setWidget(self.canvas); right_layout.addWidget(scroll,1)
        self.status = QLabel('Ready'); self.status.setWordWrap(True); right_layout.addWidget(self.status)
        self.canvas.setContextMenuPolicy(Qt.CustomContextMenu)
        self.canvas.customContextMenuRequested.connect(self.plot_menu)
        self.shortcut = QShortcut(QKeySequence('Ctrl+C'),self.canvas)
        self.shortcut.setContext(Qt.WidgetShortcut); self.shortcut.activated.connect(lambda: self.copy_plot(600))
        self.canvas.setFocusPolicy(Qt.ClickFocus)
        split.setStretchFactor(0, 0); split.setStretchFactor(1, 1)
        split.setSizes([460, 990])
        self.timer.stop()

    def build_controls(self):
        f = self.tab('Data')
        genes = sorted(map(str, self.adata.var_names))
        self.gene = self.combo(f, 'Gene', genes, 'Msx1' if 'Msx1' in genes else None)
        self.gene.setEditable(True); completer = QCompleter(genes, self.gene)
        completer.setCaseSensitivity(Qt.CaseInsensitive); completer.setFilterMode(Qt.MatchContains)
        self.gene.setCompleter(completer); self.gene.lineEdit().editingFinished.connect(self.schedule)
        self.batch = QPlainTextEdit(); self.batch.setPlaceholderText('Msx1, Prrx1, Sox9\nOr one gene per line'); self.batch.setMaximumHeight(95)
        f.addRow('Gene list', self.batch)
        b = QPushButton('Load gene list'); b.clicked.connect(self.load_batch); f.addRow(b)
        self.batch_genes = []
        self.measure_source = self.combo(f,'Measurement source',['Gene expression','Computed score / numeric metadata'])
        self.measure_numeric = self.combo(f,'Numeric measurement',[])
        self.layer = self.combo(f, 'Layer', ['X'] + list(self.adata.layers), 'Ms' if 'Ms' in self.adata.layers else 'X')
        self.kind = self.combo(f, 'Plot', ['Kinetics - Lineplot','Samples - Barplot','Timepoints - Barplot','Clusters - Ranked barplot','UMAP - Categories','FeaturePlot - Gene expression','Velocity - Streamlines','Velocity - Grid arrows','Velocity - Cell arrows','Velocity - Gene feature','Population - Stacked barplot','Population - Lineplot','Population - Area','Population - Heatmap','Metadata - Heatmap','Genes - Heatmap','UMAP - Continuous metadata','DE - Ranked genes','DE - Volcano','GO - Enrichment','Expression - Violin','Expression - Dotplot','Response - Scatter','Response - Ranked effects'])
        self.metric = self.combo(f, 'Metric', ['Average expression','Expression frequency (%)','Fold change - Expression','Fold change - Frequency'])
        self.threshold = self.number(f, 'Positive if expression >', -1e9, 1e9, 0, 5)
        times = self.categories(self.time_col)
        zero = next((t for t in times if t.lower().replace(' ','') in ('0','0.0','t0','0h','d0','day0')), None)
        self.baseline = self.combo(f, 'Baseline timepoint', times, zero)
        self.pseudo = self.number(f, 'Zero-baseline pseudocount', .000001, 100, .1, 6)
        self.sem = self.check(f, 'Show cell-level SEM')
        f.addRow(QLabel('Check the baseline samples for fold changes.'))
        data_form = f
        f = self.section(data_form, 'Text / axes')
        self.title = self.field(f,'Title','Automatic: gene name; use {gene} in custom titles')
        self.xlabel = self.field(f,'X label','Automatic')
        self.ylabel = self.field(f,'Y label','Automatic')
        self.font = self.combo(f,'Font',['DejaVu Sans','Arial','Calibri','Times New Roman','Verdana'],'Arial')
        self.title_size = self.slider(f,'Title size',6,40,18)
        self.label_size = self.slider(f,'Axis label size',6,35,14)
        self.tick_size = self.slider(f,'Tick size',6,30,12)
        self.rotation = self.slider(f,'X tick rotation',0,90,45)
        self.spine = self.slider(f,'Axis thickness',5,40,15,10)
        self.tick_length = self.slider(f,'Tick length',0,15,4)
        self.bold_title = self.check(f,'Bold title',True)
        self.bold_axes = self.check(f,'Bold axis labels')
        self.bold_ticks = self.check(f,'Bold tick labels')
        self.hide_title = self.check(f,'Hide title')
        self.hide_xlabel = self.check(f,'Hide X label')
        self.hide_ylabel = self.check(f,'Hide Y label')
        self.hide_xticks = self.check(f,'Hide X tick labels')
        self.hide_yticks = self.check(f,'Hide Y tick labels')
        self.full_border = self.check(f,'Show all four spines')
        self.ymin = self.field(f,'Value axis minimum','Automatic')
        self.ymax = self.field(f,'Value axis maximum','Automatic')
        self.ystep = self.field(f,'Value axis tick interval','Automatic')
        f = self.tab('Order / filters')
        self.stages = self.order_list(f,'Stage / condition: '+self.stage_col,self.stage_col)
        self.times = self.order_list(f,'Time / ordered condition: '+self.time_col,self.time_col)
        self.samples = self.order_list(f,'Sample / replicate: '+self.sample_col,self.sample_col)
        f = self.tab('Clusters')
        self.local_plot(f, 'Clusters')
        columns = [c for c in self.obs.columns if isinstance(c,str) and (0 < self.obs[c].nunique() <= 250 or isinstance(self.obs[c].dtype, pd.CategoricalDtype))]
        columns = [c for c in columns if c in self.adata.obs.columns]
        if not columns: columns = [self.stage_col, self.time_col, self.sample_col]
        self.cluster_col = self.combo(f,'Cluster column',columns,next((c for c in ('leiden','cell_type','celltype','louvain','cluster','clusters') if c in columns),columns[0]))
        self.orientation = self.combo(f,'Ranked bar orientation',['Vertical','Horizontal'])
        self.cluster_rank = self.combo(f,'Ranking',['Highest first','Lowest first'])
        self.cluster_legend = self.check(f,'Show cluster legend',False)
        self.cluster_list = self.order_list(f,'Clusters',self.cluster_col.currentText())
        self.cluster_col.currentTextChanged.connect(self.refresh_clusters)
        f.addRow(QLabel('Use Order / filters to select group, stage and sample. Selected cells are pooled within each cluster. Cluster colors use adata.uns when available.'))
        f = self.tab('Population dynamics')
        self.local_plot(f, 'Population')
        popcols = list(dict.fromkeys([self.time_col,self.stage_col,self.sample_col]+columns+['Gene positivity']))
        self.pop_x = self.combo(f,'X category',popcols,self.time_col if self.metadata_roles[1] is not None else self.sample_col if self.metadata_roles[2] is not None else self.stage_col)
        self.pop_color = self.combo(f,'Composition category',popcols,self.cluster_col.currentText() if self.cluster_col.currentText()!=self.pop_x.currentText() else next(c for c in popcols if c!=self.pop_x.currentText()))
        self.pop_norm = self.combo(f,'Normalization',['Within X (%)','Within category (%)','Cell counts','Fold change vs baseline','Percentage-point change'])
        self.pop_denominator = self.combo(f,'Within-X denominator',['All eligible categories','Displayed categories'])
        self.pop_positive = self.check(f,'Only gene-positive cells (Data threshold)')
        self.pop_filter = self.check(f,'Apply cluster filter when cluster is not an axis')
        self.pop_heat_scale = self.combo(f,'Heatmap scaling',['None','Z-score by row','Z-score by column','Min-max by row','Min-max by column'])
        self.pop_heat_rows = self.check(f,'Heatmap: cluster rows')
        self.pop_heat_cols = self.check(f,'Heatmap: cluster columns')
        self.pop_heat_linkage = self.combo(f,'Heatmap linkage',['average','complete','single','ward','weighted'])
        self.pop_heat_distance = self.combo(f,'Heatmap distance',['euclidean','cityblock','correlation','cosine'])
        self.pop_heat_optimal = self.check(f,'Heatmap: optimal leaf ordering',True)
        f.addRow(QLabel('Select a Population plot in Data. Use Order / filters to pool or subset stages, groups and samples. For stage-specific curves select one stage at a time. Gene positivity uses the selected layer and threshold.'))
        f = self.tab('UMAP / features')
        self.local_plot(f, 'UMAP|FeaturePlot')
        embeddings = [k for k in self.adata.obsm.keys() if getattr(self.adata.obsm[k], 'shape', (0,0))[1] >= 2]
        self.embedding = self.combo(f, 'Embedding', embeddings, 'bc_UMAP' if 'bc_UMAP' in embeddings else 'X_umap')
        self.numeric_color = self.combo(f,'Continuous metadata (UMAP / velocity)',[])
        self.embedding_color = self.combo(f, 'UMAP color by', columns, 'leiden' if 'leiden' in columns else columns[0])
        self.umap_size = self.slider(f, 'Cell size (points squared)', 1, 150, 12)
        self.feature_cmap = self.combo(f, 'Feature color map', ['viridis','magma','plasma','inferno','Reds','Blues','Greens','Purples','coolwarm','turbo'])
        self.feature_min = self.field(f, 'Color minimum', 'Auto or p1 (percentile)')
        self.feature_max = self.field(f, 'Color maximum', 'Auto or p99 (percentile)')
        self.feature_labels = self.combo(f, 'Colorbar labels', ['Min / Max','Numbers','Hidden'])
        self.embedding_legend = self.combo(f, 'Category labels', ['Outside legend','On embedding','Hidden'])
        self.embedding_cluster_labels = self.check(f, 'Show cluster labels on embedding', False)
        self.embedding_label_col = self.combo(f, 'Cluster label column', ['Use Clusters tab column'] + columns)
        self.embedding_label_size = self.slider(f, 'Cluster label font size', 6, 40, 12)
        self.embedding_label_outline = self.check(f, 'White outline on cluster labels', True)
        self.embedding_aspect = self.combo(f, 'Embedding aspect', ['Fill plot (stretch)','Equal units (preserve geometry)'])
        self.embedding_ticks = self.check(f, 'Show embedding ticks')
        self.embedding_context = self.check(f, 'Show excluded cells in gray', True)
        self.embedding_sort = self.check(f, 'Draw highest expression last', True)
        self.embedding_ymin = self.field(f, 'Embedding Y minimum', 'Automatic')
        self.embedding_ymax = self.field(f, 'Embedding Y maximum', 'Automatic')
        self.embedding_ystep = self.field(f, 'Embedding Y tick interval', 'Automatic')
        self.embedding_cluster_filter = self.check(f, 'Apply checked cluster filter', True)
        f.addRow(QLabel('Order / filters and checked clusters apply to both plots. FeaturePlot uses raw values from the selected layer, not the summary metric.'))
        f = self.tab('Velocity')
        self.local_plot(f, 'Velocity')
        self.velocity_key = self.combo(f, 'Velocity layer', ['velocity'] + [k[:-6] for k in self.adata.uns if k.endswith('_graph') and k != 'velocity_graph' and k[:-6] in self.adata.layers])
        self.velocity_background = self.combo(f, 'Background', ['Categories','Gene expression','Continuous metadata','Gray'])
        
        self.velocity_density = self.slider(f, 'Stream density / grid density', 5, 40, 20, 10)
        self.velocity_smooth = self.slider(f, 'Smoothing', 1, 20, 5, 10)
        self.velocity_mass = self.slider(f, 'Minimum mass', 0, 50, 10, 10)
        self.velocity_arrowsize = self.slider(f, 'Arrow size', 2, 40, 10, 10)
        self.velocity_linewidth = self.slider(f, 'Stream / arrow thickness', 2, 40, 10, 10)
        self.velocity_length = self.slider(f, 'Maximum streamline length', 5, 100, 40, 10)
        self.velocity_neighbors = self.slider(f, 'Grid neighbors', 3, 100, 30)
        self.velocity_color = self.field(f, 'Arrow color', 'Matplotlib color or hex', 'black')
        self.velocity_scale = self.slider(f, 'Arrow length multiplier', 1, 50, 10, 10)
        self.velocity_maxcells = self.slider(f, 'Maximum cell arrows', 100, 5000, 1000)
        refresh = QPushButton('Clear cached velocity projections')
        refresh.clicked.connect(self.clear_velocity_cache); f.addRow(refresh)
        f.addRow(QLabel('Velocity is projected on the full dataset using its saved graph; only selected cells contribute to the displayed field. This is not a new velocity fit.'))
        f = self.section(data_form, 'Size / style')
        self.width = self.slider(f,'Width (inches)',30,200,80,10)
        self.height = self.slider(f,'Height (inches)',25,160,60,10)
        self.preview_dpi = self.slider(f,'Preview DPI',80,180,110)
        self.linewidth = self.slider(f,'Line width',5,80,25,10)
        self.marker = self.slider(f,'Marker size',1,25,7)
        self.barwidth = self.slider(f,'Bar width',10,100,80,100)
        self.alpha = self.slider(f,'Opacity',10,100,100,100)
        self.points = self.check(f,'Show markers',True)
        self.values = self.check(f,'Show numerical values')
        self.border = self.check(f,'Bar outlines')
        self.grid = self.check(f,'Horizontal grid')
        self.dpi = self.combo(f,'Export DPI',[150,300,600,900,1200,2400],600)
        f = self.section(data_form, 'Colors / legend')
        self.palette = self.combo(f,'Palette',['tab10','tab20','Set1','Set2','Dark2','Paired','viridis','plasma','turbo'])
        reset = QPushButton('Apply palette to stages'); reset.clicked.connect(self.reset_colors); f.addRow(reset)
        self.gradient = self.check(f,'Time progression gradient',True)
        self.reverse = self.check(f,'Reverse gradient')
        self.strength = self.slider(f,'Gradient intensity',0,95,75,100)
        self.stage_colors = {}; self.color_buttons = {}
        stage_names = self.categories(self.stage_col); cmap = colormaps['tab10']
        for i, stage in enumerate(stage_names):
            self.stage_colors[stage] = self.cluster_colors(self.stage_col)[stage]
            b = QPushButton(); self.color_buttons[stage] = b
            self.paint_button(stage); b.clicked.connect(lambda _, s=stage: self.choose_color(s)); f.addRow(stage,b)
        self.legend_position = self.combo(f,'Legend',['Outside right','Outside left','Above','Below','Upper right','Upper left','Lower right','Lower left','Hidden'])
        self.legend_title = self.field(f,'Legend title',default='Developmental stage')
        self.legend_size = self.slider(f,'Legend size',6,30,11)
        self.legend_cols = self.slider(f,'Legend columns',1,10,1)
        self.legend_frame = self.check(f,'Legend border')
        self.category_color_col = self.combo(f,'Edit category colors',columns+['Gene positivity'],'leiden' if 'leiden' in columns else columns[0])
        self.category_color_name = self.combo(f,'Category',[])
        self.category_color_col.currentTextChanged.connect(self.refresh_color_names)
        self.refresh_color_names()
        b=QPushButton('Choose category color'); b.clicked.connect(self.edit_category_color); f.addRow(b)
        b=QPushButton('Reset category colors'); b.clicked.connect(self.reset_category_colors); f.addRow(b)
        f = self.tab('Scores / heatmap')
        self.local_plot(f, 'Metadata|Genes')
        self.score_name = self.field(f,'Score name',default='signature_score')
        self.score_genes = QPlainTextEdit(); self.score_genes.setPlaceholderText('Paste signature genes, separated by commas or newlines'); f.addRow('Signature genes',self.score_genes)
        self.score_method = self.combo(f,'Scanpy method',['score_genes','score_genes_cell_cycle'])
        self.g2m_genes = QPlainTextEdit(); self.g2m_genes.setPlaceholderText('G2M genes (first list is S genes for cell cycle)'); f.addRow('G2M genes',self.g2m_genes)
        self.score_ctrl = self.slider(f,'Control genes',1,200,50)
        self.score_bins = self.slider(f,'Expression bins',2,50,25)
        self.score_seed = self.number(f,'Random seed',0,100000,0,0)
        b=QPushButton('Compute Scanpy score using selected layer'); b.clicked.connect(self.compute_score); f.addRow(b)
        self.heat_group = self.combo(f,'Heatmap group',columns,'leiden' if 'leiden' in columns else columns[0])
        self.heat_genes = QPlainTextEdit(); self.heat_genes.setPlaceholderText('Paste genes here, or leave blank to use Data gene list'); self.heat_genes.setMaximumHeight(110); f.addRow('Gene heatmap genes',self.heat_genes)
        self.heat_genes.textChanged.connect(self.schedule)
        self.heat_metrics = QListWidget(); self.heat_metrics.setSelectionMode(QAbstractItemView.ExtendedSelection); f.addRow('Numeric metrics (Ctrl+click)',self.heat_metrics)
        self.heat_metrics.itemSelectionChanged.connect(self.schedule)
        self.heat_agg = self.combo(f,'Aggregation',['Mean','Median','Sum'])
        self.heat_scale = self.combo(f,'Scaling',['None','Z-score by row','Z-score by column','Min-max by row','Min-max by column'])
        self.heat_rows = self.check(f,'Cluster rows')
        self.heat_cols = self.check(f,'Cluster columns')
        self.heat_linkage = self.combo(f,'Clustering linkage',['average','complete','single','ward','weighted'])
        self.heat_distance = self.combo(f,'Clustering distance',['euclidean','cityblock','correlation','cosine'])
        self.heat_optimal = self.check(f,'Optimal leaf ordering',True)
        f.addRow(QLabel('Scaling follows displayed rows/columns. Clustering uses scaled values; missing entries are imputed only for distance calculation.'))
        self.sync_heat_controls()
        self.heat_cmap = self.combo(f,'Heatmap palette',['viridis','magma','coolwarm','RdBu_r','Blues'])
        self.refresh_numeric()
        self.measure_numeric.currentTextChanged.connect(self.numeric_color.setCurrentText)
        self.numeric_color.currentTextChanged.connect(self.measure_numeric.setCurrentText)
        self.measure_numeric.activated.connect(self.numeric_from_data)
        self.numeric_color.activated.connect(self.numeric_from_embedding)
        self.measure_source.activated.connect(self.source_changed)
        self.velocity_background.activated.connect(lambda *_: self.measure_source.setCurrentText('Computed score / numeric metadata' if self.velocity_background.currentText()=='Continuous metadata' else 'Gene expression') if self.velocity_background.currentText() in ('Continuous metadata','Gene expression') else None)
        self.gene.activated.connect(lambda *_: self.select_gene_source())
        b=QPushButton('Export computed cell scores'); b.clicked.connect(self.export_scores); f.addRow(b)
        f = self.tab('Violin / dotplot'); self.dist_tab_index = self.tabs.count()-1
        self.local_plot(f, 'Expression')
        self.dist_group = self.combo(f,'Group by',columns,'leiden' if 'leiden' in columns else columns[0])
        self.dist_genes = QPlainTextEdit(); self.dist_genes.setPlaceholderText('Genes separated by spaces, commas or newlines; blank uses Data gene list'); self.dist_genes.setMaximumHeight(110); f.addRow('Genes / numeric metrics',self.dist_genes)
        self.dist_genes.textChanged.connect(self.schedule)
        self.dist_source = self.combo(f,'Values',['Gene expression','Numeric metadata / scores'])
        self.dist_cmap = self.combo(f,'Dot color map',['Reds','Blues','viridis','magma','coolwarm','RdBu_r','Greens','Purples'])
        self.dist_scale = self.combo(f,'Dot color scaling',['None','Min-max per gene / metric','Z-score per gene / metric'])
        self.dist_positive_mean = self.check(f,'Dot color: mean among positive cells only')
        self.dist_dot_max = self.slider(f,'Maximum dot area (points squared)',20,1000,250)
        self.dist_transpose = self.check(f,'Transpose dotplot')
        self.dist_violin_width = self.slider(f,'Violin width',10,95,80,100)
        self.dist_median = self.check(f,'Show violin median',True)
        self.dist_points = self.check(f,'Overlay individual cells')
        self.dist_cluster_filter = self.check(f,'Apply checked cluster filter',True)
        f.addRow(QLabel('Uses Data layer and positivity threshold. Dot area = percentage above threshold; color = mean expression. Violins show the full distribution including zeros.'))
        self.build_de_tab(columns)
        self.build_response_tab()
        if self.metadata_roles[0] is None or self.metadata_roles[1] is None:
            self.tabs.widget(self.tabs.count()-1).setEnabled(False)
            self.response_info.setText('Assign stage and timepoint metadata to use differential response.')
        if self.metadata_roles[1] is None:
            self.kind.setCurrentText('UMAP - Categories' if embeddings else 'Clusters - Ranked barplot')
        if self.metadata_roles[0] is not None:
            self.legend_title.setText(self.stage_col)
        else:
            self.legend_title.setText('Pooled cells')
        self.build_metadata_tab()

    def build_metadata_tab(self):
        f = self.tab('Metadata / identities')
        note = QLabel('Create categorical observation columns for all cells, independent of plot filters. Original columns are preserved. Use new columns in plots or remap them as experimental roles.')
        note.setWordWrap(True); f.addRow(note)
        self.meta_sources = QListWidget()
        self.meta_sources.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.meta_sources.setMinimumHeight(120)
        f.addRow('Combine columns (Ctrl+click)', self.meta_sources)
        self.meta_name = QLineEdit('combined_category'); f.addRow('New column', self.meta_name)
        self.meta_separator = QLineEdit(' | '); f.addRow('Separator', self.meta_separator)
        b = QPushButton('Create combined category'); b.clicked.connect(self.create_combined_category); f.addRow(b)
        f.addRow(QLabel('Assign identities: edit labels in the right column. Give multiple source categories the same label to merge them.'))
        self.identity_source = QComboBox(); f.addRow('Source category', self.identity_source)
        self.identity_name = QLineEdit('cell_identity'); f.addRow('New identity column', self.identity_name)
        self.identity_table = QTableWidget(0, 3)
        self.identity_table.setHorizontalHeaderLabels(['Source category', 'Cells', 'Assigned identity'])
        self.identity_table.horizontalHeader().setStretchLastSection(True)
        self.identity_table.setMinimumHeight(230); f.addRow(self.identity_table)
        self.identity_source.currentTextChanged.connect(self.refresh_identity_table)
        b = QPushButton('Apply identity mapping'); b.clicked.connect(self.create_identity_category); f.addRow(b)
        self.meta_message = QLabel(''); self.meta_message.setWordWrap(True); f.addRow(self.meta_message)
        b = QPushButton('Export modified AnnData (.h5ad)…'); b.clicked.connect(self.export_h5ad); f.addRow(b)
        self.refresh_metadata_sources()

    def refresh_metadata_sources(self):
        columns = [c for c in self.adata.obs.columns if isinstance(c, str) and self.adata.obs[c].notna().any()]
        selected = {i.text() for i in self.meta_sources.selectedItems()}
        self.meta_sources.clear(); self.meta_sources.addItems(columns)
        for i in range(self.meta_sources.count()):
            item = self.meta_sources.item(i); item.setSelected(item.text() in selected)
        old = self.identity_source.currentText()
        self.identity_source.blockSignals(True)
        self.identity_source.clear(); self.identity_source.addItems(columns)
        if old in columns: self.identity_source.setCurrentText(old)
        self.identity_source.blockSignals(False)
        self.refresh_identity_table()

    def refresh_identity_table(self, *args):
        col = self.identity_source.currentText()
        self.identity_table.setRowCount(0)
        if col not in self.adata.obs: return
        series = self.adata.obs[col].dropna().astype(str)
        counts = series.value_counts()
        names = self.categories(col)
        self.identity_table.setRowCount(len(names))
        for row, name in enumerate(names):
            for j, text in enumerate((name, str(counts[name]), name)):
                item = QTableWidgetItem(text)
                if j != 2: item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                self.identity_table.setItem(row, j, item)

    def add_metadata_category(self, name, values):
        name = name.strip()
        if not name or '/' in name or name == '_index':
            raise ValueError('Enter a nonempty H5AD-compatible column name (no / or _index).')
        if name in self.obs.columns or name in self.score_values or name == 'Gene positivity' or name == self.adata.obs.index.name:
            raise ValueError('Choose a new column name; existing metadata will not be overwritten.')
        values = pd.Categorical(values)
        if not len(values.categories): raise ValueError('No nonmissing categories were created.')
        self.adata.obs[name] = values
        self.obs[name] = values
        for box in (self.cluster_col, self.pop_x, self.pop_color, self.embedding_color,
                    self.category_color_col, self.heat_group, self.dist_group, self.de_group, self.embedding_label_col):
            if box.findText(name) < 0: box.addItem(name)
        self.refresh_metadata_sources()
        message = f'Created {name}: {len(values.categories):,} categories, {int(pd.notna(values).sum()):,} assigned cells. Export H5AD to save.'
        self.meta_message.setText(message); self.status.setText(message)

    def create_combined_category(self):
        try:
            cols = [i.text() for i in self.meta_sources.selectedItems()]
            if len(cols) < 2: raise ValueError('Select at least two metadata columns.')
            sep = self.meta_separator.text()
            if not sep: raise ValueError('Enter a separator.')
            frame = self.adata.obs[cols]
            valid = frame.notna().all(axis=1).to_numpy()
            parts = frame.iloc[np.flatnonzero(valid)].astype(str)
            unique = parts.drop_duplicates()
            labels = unique.agg(sep.join, axis=1) if len(unique) else pd.Series(dtype=str)
            if labels.duplicated().any(): raise ValueError('Combined labels collide. Choose a different separator.')
            values = np.full(len(frame), None, dtype=object)
            if valid.any(): values[valid] = parts.agg(sep.join, axis=1).to_numpy()
            self.add_metadata_category(self.meta_name.text(), values)
        except Exception as exc:
            QMessageBox.warning(self, 'Cannot combine metadata', str(exc))

    def create_identity_category(self):
        try:
            col = self.identity_source.currentText()
            if col not in self.adata.obs: raise ValueError('Select a source category.')
            mapping = {}
            for row in range(self.identity_table.rowCount()):
                label = self.identity_table.item(row, 2).text().strip()
                if not label: raise ValueError('Identity labels cannot be blank; use Unassigned if desired.')
                mapping[self.identity_table.item(row, 0).text()] = label
            source = self.adata.obs[col]
            values = source.astype(str).map(mapping).where(source.notna())
            self.add_metadata_category(self.identity_name.text(), values)
        except Exception as exc:
            QMessageBox.warning(self, 'Cannot assign identities', str(exc))

    def export_h5ad(self):
        if self.adata is None: return
        import os
        import tempfile
        default = (self.source_path.with_name(self.source_path.stem + '_modified.h5ad')
                   if self.source_path else Path.home() / 'modified.h5ad')
        filename, _ = QFileDialog.getSaveFileName(self, 'Export modified AnnData', str(default), 'AnnData (*.h5ad)')
        if not filename: return
        target = Path(filename)
        if target.suffix.lower() != '.h5ad': target = Path(str(target) + '.h5ad')
        if self.source_path and target.resolve() == self.source_path.resolve():
            QMessageBox.warning(self, 'Export', 'Choose a different filename to preserve the source dataset.'); return
        if target.exists() and QMessageBox.question(self, 'Replace file?', f'Replace {target}?', QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes: return
        temporary = None
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            with tempfile.NamedTemporaryFile(dir=target.parent, suffix='.h5ad', delete=False) as handle:
                temporary = Path(handle.name)
            self.adata.write_h5ad(temporary)
            os.replace(temporary, target)
            self.meta_message.setText(f'Exported {target}'); self.status.setText(f'Exported {target}')
        except Exception as exc:
            traceback.print_exc(); QMessageBox.critical(self, 'H5AD export failed', str(exc))
        finally:
            if temporary is not None and temporary.exists(): temporary.unlink()
            QApplication.restoreOverrideCursor()

    def build_response_tab(self):
        f=self.tab('Differential response')
        self.local_plot(f,'Response')
        note=QLabel('Exploratory effect sizes only: no biological-replicate p-values. Choose four non-overlapping conditions. For time response use T0 as each reference; for injury response use time-matched non-amputated controls.'); note.setWordWrap(True); f.addRow(note)
        obs=self.obs
        self.response_arms=[]
        self.response_choices=[None]
        triples=obs[[self.stage_col,self.time_col,self.sample_col]].dropna().astype(str).drop_duplicates()
        for (stage,time), part in triples.groupby([self.stage_col,self.time_col],sort=False):
            self.response_choices.append((stage,time,None))
            for sample in part[self.sample_col]: self.response_choices.append((stage,time,sample))
        labels=['Choose condition…']+[f'{s} | {t} | {"all samples" if p is None else p}' for s,t,p in self.response_choices[1:]]
        for label in ('R: reference','R: post / amputated','NR: reference','NR: post / amputated'):
            self.response_arms.append(self.combo(f,label,labels))
        layers=['X']+list(self.adata.layers)
        self.response_layer=self.combo(f,'Input layer',layers,'spliced_norm_log1p' if 'spliced_norm_log1p' in layers else 'X')
        self.response_input=self.combo(f,'Input interpretation',['Natural log1p normalized expression','Linear normalized expression','Raw counts (pooled CPM)'])
        self.response_pseudo=self.number(f,'Pseudocount (linear units; all arms)',.000001,10000,.1,6)
        self.response_min_cells=self.number(f,'Minimum cells per arm',1,100000,20,0)
        self.response_min_expr=self.number(f,'Minimum mean in at least one arm',0,1e9,0,6)
        self.response_cluster=self.check(f,'Restrict to checked clusters',False)
        n=QLabel('Arm selectors determine stage, group and sample; global stage/time/sample filters are intentionally ignored. Optional cluster filter uses Clusters tab. CPM uses only genes present in this object.'); n.setWordWrap(True); f.addRow(n)
        b=QPushButton('Calculate four-condition response'); b.clicked.connect(self.run_response); f.addRow(b)
        self.response_info=QLabel('No response calculated'); self.response_info.setWordWrap(True); f.addRow(self.response_info)
        self.response_direction=self.combo(f,'Rank direction',['Both','R preferential','NR preferential'])
        self.response_cut=self.number(f,'Minimum absolute interaction log2FC',0,100,.5,3)
        self.response_top=self.slider(f,'Top genes',1,500,30)
        self.response_table=QTableWidget(0,4); self.response_table.setHorizontalHeaderLabels(['Gene','R log2FC','NR log2FC','Difference']); self.response_table.setSelectionBehavior(QAbstractItemView.SelectRows); self.response_table.setSelectionMode(QAbstractItemView.ExtendedSelection); self.response_table.setEditTriggers(QAbstractItemView.NoEditTriggers); self.response_table.setMinimumHeight(200); f.addRow(self.response_table)
        for w in (self.response_direction,self.response_cut,self.response_top):
            (w.currentIndexChanged if isinstance(w,QComboBox) else w.valueChanged).connect(self.refresh_response_table)
        for label,cb in [('Export all response effects',lambda: self.export_de_go(self.response_results,'descriptive_response.csv')),('Send to score',lambda: self.transfer_response('score')),('Send to gene heatmap',lambda: self.transfer_response('heat')),('Send to dotplot',lambda: self.transfer_response('dot')),('Send to GO query',lambda: self.transfer_response('go'))]:
            b=QPushButton(label); b.clicked.connect(cb); f.addRow(b)

    def run_response(self):
        self.timer.stop()
        try:
            if self.metadata_roles[0] is None or self.metadata_roles[1] is None: raise ValueError('Assign stage and timepoint metadata first.')
            obs=self.obs; arms=[self.response_choices[w.currentIndex()] for w in self.response_arms]
            if any(a is None for a in arms): raise ValueError('Choose all four conditions explicitly.')
            masks=[]
            for stage,time,sample in arms:
                m=(obs[self.stage_col].astype(str).eq(stage)&obs[self.time_col].astype(str).eq(time)&obs[self.sample_col].notna()).to_numpy()
                if sample is not None: m &= obs[self.sample_col].astype(str).eq(sample).to_numpy()
                if self.response_cluster.isChecked(): m &= obs[self.cluster_col.currentText()].astype(str).isin(self.order(self.cluster_list)).to_numpy()
                if m.sum()<self.response_min_cells.value(): raise ValueError(f'{stage}, {time}, {sample}: only {m.sum()} cells.')
                if any(np.any(m & other) for other in masks): raise ValueError('Conditions overlap; select distinct cells for each arm.')
                masks.append(m)
            if arms[0][0]!=arms[1][0] or arms[2][0]!=arms[3][0] or arms[0][0]==arms[2][0]: raise ValueError('Each reference/post pair must share its stage, and R and NR must be different stages.')
            layer=self.response_layer.currentText(); matrix=self.adata.X if layer=='X' else self.adata.layers[layer]
            mode=self.response_input.currentText(); means=[response_mean(matrix[m],mode) for m in masks]
            r=response_effects(self.adata.var_names,means,self.response_pseudo.value(),self.response_min_expr.value())
            for key,arm,m in zip(('R_ref','R_post','NR_ref','NR_post'),arms,masks):
                r[key+'_condition']=str(arm); r[key+'_cells']=int(m.sum()); r[key+'_sample_labels']=int(obs.loc[m,self.sample_col].nunique())
            r['layer']=layer; r['input_interpretation']=mode; r['pseudocount']=self.response_pseudo.value(); r['minimum_mean']=self.response_min_expr.value(); r['cluster_filter']=str(self.order(self.cluster_list)) if self.response_cluster.isChecked() else 'None'; r['cluster_column']=self.cluster_col.currentText(); r['inference']='descriptive only; no replicate-level test'
            self.response_results=r; self.response_info.setText('Calculated: '+ ' / '.join(str(int(m.sum())) for m in masks)+' cells per arm. Effects are snapshots; rerun after changing conditions or input. No p-values.'); self.refresh_response_table(); self.kind.setCurrentText('Response - Scatter'); self.plot_data()
        except Exception as e: traceback.print_exc(); QMessageBox.warning(self,'Response error',str(e))

    def top_response(self):
        if self.response_results is None: return pd.DataFrame()
        r=self.response_results; r=r[r.eligible & (r.interaction.abs()>=self.response_cut.value())].copy()
        if self.response_direction.currentText()=='R preferential': r=r[r.interaction>0]
        elif self.response_direction.currentText()=='NR preferential': r=r[r.interaction<0]
        return r.sort_values('interaction',key=lambda x:x.abs(),ascending=False).head(self.response_top.value())

    def refresh_response_table(self,*args):
        if not hasattr(self,'response_table'): return
        r=self.top_response(); self.response_table.setRowCount(len(r))
        for i,(_,row) in enumerate(r.iterrows()):
            for j,k in enumerate(('gene','R_log2FC','NR_log2FC','interaction')):
                self.response_table.setItem(i,j,QTableWidgetItem(str(row[k]) if j==0 else f'{row[k]:.4g}'))
        self.response_table.clearSelection()

    def transfer_response(self,where):
        rows=sorted({i.row() for i in self.response_table.selectedIndexes()}) or list(range(self.response_table.rowCount()))
        genes=[self.response_table.item(i,0).text() for i in rows]
        if not genes: QMessageBox.warning(self,'Response','No ranked genes selected.'); return
        text='\n'.join(genes)
        if where=='go':
            self.go_genes.setPlainText(text); self.response_go_background=list(self.response_results.loc[self.response_results.eligible,'gene']); self.tabs.setCurrentIndex(8); return
        self.layer.setCurrentText(self.response_results.layer.iloc[0]); self.select_gene_source()
        if where=='score': self.score_genes.setPlainText(text); self.score_method.setCurrentText('score_genes'); self.score_name.setText('response_signature'); self.tabs.setCurrentIndex(6)
        elif where=='heat': self.heat_genes.setPlainText(text); self.metric.setCurrentText('Average expression'); self.kind.setCurrentText('Genes - Heatmap'); self.tabs.setCurrentIndex(6)
        else: self.dist_genes.setPlainText(text); self.dist_source.setCurrentText('Gene expression'); self.kind.setCurrentText('Expression - Dotplot'); self.tabs.setCurrentIndex(self.dist_tab_index)
        self.schedule()

    def plot_response(self):
        if self.response_results is None: raise ValueError('Calculate differential response first.')
        r=self.response_results; top=self.top_response(); kind=self.kind.currentText()
        self.figure.clear(); dpi=self.preview_dpi.value(); self.figure.set_dpi(dpi); w,h=self.width.value()/10,self.height.value()/10
        self.canvas.setFixedSize(round(w*dpi),round(h*dpi)); self.figure.set_size_inches(w,h,forward=False); ax=self.figure.add_subplot(111)
        if kind=='Response - Scatter':
            q=r[r.eligible]; ax.scatter(q.NR_log2FC,q.R_log2FC,c='#bcbcbc',s=10,alpha=.6)
            ax.scatter(top.NR_log2FC,top.R_log2FC,c=np.where(top.interaction>0,'#b54a4a','#2878b5'),s=self.marker.value()**2)
            if len(q):
                lo=min(q.NR_log2FC.min(),q.R_log2FC.min(),0); hi=max(q.NR_log2FC.max(),q.R_log2FC.max(),0); ax.plot([lo,hi],[lo,hi],'--',color='gray')
            ax.axhline(0,color='gray',lw=.6); ax.axvline(0,color='gray',lw=.6)
            for _,a in top.head(12).iterrows(): ax.annotate(a.gene,(a.NR_log2FC,a.R_log2FC),fontsize=8)
            xlabel='NR response log2FC'; ylabel='R response log2FC'
        else:
            ax.barh(np.arange(len(top)),top.interaction,color=np.where(top.interaction>0,'#b54a4a','#2878b5')); ax.set_yticks(np.arange(len(top)),top.gene); ax.invert_yaxis(); ax.axvline(0,color='gray',lw=.8); xlabel='R − NR response (log2FC)'; ylabel='Gene'
        ax.set_title('' if self.hide_title.isChecked() else self.title.text() or 'Differential response (descriptive)',fontsize=self.title_size.value()); ax.set_xlabel('' if self.hide_xlabel.isChecked() else self.xlabel.text() or xlabel,fontsize=self.label_size.value()); ax.set_ylabel('' if self.hide_ylabel.isChecked() else self.ylabel.text() or ylabel,fontsize=self.label_size.value()); ax.tick_params(labelsize=self.tick_size.value()); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        self.results=r.copy() if kind=='Response - Scatter' else top.copy(); self.canvas.draw_idle(); self.status.setText('Descriptive response effects only | no biological-replicate p-values | rerun to change input conditions')

    def build_de_tab(self, columns):
        f = self.tab('DE / GO')
        self.local_plot(f, 'DE|GO')
        self.de_group = self.combo(f,'Compare categories',columns,'leiden' if 'leiden' in columns else columns[0])
        self.de_target = self.combo(f,'Target',[])
        self.de_reference = self.combo(f,'Reference',[])
        self.de_group.currentTextChanged.connect(self.refresh_de_groups)
        self.refresh_de_groups()
        self.de_layer = self.combo(f,'DE input (log-normalized)',['X']+list(self.adata.layers),'spliced_norm_log1p' if 'spliced_norm_log1p' in self.adata.layers else 'X')
        self.de_method = self.combo(f,'Scanpy test',['wilcoxon','t-test','t-test_overestim_var'])
        self.de_cluster_filter = self.check(f,'Apply checked cluster filter',False)
        f.addRow(QLabel('DE uses checked stages, timepoints and samples. Rest means all other eligible cells. Use log-normalized expression, not smoothed velocity layers. Cell-level tests are exploratory.'))
        b=QPushButton('Run differential expression'); b.clicked.connect(self.run_de); f.addRow(b)
        self.de_info=QLabel('No DE run yet'); self.de_info.setWordWrap(True); f.addRow(self.de_info)
        self.de_top=self.slider(f,'Top genes',1,500,30)
        self.de_p=self.number(f,'Maximum adjusted p',0,1,.05,6)
        self.de_fc=self.number(f,'Minimum absolute log2 FC',0,20,.25,3)
        self.de_direction=self.combo(f,'Direction',['Up','Down','Both'])
        self.de_sort=self.combo(f,'Rank by',['Test score','Absolute log2 FC','Adjusted p-value'])
        self.de_top.valueChanged.connect(self.refresh_de_table)
        for w in (self.de_p,self.de_fc): w.valueChanged.connect(self.refresh_de_table)
        for w in (self.de_direction,self.de_sort): w.currentTextChanged.connect(self.refresh_de_table)
        self.de_table=QTableWidget(0,4); self.de_table.setHorizontalHeaderLabels(['Gene','Score','log2 FC','Adjusted p']); self.de_table.setSelectionBehavior(QAbstractItemView.SelectRows); self.de_table.setSelectionMode(QAbstractItemView.ExtendedSelection); self.de_table.setEditTriggers(QAbstractItemView.NoEditTriggers); self.de_table.setMinimumHeight(210); f.addRow(self.de_table)
        f.addRow(QLabel('Select rows to use only those genes; no selection uses all displayed top genes.'))
        for label,cb in [('Send to signature score',lambda: self.transfer_de('score')),('Send to gene heatmap',lambda: self.transfer_de('heat')),('Send to dotplot',lambda: self.transfer_de('dot')),('Send to violin',lambda: self.transfer_de('violin')),('Send to batch FeaturePlots',lambda: self.transfer_de('batch')),('Export full DE table',lambda: self.export_de_go(self.de_results,'DE_results.csv'))]:
            b=QPushButton(label); b.clicked.connect(cb); f.addRow(b)
        self.go_genes=QPlainTextEdit(); self.go_genes.setPlaceholderText('Optional manual gene list; otherwise use selected DE genes'); self.go_genes.setMaximumHeight(100); f.addRow('GO query genes',self.go_genes)
        self.go_genes.textChanged.connect(lambda: setattr(self,'response_go_background',None))
        b=QPushButton('Copy selected DE genes to GO list'); b.clicked.connect(lambda: self.transfer_de('go')); f.addRow(b)
        self.go_species=self.combo(f,'Organism',['mmusculus','hsapiens','rnorvegicus','drerio'])
        self.go_source=self.combo(f,'GO ontology',['GO:BP','GO:MF','GO:CC','All GO'])
        self.go_p=self.number(f,'GO adjusted p cutoff',.000001,1,.05,6)
        self.go_top=self.slider(f,'GO terms to plot',1,50,12)
        self.go_color=self.combo(f,'GO plot color',['#2878b5','#b54a4a','#40865a','#8055a5'])
        f.addRow(QLabel('GO sends gene identifiers and the tested gene background to the public g:Profiler service. Internet required. No expression matrix is transmitted.'))
        b=QPushButton('Run GO enrichment and plot'); b.clicked.connect(self.run_go); f.addRow(b)
        b=QPushButton('Export GO results'); b.clicked.connect(lambda: self.export_de_go(self.go_results,'GO_results.csv')); f.addRow(b)

    def refresh_de_groups(self,*args):
        names=self.categories(self.de_group.currentText())
        self.de_target.clear(); self.de_target.addItems(names)
        self.de_reference.clear(); self.de_reference.addItem('rest'); self.de_reference.addItems([n for n in names if n!='rest'])

    def run_de(self):
        self.timer.stop()
        try:
            import scanpy as sc
            from anndata import AnnData
            obs=self.obs; col=self.de_group.currentText(); target=self.de_target.currentText(); ref=self.de_reference.currentText()
            if target==ref or target=='rest': raise ValueError('Choose a target different from the reference; rest is reserved.')
            mask=(obs[self.stage_col].astype(str).isin(self.order(self.stages)) & obs[self.time_col].astype(str).isin(self.order(self.times)) & obs[self.sample_col].astype(str).isin(self.order(self.samples)) & obs[col].notna()).to_numpy()
            if self.de_cluster_filter.isChecked(): mask &= obs[self.cluster_col.currentText()].astype(str).isin(self.order(self.cluster_list)).to_numpy()
            labels=obs[col].astype(str).to_numpy(); mask &= (labels!='rest')
            if ref!='rest': mask &= np.isin(labels,[target,ref])
            counts=pd.Series(labels[mask]).value_counts()
            if counts.get(target,0)<2 or mask.sum()-counts.get(target,0)<2: raise ValueError('Need at least two cells in target and reference.')
            # Pool other eligible categories into a single reference for a true binary comparison.
            binary=np.where(labels[mask]==target,'target','reference')
            layer=self.de_layer.currentText(); matrix=self.adata.X if layer=='X' else self.adata.layers[layer]
            mat=matrix[mask].copy(); vals=mat.data if issparse(mat) else np.asarray(mat)
            if not np.isfinite(vals).all() or np.any(vals<0): raise ValueError('DE expects finite nonnegative log-normalized expression.')
            work=AnnData(X=mat,obs=pd.DataFrame({'contrast':pd.Categorical(binary)},index=obs.index[mask]),var=pd.DataFrame(index=self.adata.var_names.copy()))
            method=self.de_method.currentText()
            kwargs={'tie_correct':True} if method=='wilcoxon' else {}
            sc.tl.rank_genes_groups(work,'contrast',groups=['target'],reference='reference',method=method,use_raw=False,n_genes=work.n_vars,**kwargs)
            r=sc.get.rank_genes_groups_df(work,group='target')
            for k,v in [('target',target),('reference',ref),('groupby',col),('layer',layer),('method',method),('n_target',int((binary=='target').sum())),('n_reference',int((binary=='reference').sum()))]: r[k]=v
            self.de_results=r; self.de_background=list(map(str,work.var_names)); self.de_info.setText(f'{col}: {target} vs {ref} | {layer} | {method} | {len(r)} genes | {sum(binary=="target")} vs {sum(binary=="reference")} cells')
            self.refresh_de_table(); self.kind.setCurrentText('DE - Ranked genes'); self.plot_data()
        except Exception as e: traceback.print_exc(); QMessageBox.warning(self,'DE error',str(e))

    def top_de(self):
        if self.de_results is None: return pd.DataFrame()
        r=self.de_results.copy(); score=pd.to_numeric(r.scores,errors='coerce'); r=r[np.isfinite(score)].copy()
        if 'pvals_adj' in r: r=r[r.pvals_adj<=self.de_p.value()]
        v=r['logfoldchanges'] if 'logfoldchanges' in r else r.scores
        if 'logfoldchanges' in r: r=r[np.isfinite(v)&(v.abs()>=self.de_fc.value())]; v=r.logfoldchanges
        direction=self.de_direction.currentText()
        if direction=='Up': r=r[v>0]
        elif direction=='Down': r=r[v<0]
        sort=self.de_sort.currentText()
        if sort=='Adjusted p-value' and 'pvals_adj' in r: r=r.sort_values('pvals_adj')
        elif sort=='Absolute log2 FC' and 'logfoldchanges' in r: r=r.sort_values('logfoldchanges',key=lambda x:x.abs(),ascending=False)
        else: r=r.sort_values('scores',key=lambda x:x.abs() if direction=='Both' else x,ascending=direction=='Down')
        return r.head(self.de_top.value())

    def refresh_de_table(self,*args):
        if not hasattr(self,'de_table'): return
        r=self.top_de(); self.de_table.setRowCount(len(r))
        for i,(_,row) in enumerate(r.iterrows()):
            for j,k in enumerate(['names','scores','logfoldchanges','pvals_adj']):
                v=row.get(k,np.nan); self.de_table.setItem(i,j,QTableWidgetItem(str(v) if j==0 else f'{v:.4g}'))
        self.de_table.clearSelection()

    def selected_de_genes(self):
        rows=sorted({i.row() for i in self.de_table.selectedIndexes()}) or list(range(self.de_table.rowCount()))
        return [self.de_table.item(i,0).text() for i in rows]

    def transfer_de(self,where):
        genes=self.selected_de_genes()
        if not genes: QMessageBox.warning(self,'Genes','No genes pass the selection.'); return
        text='\n'.join(genes)
        if where=='go': self.response_go_background=None; self.go_genes.setPlainText(text); return
        self.layer.setCurrentText(str(self.de_results.layer.iloc[0]))
        if where=='score': self.score_genes.setPlainText(text); self.score_method.setCurrentText('score_genes'); self.score_name.setText('DE_signature'); self.tabs.setCurrentIndex(6)
        elif where in ('dot','violin'):
            self.dist_genes.setPlainText(text); self.dist_source.setCurrentText('Gene expression'); self.dist_group.setCurrentText(str(self.de_results['groupby'].iloc[0])); self.kind.setCurrentText('Expression - Dotplot' if where=='dot' else 'Expression - Violin'); self.tabs.setCurrentIndex(self.dist_tab_index); self.nav_buttons.button(self.dist_tab_index).setChecked(True)
        elif where=='heat':
            self.heat_genes.setPlainText(text); self.heat_group.setCurrentText(str(self.de_results['groupby'].iloc[0])); self.metric.setCurrentText('Average expression'); self.kind.setCurrentText('Genes - Heatmap'); self.tabs.setCurrentIndex(6)
        else:
            self.batch.setPlainText(text); self.select_gene_source(); self.kind.setCurrentText('FeaturePlot - Gene expression'); self.load_batch(); self.tabs.setCurrentIndex(0)
        self.schedule()

    def run_go(self):
        self.timer.stop()
        try:
            import requests
            genes=list(dict.fromkeys(g for g in re.split(r'[\s,;]+',self.go_genes.toPlainText().strip()) if g)) or self.selected_de_genes()
            background=self.response_go_background or getattr(self,'de_background',list(map(str,self.adata.var_names)))
            if not genes: raise ValueError('Select DE genes or enter a GO gene list.')
            outside=set(genes)-set(background)
            if outside: raise ValueError('GO query genes outside tested background: '+', '.join(sorted(outside)))
            source=self.go_source.currentText(); sources=['GO:BP','GO:MF','GO:CC'] if source=='All GO' else [source]
            payload=dict(organism=self.go_species.currentText(),query=genes,background=background,domain_scope='custom',sources=sources,user_threshold=self.go_p.value(),significance_threshold_method='g_SCS',no_evidences=True)
            response=requests.post('https://biit.cs.ut.ee/gprofiler/api/gost/profile/',json=payload,timeout=90); response.raise_for_status()
            result=response.json(); self.go_results=pd.DataFrame(result['result']); self.go_query=genes
            if not self.go_results.empty:
                self.go_results['organism']=payload['organism']; self.go_results['query_genes']=';'.join(genes); self.go_results['background_size']=len(background)
            self.kind.setCurrentText('GO - Enrichment'); self.plot_data()
        except Exception as e: traceback.print_exc(); QMessageBox.warning(self,'GO error',str(e))

    def export_de_go(self,table,default):
        if table is None: QMessageBox.warning(self,'Export','Run the analysis first.'); return
        path,_=QFileDialog.getSaveFileName(self,'Export results',default,'CSV (*.csv)')
        if path: table.to_csv(path if path.endswith('.csv') else path+'.csv',index=False)

    def plot_de_go(self):
        kind=self.kind.currentText(); self.figure.clear(); dpi=self.preview_dpi.value(); self.figure.set_dpi(dpi)
        w,h=self.width.value()/10,self.height.value()/10; self.canvas.setFixedSize(round(w*dpi),round(h*dpi)); self.figure.set_size_inches(w,h,forward=False)
        ax=self.figure.add_subplot(111)
        if kind.startswith('GO'):
            if self.go_results is None: raise ValueError('Run GO enrichment first.')
            r=self.go_results.copy(); title='GO enrichment'; xlabel='−log10(adjusted p)'; ylabel='GO term'
            if r.empty: ax.text(.5,.5,'No enriched terms at the selected cutoff',ha='center',va='center',transform=ax.transAxes); ax.set_axis_off()
            else:
                r=r.sort_values('p_value').head(self.go_top.value()); import textwrap
                y=np.arange(len(r)); ax.barh(y,-np.log10(r.p_value.clip(lower=1e-300)),color=self.go_color.currentText()); ax.set_yticks(y,[textwrap.fill(str(n),40) for n in r.name]); ax.invert_yaxis()
        else:
            if self.de_results is None: raise ValueError('Run differential expression first.')
            title=f"{self.de_results.target.iloc[0]} vs {self.de_results.reference.iloc[0]}"; ylabel='Gene'
            if kind=='DE - Volcano':
                r=self.de_results.copy()
                if 'pvals_adj' not in r or 'logfoldchanges' not in r: raise ValueError('Volcano requires a test with p-values and fold changes, not logistic regression.')
                r=r[np.isfinite(r.logfoldchanges)&np.isfinite(r.pvals_adj)].copy(); x=r.logfoldchanges; y=-np.log10(r.pvals_adj.clip(lower=1e-300)); sig=(r.pvals_adj<=self.de_p.value())&(x.abs()>=self.de_fc.value()); colors=np.where(sig,np.where(x>0,'#b54a4a','#2878b5'),'#bbbbbb'); ax.scatter(x,y,c=colors,s=self.marker.value()**2,alpha=self.alpha.value()/100); xlabel='log2 fold change'; ylabel='−log10(adjusted p)'
                for _,row in self.top_de().head(15).iterrows(): ax.annotate(row['names'],(row.logfoldchanges,-np.log10(max(row.pvals_adj,1e-300))),fontsize=max(6,self.tick_size.value()-2))
            else:
                r=self.top_de(); key='logfoldchanges' if 'logfoldchanges' in r else 'scores'; xlabel='log2 fold change' if key=='logfoldchanges' else 'Scanpy score'; y=np.arange(len(r)); ax.barh(y,r[key] if len(r) else [],color=np.where(r[key]>0,'#b54a4a','#2878b5') if len(r) else []); ax.set_yticks(y,r.names if len(r) else []); ax.invert_yaxis()
                if r.empty: ax.text(.5,.5,'No genes pass filters',ha='center',transform=ax.transAxes)
        ax.set_title('' if self.hide_title.isChecked() else self.title.text() or title,fontsize=self.title_size.value(),fontweight='bold' if self.bold_title.isChecked() else 'normal'); ax.set_xlabel('' if self.hide_xlabel.isChecked() else self.xlabel.text() or xlabel,fontsize=self.label_size.value()); ax.set_ylabel('' if self.hide_ylabel.isChecked() else self.ylabel.text() or ylabel,fontsize=self.label_size.value()); ax.tick_params(labelsize=self.tick_size.value(),labelbottom=not self.hide_xticks.isChecked(),labelleft=not self.hide_yticks.isChecked()); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        self.results=r.copy(); self.canvas.draw(); self.status.setText(f'{kind}: {len(r)} displayed results; use DE / GO to rerun or export full results.')

    def section(self, parent, title):
        button = QToolButton(); button.setText(title); button.setCheckable(True)
        button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon); button.setArrowType(Qt.RightArrow)
        body = QWidget(); form = QFormLayout(body); body.setVisible(False)
        button.toggled.connect(body.setVisible)
        button.toggled.connect(lambda checked: button.setArrowType(Qt.DownArrow if checked else Qt.RightArrow))
        parent.addRow(button); parent.addRow(body)
        return form

    def category_colors(self, col):
        if col == 'Gene positivity':
            return dict({'Negative':'#c8c8c8','Positive':'#b2182b'}, **self.custom_colors.get(col,{}))
        return self.cluster_colors(col)

    def refresh_color_names(self, *args):
        col = self.category_color_col.currentText()
        self.category_color_name.clear(); self.category_color_name.addItems(list(self.category_colors(col)))

    def edit_category_color(self):
        col = self.category_color_col.currentText(); name = self.category_color_name.currentText()
        if not name: return
        color = QColorDialog.getColor(QColor(self.category_colors(col)[name]),self,name)
        if color.isValid():
            self.custom_colors.setdefault(col,{})[name] = color.name()
            if col == self.stage_col and name in self.stage_colors:
                self.stage_colors[name] = color.name(); self.paint_button(name)
            self.schedule()

    def reset_category_colors(self):
        col = self.category_color_col.currentText(); self.custom_colors.pop(col,None)
        if col == self.stage_col:
            self.stage_colors.clear()
            self.stage_colors.update(self.cluster_colors(col))
            for name in self.color_buttons: self.paint_button(name)
        self.schedule()

    def category_legend(self, ax, handles, title):
        pos = self.legend_position.currentText()
        if pos == 'Hidden': return
        loc, anchor = {'Outside right':('center left',(1.02,.5)), 'Outside left':('center right',(-.18,.5)), 'Above':('lower center',(.5,1.04)), 'Below':('upper center',(.5,-.28))}.get(pos,(pos.lower(),None))
        ax.legend(handles=handles,loc=loc,bbox_to_anchor=anchor,title=title,frameon=self.legend_frame.isChecked(),fontsize=self.legend_size.value(),ncol=self.legend_cols.value())

    def local_plot(self, form, prefixes):
        choices = [self.kind.itemText(i) for i in range(self.kind.count())
                   if self.kind.itemText(i).startswith(tuple(prefixes.split('|')))]
        box = QComboBox(); box.addItem('Select plot in this module…'); box.addItems(choices)
        form.addRow('Plot type',box)
        box.activated.connect(lambda i: self.kind.setCurrentText(box.itemText(i)) if i else None)
        def sync(text):
            box.setCurrentIndex(box.findText(text) if text in choices else 0)
        self.kind.currentTextChanged.connect(sync); sync(self.kind.currentText())
        if prefixes == 'Velocity':
            form.addRow(QLabel('Background mode determines what is colored; numeric choice is shared with Data.'))

    def numeric_from_data(self, *args):
        self.numeric_color.setCurrentText(self.measure_numeric.currentText())
        self.measure_source.setCurrentText('Computed score / numeric metadata')
        self.source_changed()
        if self.kind.currentText() == 'Metadata - Heatmap':
            self.heat_metrics.clearSelection()
            for i in range(self.heat_metrics.count()):
                item=self.heat_metrics.item(i)
                if item.text()==self.measure_numeric.currentText(): item.setSelected(True)

    def numeric_from_embedding(self, *args):
        self.measure_numeric.setCurrentText(self.numeric_color.currentText())
        self.measure_source.setCurrentText('Computed score / numeric metadata')
        self.source_changed()

    def select_gene_source(self):
        self.measure_source.setCurrentText('Gene expression'); self.source_changed()

    def source_changed(self, *args):
        numeric = self.measure_source.currentText() != 'Gene expression'
        kind = self.kind.currentText()
        if kind.startswith(('UMAP','FeaturePlot')):
            self.kind.setCurrentText('UMAP - Continuous metadata' if numeric else 'FeaturePlot - Gene expression')
        elif kind.startswith('Velocity') and kind != 'Velocity - Gene feature':
            self.velocity_background.setCurrentText('Continuous metadata' if numeric else 'Gene expression')
        self.schedule()

    def refresh_numeric(self):
        names = [c for c in self.obs if isinstance(c,str) and pd.api.types.is_numeric_dtype(self.obs[c])]
        names += [c for c in self.score_values if c not in names]
        old = self.measure_numeric.currentText() or self.numeric_color.currentText()
        selected = {i.text() for i in self.heat_metrics.selectedItems()}
        for widget in (self.measure_numeric,self.numeric_color):
            widget.blockSignals(True); widget.clear(); widget.addItems(names)
            if old in names: widget.setCurrentText(old)
            widget.blockSignals(False)
        self.heat_metrics.blockSignals(True); self.heat_metrics.clear(); self.heat_metrics.addItems(names)
        for i in range(self.heat_metrics.count()):
            self.heat_metrics.item(i).setSelected(self.heat_metrics.item(i).text() in selected or (not selected and i==0))
        self.heat_metrics.blockSignals(False)

    def numeric_values(self, name):
        if name in self.score_values: return self.score_values[name].copy()
        if name not in self.obs: raise ValueError('Select numeric metadata or compute a score first.')
        return pd.to_numeric(self.obs[name],errors='coerce').to_numpy(dtype=float,na_value=np.nan)

    def compute_score(self):
        try:
            import scanpy as sc
            from anndata import AnnData
            def genes(widget):
                requested = list(dict.fromkeys(re.split(r'[\s,;]+',widget.toPlainText().strip())))
                requested = [g for g in requested if g]
                missing = [g for g in requested if g not in self.adata.var_names]
                found = [g for g in requested if g in self.adata.var_names]
                if not found: raise ValueError('No requested genes found in adata.var_names.')
                if missing: QMessageBox.warning(self,'Missing signature genes','Excluded: '+', '.join(missing))
                return found
            name = self.score_name.text().strip()
            if not name: raise ValueError('Enter a score name.')
            layer = self.layer.currentText(); mat = self.adata.X if layer=='X' else self.adata.layers[layer]
            work = AnnData(X=mat.copy(),obs=pd.DataFrame(index=self.adata.obs_names.copy()),var=pd.DataFrame(index=self.adata.var_names.copy()))
            signature = genes(self.score_genes)
            seed = int(self.score_seed.value())
            if self.score_method.currentText() == 'score_genes':
                sc.tl.score_genes(work,signature,score_name=name,ctrl_size=self.score_ctrl.value(),n_bins=self.score_bins.value(),random_state=seed,use_raw=False)
                self.score_values[name] = work.obs[name].to_numpy(dtype=float)
            else:
                sc.tl.score_genes_cell_cycle(work,s_genes=signature,g2m_genes=genes(self.g2m_genes),n_bins=self.score_bins.value(),random_state=seed,use_raw=False)
                for key in ('S_score','G2M_score'): self.score_values[name+'_'+key] = work.obs[key].to_numpy(dtype=float)
            self.refresh_numeric(); self.status.setText('Computed '+name+' on full dataset using '+layer+'; scores stored in app only.')
            self.schedule()
        except Exception as e:
            traceback.print_exc(); QMessageBox.warning(self,'Score error',str(e))

    def export_scores(self):
        if not self.score_values: return
        name,_=QFileDialog.getSaveFileName(self,'Export scores','cell_scores.csv','CSV (*.csv)')
        if name: pd.DataFrame(self.score_values,index=self.adata.obs_names).to_csv(name,index_label='cell')

    def sync_heat_controls(self):
        for a,b in [(self.heat_scale,self.pop_heat_scale),
                    (self.heat_linkage,self.pop_heat_linkage),
                    (self.heat_distance,self.pop_heat_distance)]:
            a.currentTextChanged.connect(b.setCurrentText)
            b.currentTextChanged.connect(a.setCurrentText)
        for a,b in [(self.heat_rows,self.pop_heat_rows),
                    (self.heat_cols,self.pop_heat_cols),
                    (self.heat_optimal,self.pop_heat_optimal)]:
            a.toggled.connect(b.setChecked)
            b.toggled.connect(a.setChecked)

    def prepare_heatmap(self, table):
        # Input has the same orientation as the displayed heatmap.
        shown = table.astype(float).replace([np.inf,-np.inf],np.nan)
        scale = self.heat_scale.currentText()
        if scale != 'None':
            transposed = scale.endswith('column')
            a = shown.T.copy() if transposed else shown.copy()
            if scale.startswith('Z-score'):
                center = a.mean(axis=1); spread = a.std(axis=1,ddof=0)
            else:
                center = a.min(axis=1); spread = a.max(axis=1)-center
            a = a.sub(center,axis=0).div(spread.replace(0,1),axis=0)
            shown = a.T if transposed else a
        method = self.heat_linkage.currentText()
        metric = self.heat_distance.currentText()
        if method == 'ward' and metric != 'euclidean' and (self.heat_rows.isChecked() or self.heat_cols.isChecked()):
            raise ValueError('Ward linkage requires Euclidean distance.')
        def order(a):
            if len(a)<2: return np.arange(len(a))
            # Impute missing values with each feature mean for clustering only.
            a = a.fillna(a.mean()).fillna(0).to_numpy(dtype=float)
            if metric == 'correlation' and np.any(np.std(a,axis=1)==0):
                raise ValueError('Correlation distance is undefined for constant profiles; choose Euclidean or cityblock.')
            if metric == 'cosine' and np.any(np.linalg.norm(a,axis=1)==0):
                raise ValueError('Cosine distance is undefined for zero profiles; choose Euclidean or cityblock.')
            return leaves_list(linkage(a,method=method,metric=metric,optimal_ordering=self.heat_optimal.isChecked()))
        rows = order(shown) if self.heat_rows.isChecked() else np.arange(len(shown))
        cols = order(shown.T) if self.heat_cols.isChecked() else np.arange(shown.shape[1])
        return shown.iloc[rows,cols]

    def plot_distribution(self, stages, times, samples):
        obs = self.obs
        col = self.dist_group.currentText()
        cluster = self.cluster_col.currentText()
        gene_mode = self.dist_source.currentText() == 'Gene expression'
        text = self.dist_genes.toPlainText().strip()
        if not text:
            text = (self.batch.toPlainText().strip() or self.gene.currentText()) if gene_mode else self.measure_numeric.currentText()
        requested = list(dict.fromkeys(x for x in re.split(r'[\s,;]+',text) if x)) if gene_mode else list(dict.fromkeys(x.strip() for x in re.split(r'[,;\n]+',text) if x.strip()))
        available = self.adata.var_names if gene_mode else set(obs.columns) | set(self.score_values)
        names = [x for x in requested if x in available]
        missing = [x for x in requested if x not in available]
        if not names: raise ValueError('Enter at least one available gene or numeric metric.')
        mask = (obs[self.stage_col].astype(str).isin(stages) & obs[self.time_col].astype(str).isin(times) & obs[self.sample_col].astype(str).isin(samples) & obs[col].notna()).to_numpy()
        if self.dist_cluster_filter.isChecked():
            mask &= obs[cluster].notna().to_numpy() & obs[cluster].astype(str).isin(self.order(self.cluster_list)).to_numpy()
        labels = obs[col].astype(str).to_numpy()
        order = {self.stage_col:stages,self.time_col:times,self.sample_col:samples}.get(col,self.categories(col))
        if col == cluster: order = self.order(self.cluster_list,False)
        cats = [c for c in order if np.any(mask & (labels==c))]
        if not cats: raise ValueError('No cells match the filters.')
        layer = self.layer.currentText(); threshold = self.threshold.value()
        records=[]; arrays={}
        for name in names:
            vals = self.gene_expression(name,layer) if gene_mode else np.asarray(self.numeric_values(name),dtype=float)
            for cat in cats:
                a=vals[mask & (labels==cat)]; a=a[np.isfinite(a)]; arrays[name,cat]=a
                pos=a[a>threshold]
                records.append(dict(feature=name,category=cat,group_column=col,n_cells=len(a),n_positive=len(pos),pct_positive=100*len(pos)/len(a) if len(a) else np.nan,mean_expression=a.mean() if len(a) else np.nan,mean_positive=pos.mean() if len(pos) else np.nan,median=np.median(a) if len(a) else np.nan,threshold=threshold,layer=layer if gene_mode else 'metadata'))
        r=pd.DataFrame(records)
        self.figure.clear(); dpi=self.preview_dpi.value(); self.figure.set_dpi(dpi)
        w,h=self.width.value()/10,self.height.value()/10
        self.canvas.setFixedSize(round(w*dpi),round(h*dpi)); self.figure.set_size_inches(w,h,forward=False)
        alpha=self.alpha.value()/100; colors=self.category_colors(col)
        dot=self.kind.currentText()=='Expression - Dotplot'
        title=self.title.text().replace('{gene}',names[0] if len(names)==1 else ', '.join(names)) or (names[0] if len(names)==1 else ('Gene expression' if gene_mode else 'Numeric metadata'))
        if dot:
            value='mean_positive' if self.dist_positive_mean.isChecked() else 'mean_expression'
            r['color_value']=r[value]
            scale=self.dist_scale.currentText()
            if scale!='None':
                def transform(a):
                    if scale.startswith('Min-max'): center=a.min(); spread=a.max()-center
                    else: center=a.mean(); spread=a.std(ddof=0)
                    return (a-center)/spread if np.isfinite(spread) and spread>0 else a.where(a.isna(),0)
                r['color_value']=r.groupby('feature',sort=False)['color_value'].transform(transform)
            ax=self.figure.add_subplot(111)
            transpose=self.dist_transpose.isChecked(); xs=cats if transpose else names; ys=names if transpose else cats
            xx=r['category' if transpose else 'feature'].map({v:i for i,v in enumerate(xs)})
            yy=r['feature' if transpose else 'category'].map({v:i for i,v in enumerate(ys)})
            valid=r.color_value.notna() & r.pct_positive.notna()
            if not valid.any(): raise ValueError('No finite dot color values; try disabling positive-only mean.')
            maxarea=self.dist_dot_max.value()
            dots=ax.scatter(xx[valid],yy[valid],s=r.loc[valid,'pct_positive']*maxarea/100,c=r.loc[valid,'color_value'],cmap=self.dist_cmap.currentText(),alpha=alpha,edgecolors='none')
            cb=self.figure.colorbar(dots,ax=ax,shrink=.75); cb.set_label(('Mean among positive cells' if self.dist_positive_mean.isChecked() else 'Mean expression / value') if scale=='None' else scale,fontsize=self.label_size.value())
            cb.ax.tick_params(labelsize=self.tick_size.value())
            handles=[ax.scatter([],[],s=maxarea*p/100,c='gray',label=f'{p}%') for p in (25,50,75,100)]
            self.category_legend(ax,handles,'Positive cells')
            ax.set_xticks(range(len(xs)),xs,rotation=self.rotation.value(),ha='right' if self.rotation.value() else 'center'); ax.set_yticks(range(len(ys)),ys)
            ax.set_xlim(-.5,len(xs)-.5); ax.set_ylim(len(ys)-.5,-.5)
            ax.set_xlabel('' if self.hide_xlabel.isChecked() else self.xlabel.text() or (col if transpose else 'Gene / metric'))
            ax.set_ylabel('' if self.hide_ylabel.isChecked() else self.ylabel.text() or ('Gene / metric' if transpose else col))
            ax.set_title('' if self.hide_title.isChecked() else title,fontsize=self.title_size.value(),fontweight='bold' if self.bold_title.isChecked() else 'normal')
            r['color_scaling']=scale
        else:
            rng=np.random.default_rng(0)
            axes=self.figure.subplots(len(names),1,squeeze=False,sharex=True).ravel()
            for ax,name in zip(axes,names):
                for i,cat in enumerate(cats):
                    a=arrays[name,cat]; color=colors.get(cat,'gray')
                    if not len(a): continue
                    if len(a)>1 and np.ptp(a)>0:
                        parts=ax.violinplot(a,positions=[i],widths=self.dist_violin_width.value()/100,showextrema=False,showmedians=False)
                        for body in parts['bodies']: body.set_facecolor(color); body.set_edgecolor(color); body.set_alpha(alpha)
                    else: ax.hlines(a[0],i-.25,i+.25,color=color,linewidth=2,alpha=alpha)
                    if self.dist_median.isChecked(): ax.hlines(np.median(a),i-.15,i+.15,color='black',linewidth=1.2)
                    if self.dist_points.isChecked(): ax.scatter(i+rng.uniform(-.12,.12,len(a)),a,s=self.marker.value(),color=color,alpha=min(alpha,.35),linewidths=0)
                ax.set_xlim(-.5,len(cats)-.5); ax.set_xticks(range(len(cats)),cats,rotation=self.rotation.value(),ha='right' if self.rotation.value() else 'center')
                ax.set_ylabel('' if self.hide_ylabel.isChecked() else self.ylabel.text() or name)
                if self.ymin.text().strip() or self.ymax.text().strip(): ax.set_ylim(bottom=float(self.ymin.text()) if self.ymin.text().strip() else None,top=float(self.ymax.text()) if self.ymax.text().strip() else None)
                if self.grid.isChecked(): ax.grid(axis='y',alpha=.25)
            axes[-1].set_xlabel('' if self.hide_xlabel.isChecked() else self.xlabel.text() or col)
            if not self.hide_title.isChecked(): self.figure.suptitle(title,fontsize=self.title_size.value(),fontweight='bold' if self.bold_title.isChecked() else 'normal',fontfamily=self.font.currentText())
        for ax in ([ax] if dot else axes):
            ax.tick_params(labelsize=self.tick_size.value(),length=self.tick_length.value(),width=self.spine.value()/10,labelbottom=not self.hide_xticks.isChecked() and (dot or ax is axes[-1]),labelleft=not self.hide_yticks.isChecked())
            for spine in ax.spines.values(): spine.set_linewidth(self.spine.value()/10)
            for side in ('top','right'): ax.spines[side].set_visible(self.full_border.isChecked())
            for label in (ax.xaxis.label,ax.yaxis.label): label.set_fontsize(self.label_size.value()); label.set_fontfamily(self.font.currentText()); label.set_fontweight('bold' if self.bold_axes.isChecked() else 'normal')
            for label in ax.get_xticklabels()+ax.get_yticklabels(): label.set_fontfamily(self.font.currentText()); label.set_fontweight('bold' if self.bold_ticks.isChecked() else 'normal')
        self.results=r; self.canvas.draw_idle(); self.status.setText(f'{mask.sum():,} selected cells | {len(names)} features | threshold > {threshold:g}' + (' | Missing: '+', '.join(missing) if missing else ''))

    def plot_metadata(self, stages,times,samples):
        obs=self.obs; col=self.heat_group.currentText()
        gene_mode = self.kind.currentText() == 'Genes - Heatmap'
        if gene_mode:
            text = self.heat_genes.toPlainText().strip() or self.batch.toPlainText().strip() or self.gene.currentText()
            requested = list(dict.fromkeys(g for g in re.split(r'[\s,;]+',text) if g))
            names = [g for g in requested if g in self.adata.var_names]
            missing = [g for g in requested if g not in names]
            if not names: raise ValueError('No heatmap genes found in adata.var_names.')
        else:
            names=[i.text() for i in self.heat_metrics.selectedItems()]
            missing=[]
            if not names: raise ValueError('Select numeric metrics in Scores / heatmap.')
        mask=(obs[self.stage_col].astype(str).isin(stages)&obs[self.time_col].astype(str).isin(times)&obs[self.sample_col].astype(str).isin(samples)&obs[col].notna()).to_numpy()
        cluster=self.cluster_col.currentText()
        mask &= obs[cluster].astype(str).isin(self.order(self.cluster_list)).to_numpy()
        order={self.stage_col:stages,self.time_col:times,self.sample_col:samples,cluster:self.order(self.cluster_list)}.get(col,self.categories(col))
        data=pd.DataFrame({n:(self.gene_expression(n,self.layer.currentText()) if gene_mode else self.numeric_values(n)) for n in names}).replace([np.inf,-np.inf],np.nan)
        data['_group']=obs[col].astype(str).to_numpy()
        if not mask.any(): raise ValueError('No selected cells.')
        if gene_mode:
            metric=self.metric.currentText()
            if metric.startswith('Fold'):
                raise ValueError('Gene heatmap supports average expression or frequency. Use ranked/kinetics plots for baseline fold changes.')
            if 'frequency' in metric.lower():
                data[names]=data[names].gt(self.threshold.value()).astype(float).where(data[names].notna())*100
                agg='mean'
            else: agg='mean'
        else: agg=self.heat_agg.currentText().lower()
        grouped=data.loc[mask].groupby('_group')[names]
        table=(grouped.sum(min_count=1) if agg=='sum' else getattr(grouped,agg)()).reindex(order).dropna(how='all')
        if table.empty: raise ValueError('No finite metrics for selected groups.')
        shown=self.prepare_heatmap(table.T).T
        table=table.reindex(index=shown.index,columns=shown.columns)
        names=list(shown.columns)
        self.figure.clear(); self.figure.set_dpi(self.preview_dpi.value())
        w,h=self.width.value()/10,self.height.value()/10
        self.canvas.setFixedSize(round(w*self.preview_dpi.value()),round(h*self.preview_dpi.value())); self.figure.set_size_inches(w,h,forward=False)
        ax=self.figure.add_subplot(111); im=ax.imshow(shown.T.to_numpy(),aspect='auto',cmap=self.heat_cmap.currentText())
        cb=self.figure.colorbar(im,ax=ax); cb.set_label(self.heat_scale.currentText() if self.heat_scale.currentText()!='None' else ('Positive cells (%)' if gene_mode and 'frequency' in metric.lower() else agg))
        ax.set_xticks(range(len(table)),table.index,rotation=self.rotation.value(),ha='right' if self.rotation.value() else 'center'); ax.set_yticks(range(len(names)),names)
        if self.values.isChecked():
            for i in range(len(names)):
                for j in range(len(table)):
                    v=shown.iloc[j,i]
                    if np.isfinite(v): ax.text(j,i,f'{v:.2f}',ha='center',va='center',fontsize=max(6,self.tick_size.value()-2),color='white' if im.norm(v)<.5 else 'black')
        ax.set_title('' if self.hide_title.isChecked() else self.title.text() or ('Gene heatmap' if gene_mode else 'Metadata metrics'),fontsize=self.title_size.value(),fontfamily=self.font.currentText(),fontweight='bold' if self.bold_title.isChecked() else 'normal')
        ax.set_xlabel('' if self.hide_xlabel.isChecked() else self.xlabel.text() or col,fontsize=self.label_size.value()); ax.set_ylabel('' if self.hide_ylabel.isChecked() else self.ylabel.text() or ('Gene' if gene_mode else 'Metric'),fontsize=self.label_size.value())
        ax.tick_params(labelsize=self.tick_size.value(),labelbottom=not self.hide_xticks.isChecked(),labelleft=not self.hide_yticks.isChecked())
        self.results=pd.DataFrame([{'group_column':col,'category':g,'metric':n,'aggregation':agg,'raw_value':table.loc[g,n],'value':shown.loc[g,n],'scaling':self.heat_scale.currentText()} for g in table.index for n in names])
        self.results['layer']=self.layer.currentText() if gene_mode else ''; self.results['measurement']=self.metric.currentText() if gene_mode else agg
        self.canvas.draw_idle(); self.status.setText(f'{mask.sum():,} selected cells | heatmap' + (' | Missing genes: '+', '.join(missing) if missing else ''))

    def load_batch(self):
        names = list(dict.fromkeys(re.split(r"[\s,;]+", self.batch.toPlainText().strip())))
        names = [n for n in names if n]
        missing = [n for n in names if n not in self.adata.var_names]
        if missing:
            QMessageBox.warning(self, 'Unknown genes', 'Skipped: ' + ', '.join(missing))
        self.batch_genes = [n for n in names if n in self.adata.var_names]
        self.batch_selector.blockSignals(True)
        self.batch_selector.clear(); self.batch_selector.addItems(self.batch_genes)
        self.batch_selector.blockSignals(False)
        if self.batch_genes: self.select_batch_gene(self.batch_genes[0])

    def select_batch_gene(self, gene):
        if gene:
            self.gene.setCurrentText(gene); self.plot_data()

    def step_gene(self, delta):
        n = self.batch_selector.count()
        if n: self.batch_selector.setCurrentIndex((self.batch_selector.currentIndex()+delta)%n)

    def batch_run(self, folder=None, suffix=None):
        if self.measure_source.currentText()!='Gene expression' and self.kind.currentText().startswith(('Kinetics','Samples','Timepoints','Clusters')):
            QMessageBox.warning(self,'Batch plots','Numeric measurements are independent of the gene list.'); return None
        if self.kind.currentText().startswith(('UMAP','Metadata','Genes','DE -','GO -')) or (self.kind.currentText().startswith('Velocity') and self.kind.currentText() != 'Velocity - Gene feature' and self.velocity_background.currentText() != 'Gene expression'):
            QMessageBox.warning(self, 'Batch plots', 'Categorical UMAP is gene-independent. Use FeaturePlot for gene batches.'); return None
        if self.kind.currentText().startswith('Population') and 'Gene positivity' not in (self.pop_x.currentText(), self.pop_color.currentText()) and not self.pop_positive.isChecked():
            QMessageBox.warning(self,'Batch plots','This population plot is gene-independent.'); return None
        if not self.batch_genes:
            QMessageBox.warning(self, 'Gene list', 'Load a gene list first.'); return None
        old_gene = self.gene.currentText(); frames = []; errors = []
        try:
            for i, gene in enumerate(self.batch_genes, 1):
                self.gene.setCurrentText(gene); self.plot_data()
                if self.results is None:
                    errors.append(gene + ': ' + self.status.text()); continue
                try:
                    if folder is not None:
                        safe = re.sub(r'[^a-zA-Z0-9_.-]', '_', gene)
                        dest = Path(folder) / f'{i:03d}_{safe}{suffix}'
                        counter = 1
                        while dest.exists():
                            dest = Path(folder) / f'{i:03d}_{safe}_{counter}{suffix}'; counter += 1
                        with rc_context({'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.bbox':None}):
                            self.figure.savefig(dest, dpi=int(self.dpi.currentText()), facecolor='white', bbox_inches=None)
                    frames.append(self.results.copy())
                except Exception as e: errors.append(f'{gene}: {e}')
        finally:
            self.gene.setCurrentText(old_gene); self.plot_data()
        self.status.setText(f'Batch completed: {len(frames)}/{len(self.batch_genes)} genes')
        if errors: QMessageBox.warning(self, 'Batch errors', '\n'.join(errors))
        return pd.concat(frames, ignore_index=True) if frames else None

    def save_batch(self):
        from qtpy.QtWidgets import QInputDialog
        if not self.batch_genes:
            QMessageBox.warning(self, 'Gene list', 'Load a gene list first.'); return
        suffix, ok = QInputDialog.getItem(self, 'File format', 'Format', ['.pdf','.svg','.png','.tiff'], 0, False)
        if not ok: return
        folder = QFileDialog.getExistingDirectory(self, 'Save all gene plots')
        if folder: self.batch_run(folder, suffix)

    def export_batch_csv(self):
        name, _ = QFileDialog.getSaveFileName(self, 'Export all gene results', 'all_genes.csv', 'CSV (*.csv)')
        if name:
            data = self.batch_run()
            if data is not None:
                try: data.to_csv(name if name.lower().endswith('.csv') else name+'.csv', index=False)
                except Exception as e: QMessageBox.warning(self, 'CSV error', str(e))

    def paint_button(self, stage):
        color = self.stage_colors[stage]; b = self.color_buttons[stage]; b.setText(color)
        r,g,bv = to_rgb(color); ink = '#000000' if .299*r+.587*g+.114*bv > .55 else '#ffffff'
        b.setStyleSheet(f'background-color:{color};color:{ink};min-height:25px;')

    def choose_color(self, stage):
        c = QColorDialog.getColor(QColor(self.stage_colors[stage]),self,stage)
        if c.isValid():
            self.stage_colors[stage] = c.name(); self.custom_colors.setdefault(self.stage_col,{})[stage]=c.name(); self.paint_button(stage); self.schedule()

    def reset_colors(self):
        cmap = colormaps[self.palette.currentText()]
        for stage, c in zip(self.stage_colors,cmap(np.linspace(0,1,len(self.stage_colors)))):
            self.stage_colors[stage]=to_hex(c); self.custom_colors.setdefault(self.stage_col,{})[stage]=to_hex(c); self.paint_button(stage)
        self.schedule()

    def shade(self, stage, t):
        base = np.array(to_rgb(self.stage_colors[stage]))
        if not self.gradient.isChecked(): return base
        if self.reverse.isChecked(): t=1-t
        return base + (1-base)*(1-t)*self.strength.value()/100

    def refresh_clusters(self, col):
        self.cluster_list.blockSignals(True)
        self.cluster_list.clear()
        for name in self.categories(col):
            item = QListWidgetItem(name)
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
            item.setCheckState(Qt.Checked)
            self.cluster_list.addItem(item)
        self.cluster_list.blockSignals(False)
        self.schedule()

    def cluster_colors(self, col=None):
        col = col or self.cluster_col.currentText()
        series = self.obs[col]
        names = list(map(str, series.cat.categories)) if isinstance(series.dtype, pd.CategoricalDtype) else self.categories(col)
        stored = self.adata.uns.get(col + '_colors', [])
        cmap = colormaps['tab20']
        colors = {name: to_hex(cmap(i % 20)) for i, name in enumerate(names)}
        if isinstance(stored, (list, tuple, np.ndarray)) and len(stored) == len(names):
            for name, color in zip(names, stored):
                try: colors[name] = to_hex(color)
                except (ValueError, TypeError): pass
        colors.update(self.custom_colors.get(col, {}))
        if col == self.stage_col and hasattr(self,'stage_colors'): colors.update(self.stage_colors)
        return colors

    def extract(self):
        gene = self.gene.currentText().strip(); layer = self.layer.currentText()
        if self.measure_source.currentText() != 'Gene expression':
            expr = self.numeric_values(self.measure_numeric.currentText())
        else:
            expr = self.gene_expression(gene,layer)
        obs = self.obs
        df = pd.DataFrame({'stage':obs[self.stage_col].astype(str).to_numpy(),'timepoint':obs[self.time_col].astype(str).to_numpy(),'sample':obs[self.sample_col].astype(str).to_numpy(),'expression':expr})
        valid = np.isfinite(expr) & obs[[self.stage_col,self.time_col,self.sample_col]].notna().all(axis=1).to_numpy()
        if self.kind.currentText().startswith('Clusters'):
            col = self.cluster_col.currentText(); df['cluster'] = obs[col].astype(str).to_numpy(); valid &= obs[col].notna().to_numpy()
        df=df.loc[valid].copy(); df['positive']=(df.expression>self.threshold.value()).astype(float)
        return df

    def gene_expression(self,gene,layer):
        if gene not in self.adata.var_names: raise ValueError(f'Gene not found: {gene}')
        idx = self.adata.var_names.get_loc(gene)
        if not isinstance(idx,(int,np.integer)): raise ValueError('Gene names must be unique')
        matrix = self.adata.X if layer=='X' else self.adata.layers[layer]
        expr = matrix[:,idx]; expr = expr.toarray() if issparse(expr) else expr
        expr = np.asarray(expr,dtype=float).ravel()
        return expr

    @staticmethod
    def summarize(df, keys):
        r=df.groupby(keys,sort=False,observed=True).agg(mean_expression=('expression','mean'),
            sd=('expression','std'),frequency=('positive','mean'),n_positive=('positive','sum'),n_cells=('expression','size')).reset_index()
        r['expression_sem']=r.sd/np.sqrt(r.n_cells)
        r['frequency_sem']=100*np.sqrt(r.frequency*(1-r.frequency)/r.n_cells)
        r['frequency']*=100
        return r

    def calculate(self, r, baseline_df, baseline_key='stage'):
        metric=self.metric.currentText(); freq='frequency' in metric.lower(); fold=metric.startswith('Fold')
        value='frequency' if freq else 'mean_expression'; error='frequency_sem' if freq else 'expression_sem'
        r=r.copy(); r['value']=r[value]; r['error']=r[error]
        if fold:
            if self.metadata_roles[1] is None: raise ValueError('Assign timepoint metadata before calculating fold change.')
            b=self.summarize(baseline_df[baseline_df.timepoint==self.baseline.currentText()],[baseline_key])
            r['baseline_value']=r[baseline_key].map(b.set_index(baseline_key)[value])
            p=np.where(r.baseline_value==0,self.pseudo.value(),0)
            r['pseudocount_used']=p; denominator=r.baseline_value+p
            r['value']=(r[value]+p)/denominator; r['error']=r[error]/denominator.abs()
        return r

    def plot_data(self):
        self.timer.stop()
        if self._building or self.adata is None:
            return
        if self.gene.currentText() in self.batch_genes:
            self.batch_selector.blockSignals(True); self.batch_selector.setCurrentText(self.gene.currentText()); self.batch_selector.blockSignals(False)
        try:
            if self.kind.currentText().startswith('Response -'):
                self.plot_response(); return
            if self.kind.currentText().startswith(('DE -','GO -')):
                self.plot_de_go(); return
            stages=self.order(self.stages); times=self.order(self.times); samples=self.order(self.samples)
            if not stages or not times or not samples: raise ValueError('Check at least one stage, timepoint and sample.')
            if self.kind.currentText().startswith(('Kinetics','Timepoints')) and self.metadata_roles[1] is None: raise ValueError('Assign timepoint metadata for this plot, or choose a cluster / UMAP plot.')
            if self.kind.currentText().startswith('Samples') and self.metadata_roles[2] is None: raise ValueError('Assign sample metadata for sample plots.')
            if self.kind.currentText().startswith('Expression -'):
                self.plot_distribution(stages,times,samples); return
            if self.kind.currentText().startswith(('UMAP','FeaturePlot','Velocity')):
                self.plot_embedding(stages, times, samples)
                return
            if self.kind.currentText() in ('Metadata - Heatmap','Genes - Heatmap'):
                self.plot_metadata(stages,times,samples); return
            if self.kind.currentText().startswith('Population'):
                self.plot_population(stages,times,samples); return
            df=self.extract(); base=df[df.stage.isin(stages)&df['sample'].isin(samples)]
            df=base[base.timepoint.isin(times)]
            if df.empty: raise ValueError('No cells match the filters.')
            kind=self.kind.currentText(); line=kind.startswith('Kinetics'); sample=kind.startswith('Samples')
            key='sample' if sample else 'timepoint'; cats=samples if sample else times
            cluster = kind.startswith('Clusters')
            if cluster:
                chosen = self.order(self.cluster_list)
                base = base[base.cluster.isin(chosen)]
                df = df[df.cluster.isin(chosen)]
                if df.empty: raise ValueError('No cells match selected clusters and filters.')
                key = 'cluster'
                r = self.calculate(self.summarize(df,[key]),base,baseline_key=key)
                r = r.sort_values('value',ascending=self.cluster_rank.currentText()=='Lowest first',na_position='last',kind='stable')
                cats = r.cluster.tolist()
                cluster_colors = self.cluster_colors()
            else:
                r=self.calculate(self.summarize(df,['stage',key]),base)
            all_times=self.order(self.times,False)
            time_rank={t:i/max(1,len(all_times)-1) for i,t in enumerate(all_times)}
            if len(all_times)==1: time_rank[all_times[0]]=1
            x=np.arange(len(cats)); alpha=self.alpha.value()/100
            self.figure.clear(); self.figure.set_dpi(self.preview_dpi.value())
            w,h=self.width.value()/10,self.height.value()/10
            self.canvas.setFixedSize(round(w*self.preview_dpi.value()),round(h*self.preview_dpi.value()))
            self.figure.set_size_inches(w,h,forward=False)
            ax=self.figure.add_subplot(111)
            horizontal = cluster and self.orientation.currentText() == 'Horizontal'
            if cluster:
                y = r.value.to_numpy(dtype=float); err = r.error.to_numpy(dtype=float)
                valid = np.isfinite(y)
                colors = [cluster_colors[c] for c in cats]
                bar = ax.barh if horizontal else ax.bar
                bar(x[valid], y[valid], **({'height':self.barwidth.value()/100} if horizontal else {'width':self.barwidth.value()/100}),
                       color=np.asarray(colors)[valid], alpha=alpha,
                       edgecolor='black' if self.border.isChecked() else 'none', linewidth=.7)
                if self.sem.isChecked():
                    good = valid & np.isfinite(err)
                    if good.any():
                        if horizontal: ax.errorbar(y[good],x[good],xerr=err[good],fmt='none',ecolor='black',capsize=3)
                        else: ax.errorbar(x[good],y[good],yerr=err[good],fmt='none',ecolor='black',capsize=3)
                if self.values.isChecked():
                    for xx, yy in zip(x[valid],y[valid]): ax.annotate(f'{yy:.2f}',(yy,xx) if horizontal else (xx,yy),xytext=(5,0) if horizontal else (0,5),textcoords='offset points',ha='left' if horizontal else 'center',fontsize=max(6,self.tick_size.value()-2))
                r['cluster_color'] = colors
                r['rank'] = np.where(valid, np.cumsum(valid), np.nan)
                r['cluster_column'] = self.cluster_col.currentText()
                r['selected_groups'] = ' | '.join(times)
                r['selected_stages'] = ' | '.join(stages)
                r['selected_samples'] = ' | '.join(samples)
            else:
                for i,stage in enumerate(stages):
                    sub=r[r.stage==stage].set_index(key).reindex(cats)
                    y=sub.value.to_numpy(dtype=float); err=sub.error.to_numpy(dtype=float)
                    colors=[]
                    for cat in cats:
                        if sample:
                            ts=df.loc[(df.stage==stage)&(df['sample']==cat),'timepoint'].unique()
                            colors.append(self.shade(stage,time_rank[ts[0]]) if len(ts)==1 else to_rgb(self.stage_colors[stage]))
                        else: colors.append(self.shade(stage,time_rank[cat]))
                    colors=np.asarray(colors); valid=np.isfinite(y)
                    if line:
                        for j in range(len(x)-1):
                            if valid[j] and valid[j+1]:
                                points=np.column_stack((np.linspace(x[j],x[j+1],33),np.linspace(y[j],y[j+1],33)))
                                segments=np.stack((points[:-1],points[1:]),axis=1)
                                ax.add_collection(LineCollection(segments,colors=np.linspace(colors[j],colors[j+1],32),linewidths=self.linewidth.value()/10,alpha=alpha))
                        if self.points.isChecked(): ax.scatter(x[valid],y[valid],c=colors[valid],s=self.marker.value()**2,alpha=alpha,zorder=3)
                        if valid.any(): ax.update_datalim(np.column_stack((x[valid],y[valid]))); ax.autoscale_view()
                        positions=x
                    else:
                        width=self.barwidth.value()/100/len(stages); positions=x+(i-(len(stages)-1)/2)*width
                        ax.bar(positions[valid],y[valid],width=width,color=colors[valid],alpha=alpha,edgecolor='black' if self.border.isChecked() else 'none',linewidth=.7)
                    if self.sem.isChecked():
                        good=valid&np.isfinite(err)
                        if good.any(): ax.errorbar(positions[good],y[good],yerr=err[good],fmt='none',ecolor=self.stage_colors[stage],capsize=3,zorder=4)
                    if self.values.isChecked():
                        for xx,yy in zip(positions[valid],y[valid]): ax.annotate(f'{yy:.2f}',(xx,yy),xytext=(0,5),textcoords='offset points',ha='center',fontsize=max(6,self.tick_size.value()-2))
            metric=self.metric.currentText()
            if horizontal: ax.set_ylim(len(cats)-.5,-.5); ax.set_yticks(x,cats)
            else: ax.set_xlim(-.5,len(cats)-.5); ax.set_xticks(x,cats,rotation=self.rotation.value(),ha='right' if self.rotation.value() else 'center')
            ax.set_title('' if self.hide_title.isChecked() else self.title.text().replace('{gene}', self.gene.currentText().strip()) or (self.gene.currentText().strip() if self.measure_source.currentText()=='Gene expression' else self.measure_numeric.currentText()),fontsize=self.title_size.value(),fontweight='bold' if self.bold_title.isChecked() else 'normal',fontfamily=self.font.currentText())
            kw=dict(fontsize=self.label_size.value(),fontweight='bold' if self.bold_axes.isChecked() else 'normal',fontfamily=self.font.currentText())
            ax.set_xlabel('' if self.hide_xlabel.isChecked() else self.xlabel.text() or (metric if horizontal else 'Cluster' if cluster else self.sample_col if sample else self.time_col),**kw)
            ax.set_ylabel('' if self.hide_ylabel.isChecked() else self.ylabel.text() or ('Cluster' if horizontal else metric),**kw)
            ax.tick_params(labelsize=self.tick_size.value(),width=self.spine.value()/10,length=self.tick_length.value(),labelbottom=not self.hide_xticks.isChecked(),labelleft=not self.hide_yticks.isChecked())
            for tick in ax.get_xticklabels()+ax.get_yticklabels():
                tick.set_fontfamily(self.font.currentText()); tick.set_fontweight('bold' if self.bold_ticks.isChecked() else 'normal')
            for spine in ax.spines.values(): spine.set_linewidth(self.spine.value()/10)
            for side in ['top','right']: ax.spines[side].set_visible(self.full_border.isChecked())
            if self.grid.isChecked(): ax.set_axisbelow(True); ax.grid(axis='x' if horizontal else 'y',linestyle='--',alpha=.3)
            if metric.startswith('Fold'): (ax.axvline if horizontal else ax.axhline)(1,color='gray',linestyle='--',linewidth=1)
            if metric=='Expression frequency (%)': (ax.set_xlim if horizontal else ax.set_ylim)(0,105)
            low,high=(ax.get_xlim if horizontal else ax.get_ylim)(); low=float(self.ymin.text()) if self.ymin.text().strip() else low; high=float(self.ymax.text()) if self.ymax.text().strip() else high
            if not np.isfinite([low,high]).all() or low>=high: raise ValueError('Y limits must be finite and increasing')
            (ax.set_xlim if horizontal else ax.set_ylim)(low,high)
            if self.ystep.text().strip():
                step=float(self.ystep.text());
                if not np.isfinite(step) or step<=0 or (high-low)/step>200: raise ValueError('Invalid tick interval (maximum 200 ticks).')
                (ax.xaxis if horizontal else ax.yaxis).set_major_locator(MultipleLocator(step))
            positions={'Outside right':('center left',(1.02,.5)),'Outside left':('center right',(-.18,.5)),'Above':('lower center',(.5,1.04)),'Below':('upper center',(.5,-.28)), 'Upper right':('upper right',None),'Upper left':('upper left',None),'Lower right':('lower right',None),'Lower left':('lower left',None)}
            pos=self.legend_position.currentText()
            if pos!='Hidden' and (not cluster or self.cluster_legend.isChecked()):
                handles = [Patch(facecolor=cluster_colors[c],label=c) for c in cats] if cluster else [Patch(facecolor=self.stage_colors[s],label=s) for s in stages]
                loc,anchor=positions[pos]; ax.legend(handles=handles,loc=loc,bbox_to_anchor=anchor,title=self.cluster_col.currentText() if cluster else self.legend_title.text(),frameon=self.legend_frame.isChecked(),fontsize=self.legend_size.value(),title_fontsize=self.legend_size.value(),ncol=self.legend_cols.value())
            r['measurement_source']=self.measure_source.currentText(); r['numeric_measurement']=self.measure_numeric.currentText() if self.measure_source.currentText()!='Gene expression' else ''; r['gene']=self.gene.currentText() if self.measure_source.currentText()=='Gene expression' else ''; r['layer']=self.layer.currentText(); r['metric']=metric; r['threshold']=self.threshold.value(); r['baseline_timepoint']=self.baseline.currentText()
            if cluster:
                self.results = r.reset_index(drop=True)
                self.canvas.draw_idle(); self.status.setText(f'{len(df):,} cells | {len(cats)} clusters | {r.value.isna().sum()} undefined | pooled groups: '+', '.join(times)); return
            r['_stage']=r.stage.map({s:i for i,s in enumerate(stages)}); r['_category']=r[key].map({s:i for i,s in enumerate(cats)})
            self.results=r.sort_values(['_category','_stage']).drop(columns=['_category','_stage'])
            self.canvas.draw_idle(); self.status.setText(f'{len(df):,} cells | {r.value.isna().sum()} undefined values | Baseline: {self.baseline.currentText()} | Light to dark follows timepoint order' if not self.reverse.isChecked() else f'{len(df):,} cells | {r.value.isna().sum()} undefined values | Reversed time gradient')
        except Exception as e:
            self.results=None; self.status.setText(f'Plot error: {type(e).__name__}: {e}'); traceback.print_exc()
            self.figure.clear(); error_ax=self.figure.add_subplot(111); error_ax.set_axis_off()
            error_ax.text(.5,.5,f'Plot could not be generated\n{type(e).__name__}: {e}',ha='center',va='center',wrap=True,transform=error_ax.transAxes)
            self.canvas.draw()

    def plot_population(self, stages, times, samples):
        obs = self.obs
        xcol = self.pop_x.currentText(); ccol = self.pop_color.currentText()
        positive = 'Gene positivity'
        gene = self.gene.currentText().strip()
        orders = {self.time_col: times, self.stage_col: stages, self.sample_col: samples}
        cluster_col = self.cluster_col.currentText()
        chosen = self.order(self.cluster_list)
        mask = obs[[self.time_col,self.stage_col,self.sample_col]].notna().all(axis=1).to_numpy()
        for col, cats in orders.items(): mask &= obs[col].astype(str).isin(cats).to_numpy()
        # Cluster selection is a display filter when clusters are the stacked category.
        if ccol != cluster_col and xcol != cluster_col and self.pop_filter.isChecked():
            mask &= obs[cluster_col].astype(str).isin(chosen).to_numpy()
        if xcol == ccol: raise ValueError('Choose different X and composition categories.')
        def vals(col):
            if col != positive: return obs[col].astype(str).to_numpy(), obs[col].notna().to_numpy()
            idx = self.adata.var_names.get_loc(gene)
            if not isinstance(idx,(int,np.integer)): raise ValueError('Gene names must be unique')
            mat = self.adata.X if self.layer.currentText()=='X' else self.adata.layers[self.layer.currentText()]
            v = mat[:,idx]; v = np.asarray(v.toarray() if issparse(v) else v,dtype=float).ravel()
            return np.where(v > self.threshold.value(),'Positive','Negative'), np.isfinite(v)
        xv, validx = vals(xcol); cv, validc = vals(ccol)
        mask &= validx & validc
        if self.pop_positive.isChecked():
            pv, validp = vals(positive); mask &= validp & (pv=='Positive')
        def order_for(col):
            if col == positive: return ['Negative','Positive']
            if col == cluster_col: return chosen
            return orders.get(col,self.categories(col))
        xs = order_for(xcol); cs = order_for(ccol)
        if not xs or not cs: raise ValueError('Select categories to display.')
        mask &= np.isin(xv,xs)
        allcounts = pd.crosstab(xv[mask],cv[mask]).reindex(index=xs,fill_value=0)
        counts = allcounts.reindex(columns=cs,fill_value=0)
        denominator = counts.sum(axis=1) if self.pop_denominator.currentText()=='Displayed categories' else allcounts.sum(axis=1)
        # Drop empty strata: absence of sampled cells is not zero abundance.
        keep = denominator>0; counts=counts.loc[keep]; denominator=denominator.loc[keep]
        if counts.empty: raise ValueError('No cells match the composition filters.')
        mode=self.pop_norm.currentText(); table=counts.astype(float)
        if mode=='Within X (%)': table=table.div(denominator,axis=0)*100
        elif mode=='Within category (%)': table=table.div(table.sum(axis=0).replace(0,np.nan),axis=1)*100
        elif mode in ('Fold change vs baseline','Percentage-point change'):
            if self.metadata_roles[1] is None: raise ValueError('Assign timepoint metadata before baseline comparisons.')
            if xcol!=self.time_col: raise ValueError('Baseline comparisons require the mapped timepoint column on X.')
            table=table.div(denominator,axis=0)*100
            baseline=self.baseline.currentText()
            if baseline not in table.index: raise ValueError('Include a sampled baseline timepoint.')
            b=table.loc[baseline]
            if mode=='Fold change vs baseline':
                p=self.pseudo.value(); table=(table+p*(b==0)).div(b+p*(b==0),axis=1)
            else: table=table-b
        kind=self.kind.currentText(); x=np.arange(len(table)); colors=self.category_colors(ccol)
        self.figure.clear(); self.figure.set_dpi(self.preview_dpi.value())
        w,h=self.width.value()/10,self.height.value()/10
        self.canvas.setFixedSize(round(w*self.preview_dpi.value()),round(h*self.preview_dpi.value())); self.figure.set_size_inches(w,h,forward=False)
        ax=self.figure.add_subplot(111); alpha=self.alpha.value()/100
        if 'Heatmap' in kind:
            display=self.prepare_heatmap(table.T).T
            table=table.reindex(index=display.index,columns=display.columns); cs=list(display.columns)
            x=np.arange(len(table))
            im=ax.imshow(display.T.to_numpy(),aspect='auto',cmap=self.heat_cmap.currentText()); self.figure.colorbar(im,ax=ax,label=mode if self.heat_scale.currentText()=='None' else self.heat_scale.currentText())
            ax.set_yticks(np.arange(len(cs)),cs)
            if self.values.isChecked():
                for i,c in enumerate(cs):
                    for j,v in enumerate(display[c]):
                        if np.isfinite(v): ax.text(j,i,f'{v:.1f}',ha='center',va='center',fontsize=8,color='white' if im.norm(v)<.5 else 'black')
        elif 'Line' in kind:
            for c in cs: ax.plot(x,table[c],label=c,color=colors[c],alpha=alpha,marker='o' if self.points.isChecked() else None,markersize=self.marker.value(),linewidth=self.linewidth.value()/10)
        else:
            if mode in ('Fold change vs baseline','Percentage-point change'): raise ValueError('Use lineplot or heatmap for baseline changes.')
            if 'Area' in kind: ax.stackplot(x,table.fillna(0).T.to_numpy(),labels=cs,colors=[colors[c] for c in cs],alpha=alpha)
            else:
                bottom=np.zeros(len(x))
                for c in cs:
                    y=table[c].fillna(0).to_numpy(); bars=ax.bar(x,y,bottom=bottom,label=c,color=colors[c],alpha=alpha,width=self.barwidth.value()/100,edgecolor='black' if self.border.isChecked() else 'none')
                    if self.values.isChecked(): ax.bar_label(bars,labels=[f'{v:.1f}' if v>0 else '' for v in y],label_type='center',fontsize=8)
                    bottom+=y
        ax.set_xticks(x,table.index,rotation=self.rotation.value(),ha='right' if self.rotation.value() else 'center')
        ax.set_title('' if self.hide_title.isChecked() else self.title.text().replace('{gene}',gene) or (gene+' composition' if positive in (xcol,ccol) or self.pop_positive.isChecked() else 'Cell composition'),fontsize=self.title_size.value(),fontfamily=self.font.currentText(),fontweight='bold' if self.bold_title.isChecked() else 'normal')
        kw=dict(fontsize=self.label_size.value(),fontfamily=self.font.currentText(),fontweight='bold' if self.bold_axes.isChecked() else 'normal')
        ax.set_xlabel('' if self.hide_xlabel.isChecked() else self.xlabel.text() or xcol,**kw)
        ax.set_ylabel('' if self.hide_ylabel.isChecked() else self.ylabel.text() or (ccol if 'Heatmap' in kind else mode),**kw)
        ax.tick_params(labelsize=self.tick_size.value(),width=self.spine.value()/10,length=self.tick_length.value(),labelbottom=not self.hide_xticks.isChecked(),labelleft=not self.hide_yticks.isChecked())
        for tick in ax.get_xticklabels()+ax.get_yticklabels(): tick.set_fontfamily(self.font.currentText()); tick.set_fontweight('bold' if self.bold_ticks.isChecked() else 'normal')
        for spine in ax.spines.values(): spine.set_linewidth(self.spine.value()/10)
        for side in ('top','right'): ax.spines[side].set_visible(self.full_border.isChecked())
        if 'Heatmap' not in kind:
            if self.grid.isChecked(): ax.set_axisbelow(True); ax.grid(axis='y',alpha=.3)
            if mode=='Fold change vs baseline': ax.axhline(1,color='gray',ls='--')
            if mode=='Within X (%)': ax.set_ylim(0,100)
            low,high=ax.get_ylim(); low=float(self.ymin.text()) if self.ymin.text().strip() else low; high=float(self.ymax.text()) if self.ymax.text().strip() else high
            if not np.isfinite([low,high]).all() or low>=high: raise ValueError('Invalid Y limits')
            ax.set_ylim(low,high)
            if self.ystep.text().strip():
                step=float(self.ystep.text());
                if not np.isfinite(step) or step<=0 or (high-low)/step>200: raise ValueError('Invalid tick interval')
                ax.yaxis.set_major_locator(MultipleLocator(step))
            positions={'Outside right':('center left',(1.02,.5)),'Outside left':('center right',(-.18,.5)),'Above':('lower center',(.5,1.04)),'Below':('upper center',(.5,-.28)),'Upper right':('upper right',None),'Upper left':('upper left',None),'Lower right':('lower right',None),'Lower left':('lower left',None)}
            pos=self.legend_position.currentText()
            if pos!='Hidden':
                loc,anchor=positions[pos]; ax.legend(loc=loc,bbox_to_anchor=anchor,title=ccol,frameon=self.legend_frame.isChecked(),fontsize=self.legend_size.value(),ncol=self.legend_cols.value())
        self.results=pd.DataFrame([{'x_column':xcol,'x_category':a,'composition_column':ccol,'category':c,'n_cells':int(counts.loc[a,c]),'denominator_x':int(denominator.loc[a]),'value':table.loc[a,c],'normalization':mode,'gene':gene if positive in (xcol,ccol) or self.pop_positive.isChecked() else '', 'layer':self.layer.currentText(),'threshold':self.threshold.value(),'positive_only':self.pop_positive.isChecked()} for a in table.index for c in cs])
        if 'Heatmap' in kind:
            self.results['raw_value']=self.results['value']
            self.results['value']=[display.loc[a,c] for a,c in zip(self.results.x_category,self.results.category)]
            self.results['scaling']=self.heat_scale.currentText()
        self.canvas.draw_idle(); self.status.setText(f'{mask.sum():,} eligible cells | pooled cells, not replicate averages | {mode}')

    def plot_embedding(self, stages, times, samples):
        obs = self.obs
        kind = self.kind.currentText()
        flow = kind.startswith('Velocity') and kind != 'Velocity - Gene feature'
        velocity_feature = kind == 'Velocity - Gene feature'
        feature = kind.startswith('FeaturePlot') or velocity_feature or (flow and self.velocity_background.currentText() == 'Gene expression')
        gray = flow and self.velocity_background.currentText() == 'Gray'
        continuous = kind == 'UMAP - Continuous metadata' or (flow and self.velocity_background.currentText() == 'Continuous metadata')
        key = self.embedding.currentText()
        if not key: raise ValueError('No embedding available in adata.obsm.')
        xy = self.adata.obsm[key]
        xy = xy.toarray() if issparse(xy) else np.asarray(xy)
        if xy.ndim != 2 or xy.shape[0] != len(obs) or xy.shape[1] < 2:
            raise ValueError(f'Embedding {key} must have one row per cell and at least two columns.')
        xy = np.asarray(xy[:, :2], dtype=float)
        finite = np.isfinite(xy).all(axis=1)
        cluster_col = self.cluster_col.currentText()
        mask = (obs[self.stage_col].astype(str).isin(stages) & obs[self.time_col].astype(str).isin(times)
                & obs[self.sample_col].astype(str).isin(samples)
                & obs[[self.stage_col,self.time_col,self.sample_col]].notna().all(axis=1)).to_numpy(dtype=bool) & finite
        if self.embedding_cluster_filter.isChecked():
            mask &= (obs[cluster_col].notna() & obs[cluster_col].astype(str).isin(self.order(self.cluster_list))).to_numpy(dtype=bool)
        gene = self.gene.currentText().strip(); layer = self.velocity_key.currentText() if velocity_feature else self.layer.currentText()
        col = self.embedding_color.currentText()
        if feature:
            idx = self.adata.var_names.get_loc(gene)
            if not isinstance(idx,(int,np.integer)): raise ValueError('Gene names must be unique.')
            matrix = self.adata.X if layer == 'X' else self.adata.layers[layer]
            vals = matrix[:,idx]; vals = vals.toarray() if issparse(vals) else vals
            vals = np.asarray(vals,dtype=float).ravel()
            mask &= np.isfinite(vals)
        elif continuous:
            col = self.numeric_color.currentText(); vals = self.numeric_values(col); mask &= np.isfinite(vals)
        elif gray:
            vals = np.full(len(obs), 'selected')
        else:
            vals = obs[col].astype(str).to_numpy(); mask &= obs[col].notna().to_numpy()
        if not mask.any(): raise ValueError('No cells match the embedding filters.')
        self.figure.clear(); self.figure.set_dpi(self.preview_dpi.value())
        w,h=self.width.value()/10,self.height.value()/10
        self.canvas.setFixedSize(round(w*self.preview_dpi.value()),round(h*self.preview_dpi.value()))
        self.figure.set_size_inches(w,h,forward=False)
        ax=self.figure.add_subplot(111)
        size=self.umap_size.value(); alpha=self.alpha.value()/100
        if self.embedding_context.isChecked():
            other=finite & ~mask
            ax.scatter(*xy[other].T,s=size,c='#dddddd',linewidths=0,alpha=.65,rasterized=True)
        if feature or continuous:
            def bound(field, default):
                text=field.text().strip().lower()
                if not text or text == 'auto': return default
                if text.startswith('p'): return float(np.percentile(vals[mask],float(text[1:])))
                return float(text)
            lo=bound(self.feature_min,float(vals[mask].min())); hi=bound(self.feature_max,float(vals[mask].max()))
            if not np.isfinite([lo,hi]).all() or lo>hi: raise ValueError('Invalid color limits.')
            constant = lo==hi
            if constant: hi=lo+max(abs(lo)*1e-6,1e-9)
            inds=np.flatnonzero(mask)
            if self.embedding_sort.isChecked(): inds=inds[np.argsort(vals[inds],kind='stable')]
            dots=ax.scatter(*xy[inds].T,c=vals[inds],s=size,cmap=self.feature_cmap.currentText(),vmin=lo,vmax=hi,alpha=alpha,linewidths=0,rasterized=True)
            if self.feature_labels.currentText()!='Hidden':
                cb=self.figure.colorbar(dots,ax=ax,shrink=.7,pad=.04)
                cb.ax.tick_params(labelsize=self.tick_size.value())
                if self.feature_labels.currentText()=='Min / Max':
                    cb.set_ticks([lo] if constant else [lo,hi]); cb.set_ticklabels(['Constant'] if constant else ['Min','Max'])
            automatic=col if continuous else gene
        elif gray:
            ax.scatter(*xy[mask].T,s=size,c='#999999',alpha=alpha,linewidths=0,rasterized=True)
            automatic='RNA velocity'
        else:
            colors=self.cluster_colors(col)
            names=[c for c in self.categories(col) if np.any(mask & (vals==c))]
            for c in names:
                m=mask & (vals==c)
                ax.scatter(*xy[m].T,s=size,color=colors[c],alpha=alpha,linewidths=0,rasterized=True,label=c)
                if self.embedding_legend.currentText()=='On embedding' and not (self.embedding_cluster_labels.isChecked() and self.cluster_label_column() == col):
                    center=np.median(xy[m],axis=0)
                    ax.text(*center,c,ha='center',va='center',fontsize=self.legend_size.value(),fontweight='bold',bbox=dict(facecolor='white',alpha=.65,edgecolor='none',pad=1))
            if self.embedding_legend.currentText()=='Outside legend':
                handles=[Patch(facecolor=colors[c],label=c) for c in names]
                self.category_legend(ax,handles,col)
            automatic=col
        if flow:
            vectors = self.draw_velocity(ax, key, xy, mask, kind)
            automatic = gene if feature else col if continuous else 'RNA velocity'
        if self.embedding_cluster_labels.isChecked():
            self.draw_cluster_labels(ax, xy, mask)
        ax.set_aspect('auto' if self.embedding_aspect.currentText().startswith('Fill') else 'equal', adjustable='box')
        font=self.font.currentText()
        ax.set_title('' if self.hide_title.isChecked() else self.title.text().replace('{gene}',gene) or automatic,fontsize=self.title_size.value(),fontfamily=font,fontweight='bold' if self.bold_title.isChecked() else 'normal')
        prefix='UMAP' if 'umap' in key.lower() else key.removeprefix('X_')
        kw=dict(fontsize=self.label_size.value(),fontfamily=font,fontweight='bold' if self.bold_axes.isChecked() else 'normal')
        ax.set_xlabel('' if self.hide_xlabel.isChecked() else self.xlabel.text() or prefix+'1',**kw)
        ax.set_ylabel('' if self.hide_ylabel.isChecked() else self.ylabel.text() or prefix+'2',**kw)
        ax.tick_params(bottom=self.embedding_ticks.isChecked(),left=self.embedding_ticks.isChecked(),labelbottom=self.embedding_ticks.isChecked() and not self.hide_xticks.isChecked(),labelleft=self.embedding_ticks.isChecked() and not self.hide_yticks.isChecked(),labelsize=self.tick_size.value(),width=self.spine.value()/10,length=self.tick_length.value())
        for side,spine in ax.spines.items():
            spine.set_linewidth(self.spine.value()/10); spine.set_visible(self.full_border.isChecked() or side in ('left','bottom'))
        low,high=ax.get_ylim(); low=float(self.embedding_ymin.text()) if self.embedding_ymin.text().strip() else low; high=float(self.embedding_ymax.text()) if self.embedding_ymax.text().strip() else high
        if not np.isfinite([low,high]).all() or low>=high: raise ValueError('Invalid Y limits.')
        ax.set_ylim(low,high)
        if self.embedding_ystep.text().strip():
            step=float(self.embedding_ystep.text())
            if not np.isfinite(step) or step<=0 or (high-low)/step>200: raise ValueError('Invalid Y tick interval.')
            ax.yaxis.set_major_locator(MultipleLocator(step))
        self.results=pd.DataFrame({'cell':obs.index.to_numpy()[mask],'embedding':key,'x':xy[mask,0],'y':xy[mask,1],'stage':obs[self.stage_col].to_numpy()[mask],'group':obs[self.time_col].to_numpy()[mask],'sample':obs[self.sample_col].to_numpy()[mask],'value':vals[mask]})
        self.results['color_by']=gene if feature else col
        self.results['layer']=layer if feature else ''
        self.results['plot_type']=self.kind.currentText()
        if flow:
            self.results['velocity_x'] = vectors[mask,0]
            self.results['velocity_y'] = vectors[mask,1]
            self.results['velocity_key'] = self.velocity_key.currentText()
        self.canvas.draw(); self.status.setText(f'{mask.sum():,} selected cells | {key} | '+(f'{gene} | {layer}' if feature else col) + (' | projected full-data velocity; selected-cell field' if flow else ''))

    def cluster_label_column(self):
        col = self.embedding_label_col.currentText()
        return self.cluster_col.currentText() if col == 'Use Clusters tab column' else col

    def draw_cluster_labels(self, ax, xy, mask):
        col = self.cluster_label_column()
        if col not in self.obs:
            return
        series = self.obs[col]
        vals = series.astype(str).to_numpy()
        valid = mask & series.notna().to_numpy() & np.isfinite(xy).all(axis=1)
        for name in self.categories(col):
            points = xy[valid & (vals == name)]
            if not len(points):
                continue
            center = np.median(points, axis=0)
            # Anchor to an observed cell nearest the coordinate-wise median.
            center = points[np.argmin(np.sum((points - center)**2, axis=1))]
            text = ax.text(*center, name, ha='center', va='center',
                           fontsize=self.embedding_label_size.value(),
                           fontweight='bold', color='black', zorder=30, clip_on=True)
            if self.embedding_label_outline.isChecked():
                text.set_path_effects([patheffects.withStroke(linewidth=2.8, foreground='white')])

    def toggle_cluster_labels(self, checked):
        self.embedding_cluster_labels.setChecked(checked)
        self.timer.stop()
        self.plot_data()

    def clear_velocity_cache(self):
        self._velocity_cache.clear()
        self.schedule()

    def draw_velocity(self, ax, key, xy, mask, kind):
        import scvelo as scv
        from scvelo.plotting.velocity_embedding_grid import compute_velocity_on_grid
        from matplotlib.colors import is_color_like
        vkey = self.velocity_key.currentText()
        cache_key = (key, vkey)
        if cache_key not in self._velocity_cache:
            basis = key.removeprefix('X_')
            stored = f'{vkey}_{basis}'
            if stored in self.adata.obsm:
                v = np.asarray(self.adata.obsm[stored], dtype=float)
            else:
                if vkey + '_graph' not in self.adata.uns and vkey + '_graph' not in self.adata.obsp:
                    raise ValueError(f'Missing {vkey}_graph; compute the velocity graph before plotting.')
                # A copy protects the original object. Use an explicit basis alias
                # for custom embeddings such as bc_UMAP.
                work = self.adata.copy()
                alias = 'kinetics_velocity_basis'
                work.obsm['X_' + alias] = xy.copy()
                scv.tl.velocity_embedding(work, basis=alias, vkey=vkey)
                v = np.asarray(work.obsm[f'{vkey}_{alias}'], dtype=float).copy()
            if v.ndim != 2 or v.shape[0] != len(xy) or v.shape[1] < 2:
                raise ValueError('Projected velocity must contain two coordinates per cell.')
            self._velocity_cache[cache_key] = v[:, :2].copy()
        v = self._velocity_cache[cache_key]
        valid = mask & np.isfinite(v).all(axis=1)
        X, V = xy[valid], v[valid]
        if len(X) < 3 or not np.any(np.linalg.norm(V, axis=1)>0):
            raise ValueError('Not enough selected cells with nonzero finite projected velocities.')
        color = self.velocity_color.text().strip() or 'black'
        if not is_color_like(color): raise ValueError('Invalid arrow color.')
        density = self.velocity_density.value()/10
        smooth = self.velocity_smooth.value()/10
        mass = self.velocity_mass.value()/10
        arrow = self.velocity_arrowsize.value()/10
        width = self.velocity_linewidth.value()/10
        scale = self.velocity_scale.value()/10
        if kind == 'Velocity - Cell arrows':
            rng = np.random.default_rng(0)
            ids = rng.choice(len(X), min(len(X), self.velocity_maxcells.value()), replace=False)
            ax.quiver(*X[ids].T, *(V[ids]*scale).T, angles='xy', scale_units='xy', scale=1, color=color, width=.002*width, headwidth=3*arrow, zorder=5)
        else:
            stream = kind == 'Velocity - Streamlines'
            grid, vectors = compute_velocity_on_grid(X, V, density=1 if stream else density, smooth=smooth, min_mass=mass, n_neighbors=min(len(X),self.velocity_neighbors.value()), autoscale=not stream, adjust_for_stream=stream)
            if np.asarray(vectors).size == 0 or not np.isfinite(vectors).any():
                raise ValueError('No grid vectors remain; lower minimum mass or adjust smoothing.')
            if stream:
                ax.streamplot(grid[0], grid[1], np.ma.masked_invalid(vectors[0]), np.ma.masked_invalid(vectors[1]), density=density, color=color, linewidth=width, arrowsize=arrow, maxlength=self.velocity_length.value()/10, zorder=5)
            else:
                ax.quiver(*grid.T, *(vectors*scale).T, angles='xy', scale_units='xy', scale=1, color=color, width=.003*width, headwidth=3*arrow, zorder=5)
        return v

    def plot_menu(self, pos):
        menu=QMenu(self)
        if self.adata is not None and self.kind.currentText().startswith(('UMAP','FeaturePlot','Velocity')):
            action = menu.addAction('Show cluster labels')
            action.setCheckable(True)
            action.setChecked(self.embedding_cluster_labels.isChecked())
            action.toggled.connect(self.toggle_cluster_labels)
            menu.addSeparator()
        for dpi in (150,300,600,1200):
            action=menu.addAction(f'Copy plot ({dpi} DPI)'); action.triggered.connect(lambda _,d=dpi:self.copy_plot(d))
        menu.addSeparator(); menu.addAction('Save figure...',self.save_figure); menu.addAction('Export CSV...',self.save_csv)
        menu.exec_(self.canvas.mapToGlobal(pos))

    def copy_plot(self,dpi=600):
        if self.results is None: return
        try:
            with BytesIO() as buffer:
                self.figure.savefig(buffer,format='png',dpi=dpi,facecolor='white',bbox_inches=None)
                image=QImage.fromData(buffer.getvalue(),'PNG')
                if image.isNull(): raise ValueError('Clipboard image could not be created')
                QApplication.clipboard().setImage(image)
            self.status.setText(f'Current plot copied at {dpi} DPI')
        except Exception as e: QMessageBox.warning(self,'Copy error',str(e))

    def save_figure(self):
        if self.results is None: return
        name,fmt=QFileDialog.getSaveFileName(self,'Save figure',f'{self.gene.currentText()}_kinetics.pdf','PDF (*.pdf);;SVG (*.svg);;PNG (*.png);;TIFF (*.tiff)')
        if not name:return
        if not Path(name).suffix: name+= {'PDF (*.pdf)':'.pdf','SVG (*.svg)':'.svg','PNG (*.png)':'.png','TIFF (*.tiff)':'.tiff'}[fmt]
        try:
            with rc_context({'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.bbox':None}):
                self.figure.savefig(name,dpi=int(self.dpi.currentText()),facecolor='white',bbox_inches=None)
            self.status.setText(f'Saved {name}')
        except Exception as e: QMessageBox.warning(self,'Save error',str(e))

    def save_csv(self):
        if self.results is None:return
        name,_=QFileDialog.getSaveFileName(self,'Export CSV',f'{self.gene.currentText()}_results.csv','CSV (*.csv)')
        if name:
            try: self.results.to_csv(name if name.lower().endswith('.csv') else name+'.csv',index=False)
            except Exception as e: QMessageBox.warning(self,'CSV error',str(e))


# Spyder: first run %gui qt. No preloaded adata is necessary.
if __name__ == '__main__':
    try:
        from IPython import get_ipython
        running_in_ipython = get_ipython() is not None
        if running_in_ipython:
            get_ipython().run_line_magic("gui", "qt")
    except ImportError:
        running_in_ipython = False
    app = QApplication.instance() or QApplication(sys.argv)
    # Always launch the app first. File selection is an explicit user action.
    window = GeneKineticsExplorer()
    window.show()
    if not running_in_ipython:
        sys.exit(app.exec_())
