"""SpectraFit GUI: independent bounded fits sharing a notebook-style model."""
import csv
import os
import sys
import queue
import threading
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from tkinter.font import Font

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import least_squares
from spectrafit.models import regular as sf
from matplotlib import rc_context
from matplotlib.figure import Figure
from matplotlib.widgets import Cursor
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

MODELS = {
    "Gaussian": (sf.gaussian, "area center fwhmg"),
    "Lorentzian": (sf.lorentzian, "area center fwhml"),
    "Voigt": (lambda x,a,c,w,g: a*sf.voigt(x,c,w,g), "area center fwhmv gamma"),
    "Pseudo-Voigt": (sf.pseudovoigt, "area center fwhmg fwhml"),
    "ORCA Gaussian": (sf.orcagaussian, "area center width"),
    "Constant": (sf.constant, "area"),
    "Linear": (sf.linear, "slope intercept"),
}


def estimate(kind, x, spectra, index, center):
    """Estimate editable bounds from a trace and allow for batch intensity changes."""
    y = spectra[:,index]
    span = x[-1]-x[0]
    spacing = np.median(np.diff(np.unique(x)))
    scale = np.max(abs(spectra)) or 1.
    baseline = np.percentile(y, 5)
    level = np.interp(center, x, y)
    height = max(level-baseline, .01*np.ptp(y), scale*1e-8)
    half = baseline + height/2

    def crossing(indices):
        # Walk out from the click and interpolate each half-height crossing.
        px, py = center, level
        for j in indices:
            if y[j] <= half < py:
                return abs(px + (x[j]-px)*(py-half)/(py-y[j]) - center)
            px, py = x[j], y[j]
        return None

    pos = np.searchsorted(x, center)
    left = crossing(range(pos-1,-1,-1))
    right = crossing(range(pos,len(x)))
    if left and right:
        width = left+right
    elif left or right:
        width = 2*(left or right)
    else:
        width = span/8
    width = np.clip(width, min(2*spacing,span), span)
    radius = max(width*1.5, 2*spacing)
    slope = 4*scale/span
    intercept = 2*scale + slope*np.max(abs(x))
    defaults = {
        "center": (center,max(x[0],center-radius),min(x[-1],center+radius)),
        "slope": (0,-slope,slope),
        "intercept": (np.median(y),-intercept,intercept),
    }
    for key, factor in (("fwhmg",1),("fwhml",1),("fwhmv",1),
                        ("width",1/2.35482),("gamma",sf.FWHMV2SIG)):
        w = width*factor
        defaults[key] = (w,w/5,w*4)
    if kind == "Constant":
        defaults["area"] = (max(0,level),0,4*scale)
    elif kind != "Linear":
        # Convert height to area with the actual profile normalization.
        fn, names = MODELS[kind]
        args = [defaults[key][0] for key in names.split()[1:]]
        unit = fn(np.array([center]),1.,*args)[0]
        local = spectra[abs(x-center)<=radius]
        limit = max(height,np.max(abs(local)) if local.size else scale)
        defaults["area"] = (height/unit,0,6*limit/unit)
    return defaults


def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, strict=True)
        headers = next(rows, [])
        if len(headers)<2 or any(not h.strip() for h in headers[1:]):
            raise ValueError("Provide a first column and a header for each intensity column.")
        data = []
        for row in rows:
            if not row:
                continue
            try:
                values = list(map(float,row))
                if len(row)!=len(headers) or not np.isfinite(values).all():
                    raise ValueError
            except ValueError:
                raise ValueError(f"CSV line {rows.line_num} needs {len(headers)} finite numbers.") from None
            data.append(values)
    matrix = np.array(data)
    if len(data)<2 or np.ptp(matrix[:,0])==0:
        raise ValueError("Provide at least two distinct x values.")
    return headers, matrix


def transform(raw, convert, subtract_minimum=False):
    x,y = raw[:,0],raw[:,1:]
    if convert:
        if np.any(x<=0):
            raise ValueError("Conversion requires positive wavelengths.")
        with np.errstate(all="raise"):
            x = 1e7/x
            y = y/x[:,None]**2
    if subtract_minimum:
        # Use the entire trace, so adjusting the fit range keeps the baseline fixed.
        y = y - y.min(axis=0)
    order = np.argsort(x)
    return x[order],y[order]


def standard_errors(result,free):
    """Local least-squares uncertainty with the same scaling as the residual."""
    errors = [""]*len(free)
    dof = result.fun.size-int(free.sum())
    if dof<=0:
        return errors
    try:
        # Normalize columns so differing physical units do not dominate rank tests.
        norms = np.linalg.norm(result.jac,axis=0)
        if not np.all(norms>0):
            return errors
        _,s,vt = np.linalg.svd(result.jac/norms,full_matrices=False)
        if s[-1]<=np.finfo(float).eps*max(result.jac.shape)*s[0]:
            return errors
        se = np.linalg.norm(vt.T/s,axis=1)/norms*np.sqrt(2*result.cost/dof)
        for i,value,active in zip(np.flatnonzero(free),se,result.active_mask):
            if not active and np.isfinite(value):
                errors[i] = value
    except np.linalg.LinAlgError:
        pass
    return errors


def fit(x,y,model):
    # Each entry carries a function and rows of (initial, minimum, maximum).
    values,lo,hi = np.array([p for fn,params in model for p in params]).T.copy()
    free = lo < hi
    if free.sum()>len(np.unique(x)):
        raise ValueError("Too many free parameters for the number of distinct x values.")
    def parts(v):
        values[free] = v
        offset = 0
        for fn,params in model:
            yield fn(x,*values[offset:offset+len(params)])
            offset += len(params)
    scale = np.max(abs(y)) or 1.
    v = values[free]
    if v.size:
        result = least_squares(lambda a:(sum(parts(a))-y)/scale, v,
                               bounds=(lo[free],hi[free]), x_scale="jac", max_nfev=3000)
        if not result.success:
            raise ValueError(result.message)
        v = result.x
    curves = list(parts(v))
    if not np.isfinite(curves).all():
        raise ValueError("Invalid model values.")
    errors = standard_errors(result,free) if v.size else [""]*len(values)
    active = np.zeros(len(values),dtype=int)
    if v.size:
        active[free] = result.active_mask
    return values, curves, errors, active


class PeakCursor(Cursor):
    """Erase the crosshair using the same background as a normal mouse move."""
    def onmove(self,event):
        if event.inaxes is not self.ax:
            self.hide()
        elif self.background is not None:
            super().onmove(event)

    def hide(self):
        if self.linev.get_visible() or self.lineh.get_visible():
            self.linev.set_visible(False)
            self.lineh.set_visible(False)
            if self.background is not None:
                self.canvas.restore_region(self.background)
                self.canvas.blit(self.ax.bbox)


class App(tk.Tk):
    LIMIT_COLOR = "#88451e"

    def __init__(self):
        super().__init__()
        self.title("SpectraFit GUI")
        icon = Path(__file__).with_name("SpectraFit.ico")
        if icon.exists():
            from PIL import Image, ImageTk
            with Image.open(icon) as source:
                self.iconphoto(True,*(ImageTk.PhotoImage(source.ico.getimage(size),master=self)
                                      for size in sorted(source.ico.sizes())))
        self.geometry(f"{min(1140,self.winfo_screenwidth()-40)}x{min(740,self.winfo_screenheight()-90)}")
        self.minsize(910,600)
        self.configure(bg="#122842")
        style = ttk.Style(self)
        style.theme_use("clam")
        style.configure(".", font=("Segoe UI",10),background="#f2f6fa",foreground="#16324b")
        style.configure("TButton",padding=(10,6))
        style.configure("Limits.TButton",foreground=self.LIMIT_COLOR,bordercolor=self.LIMIT_COLOR)
        style.map("Limits.TButton",foreground=[("!disabled",self.LIMIT_COLOR)],
                  bordercolor=[("!disabled",self.LIMIT_COLOR)])
        style.configure("RemoveAll.TButton",foreground="red",bordercolor="red")
        style.map("RemoveAll.TButton",foreground=[("!disabled","red"),("disabled","red")],
                  bordercolor=[("!disabled","red"),("disabled","red")])
        style.configure("Go.TButton",background="#006e71",foreground="white")
        style.map("Go.TButton",background=[("active","#00565c")])
        style.configure("TNotebook.Tab",padding=(22,10))
        # Clear clam's selected-state padding so the label stays in place.
        style.map("TNotebook.Tab",padding=[],background=[("selected","white")],foreground=[("selected","#006e71")])
        style.configure("Treeview",rowheight=27,background="white",fieldbackground="white")
        style.map("Treeview",background=[("selected","white")],foreground=[])
        style.configure("Treeview.Heading",padding=6)
        style.configure("Peak.TLabelframe.Label",font=("Segoe UI",10,"bold"))
        self.raw = None
        self.peaks = []
        self.marks = []
        self.cursor = None
        self.handles = []
        self.plot_background = None
        self.preview = False
        self.rows = []
        self.headers = []
        self.fitted = {}
        self.fitted_labels = []
        self.busy = False
        self.file = tk.StringVar(value="No CSV loaded")
        tk.Label(self,text="SpectraFit GUI",font=("Segoe UI",16,"bold"),fg="white",
                 bg="#122842").pack(anchor="w",padx=20,pady=(10,0))
        tk.Label(self,textvariable=self.file,bg="#122842",fg="#bde3ed").pack(anchor="w",padx=21,pady=(0,10))
        self.tabs = ttk.Notebook(self)
        self.tabs.pack(fill="both",expand=True)
        a,b,c = [ttk.Frame(self.tabs,padding=14) for _ in range(3)]
        for tab,title in zip((a,b,c),("1   Data import","2   Peak selector","3   Fitting results")):
            self.tabs.add(tab,text=title)
        import_controls = self.bar(a)
        bar = ttk.Frame(import_controls)
        bar.grid(row=0,column=0)
        self.button(bar,"Open CSV…",self.load,True)
        self.unit = tk.StringVar(value="Wavelength (nm)")
        self.combo(bar,self.unit,["Wavelength (nm)","Wavenumber (cm⁻¹)"],self.units,21)
        self.convert = tk.BooleanVar()
        self.check = ttk.Checkbutton(import_controls,text="Convert nm to cm⁻¹ and divide intensity by wavenumber²",
                                     variable=self.convert,command=self.units)
        self.check.grid(row=0,column=1,sticky="w",padx=8)
        self.baseline = tk.BooleanVar(value=False)
        self.baseline_check = ttk.Checkbutton(import_controls,
            text="Subtract fixed baseline (minimum intensity of each spectrum)",
            variable=self.baseline,command=self.change_baseline)
        self.baseline_check.grid(row=1,column=0,columnspan=2,sticky="w",pady=(12,0))
        self.overview = self.chart(a,"Open a CSV with x in column 1 and spectrum indices in row 1.")
        bar = self.bar(b)
        exports = ttk.Frame(bar)
        exports.pack(side="right")
        # PNG and Full range share horizontal space at narrow window widths.
        middle = ttk.Frame(bar)
        middle.pack(side="right",expand=True,fill="x")
        toolbar = ttk.Frame(bar)
        toolbar.pack(side="left")
        toolbar.columnconfigure(0,weight=1)
        fields = ttk.Frame(toolbar)
        fields.grid(row=0,column=0,rowspan=2,sticky="nsew")
        fields.rowconfigure((0,1),weight=1)
        selectors = ttk.Frame(fields)
        selectors.grid(row=0,column=0,columnspan=4,sticky="ew",pady=(0,12))
        ttk.Label(selectors,text="Spectrum").pack(side="left")
        self.index = tk.StringVar()
        self.picker = self.combo(selectors,self.index,[],self.select,16)
        self.kind = tk.StringVar(value="Gaussian")
        self.combo(selectors,self.kind,list(MODELS),None,16).pack_configure(side="right")
        ttk.Label(selectors,text="Peak type").pack(side="right")

        self.range_label = tk.StringVar(value="Fit range:")
        ttk.Label(fields,textvariable=self.range_label).grid(row=1,column=0,padx=(0,8))
        self.limits = [tk.StringVar(),tk.StringVar()]
        ttk.Label(fields,text="–").grid(row=1,column=2)
        for col,var in zip((1,3),self.limits):
            fields.columnconfigure(col,weight=1)
            entry = ttk.Entry(fields,width=19,textvariable=var)
            entry.grid(row=1,column=col,sticky="ew",padx=(4,6))
            entry.bind("<Return>",lambda e:self.apply_range())

        def action(row,col,text,command,style="TButton"):
            button = ttk.Button(toolbar,text=text,command=command,style=style)
            button.grid(row=row,column=col,sticky="ew",padx=(0,6),pady=(0,12 if row==0 else 0))
            return button

        action(0,1,"+ Add peak",self.add)
        action(0,2,"Fit preview",lambda:self.run(False),"Go.TButton")
        self.set_limits_button = action(1,1,"Set limits",self.set_limits,"Limits.TButton")
        self.apply_range_button = action(1,2,"Apply range",self.finish_range)
        self.png = ttk.Button(middle,text="Export PNG",command=lambda:self.save_chart("png"))
        self.png.pack(anchor="e",padx=(0,6),pady=(0,12))
        ttk.Button(middle,text="Full range",command=self.reset_range).pack(anchor="w",padx=(0,6))
        self.svg = ttk.Button(exports,text="Export SVG",command=lambda:self.save_chart("svg"))
        self.svg.pack(fill="x",pady=(0,12))
        self.preview_export = ttk.Button(exports,text="Export preview CSV",command=self.save_preview_csv)
        self.preview_export.pack(fill="x")
        self.drag_mode = tk.BooleanVar()
        self.dragging = None
        self.note = tk.StringVar()
        ttk.Label(b,textvariable=self.note).pack(side="bottom",anchor="w",pady=6)
        panel = tk.Frame(b,width=524,bg="#f2f6fa",padx=7,pady=7,
                         highlightthickness=1,highlightbackground="#70869b",highlightcolor="#70869b")
        panel.pack(side="right",fill="y",padx=(10,0))
        panel.pack_propagate(False)
        summary = ttk.Frame(panel)
        summary.pack(fill="x")
        self.peak_count = tk.StringVar(value="0 peaks")
        ttk.Label(summary,textvariable=self.peak_count).pack(side="left")
        self.show_sum = tk.BooleanVar(value=True)
        self.sum_control = ttk.Checkbutton(summary,text="Show total fit",variable=self.show_sum,
                                           command=self.refresh_preview,state="disabled")
        self.remove_all_button = ttk.Button(summary,text="Remove all",style="RemoveAll.TButton",
                                            command=self.remove_all_peaks,state="disabled")
        self.remove_all_button.pack(side="right")
        self.sum_control.pack(side="right",padx=10)
        ttk.Label(panel,text="Double-click a peak to estimate its values and bounds.\nCheck Fix to hold a parameter at its initial value.\nWidths must stay positive.",justify="left").pack(anchor="w",pady=6)
        scroll = ttk.Scrollbar(panel)
        scroll.pack(side="right",fill="y")
        view = tk.Canvas(panel,bg="#f2f6fa",highlightthickness=0,yscrollcommand=scroll.set)
        view.pack(fill="both",expand=True)
        scroll.configure(command=view.yview)
        self.editor = ttk.Frame(view)
        window = view.create_window(0,0,anchor="nw",window=self.editor)
        view.bind("<Configure>",lambda e:view.itemconfigure(window,width=e.width))
        self.editor.bind("<Configure>",lambda e:view.configure(scrollregion=view.bbox("all")))
        self.view = view
        readout = ttk.Frame(b,padding=(0,4))
        readout.pack(side="bottom",fill="x")
        self.coordinates = [tk.StringVar(value="—") for _ in range(2)]
        self.axis_labels = []
        for col,value in enumerate(self.coordinates):
            readout.columnconfigure(col,weight=1,uniform="coordinates")
            label = ttk.Label(readout)
            label.grid(row=0,column=col)
            self.axis_labels.append(label)
            ttk.Label(readout,textvariable=value,foreground="#ae1821",
                      font=("Consolas",11,"bold")).grid(row=1,column=col)
        self.detail = self.chart(b,"Import spectra to begin.")
        self.detail.mpl_connect("draw_event",self.cache_plot)
        self.detail.mpl_connect("resize_event",self.invalidate_plot)
        self.detail.mpl_connect("motion_notify_event",self.update_coordinates)
        self.detail.mpl_connect("axes_leave_event",lambda e:self.update_coordinates())
        self.detail.mpl_connect("figure_leave_event",self.leave_plot)
        self.detail.mpl_connect("button_press_event",self.clicked)
        self.detail.mpl_connect("motion_notify_event",self.move_limit)
        self.detail.mpl_connect("button_release_event",self.release_limit)
        self.detail.mpl_connect("axes_enter_event",lambda e:self.detail.get_tk_widget().configure(cursor="crosshair"))
        self.detail.mpl_connect("axes_leave_event",lambda e:self.detail.get_tk_widget().configure(cursor=""))
        bar = self.bar(c)
        self.button(bar,"Fit all spectra",lambda:self.run(True),True)
        self.export = self.button(bar,"Export CSV",self.save_csv)
        self.export.configure(state="disabled")
        self.include_errors = tk.BooleanVar()
        ttk.Checkbutton(bar,text="Include fitting errors",variable=self.include_errors,
                        command=self.update_columns).pack(side="left")
        self.status = tk.StringVar()
        ttk.Label(bar,textvariable=self.status).pack(side="left",padx=8)
        self.table = ttk.Treeview(c,show="headings")
        self.table.tag_configure("warning",foreground="#c00000")
        self.result_font = Font(self,font=style.lookup("Treeview","font"))
        for axis,side in [("horizontal","bottom"),("vertical","right")]:
            key = axis[0].replace("h","x").replace("v","y")
            sb = ttk.Scrollbar(c,orient=axis,command=getattr(self.table,key+"view"))
            sb.pack(side=side,fill=key)
            self.table.configure(**{key+"scrollcommand":sb.set})
        self.table.pack(fill="both",expand=True)
        self.changed()

    def bar(self,parent):
        frame = ttk.Frame(parent)
        frame.pack(fill="x",pady=(0,12))
        return frame

    def button(self,parent,text,command,primary=False):
        btn = ttk.Button(parent,text=text,command=command,style="Go.TButton" if primary else "TButton")
        btn.pack(side="left",padx=(0,8))
        return btn

    def combo(self,parent,var,choices,action,width):
        box = ttk.Combobox(parent,textvariable=var,values=choices,state="readonly",width=width)
        box.pack(side="left",padx=6)
        if action:
            box.bind("<<ComboboxSelected>>",lambda e:action())
        return box

    def chart(self,parent,hint):
        canvas = FigureCanvasTkAgg(Figure(figsize=(5,4),layout="constrained"),master=parent)
        canvas.get_tk_widget().pack(fill="both",expand=True)
        canvas.figure.text(.5,.5,hint,ha="center",color="#456078",wrap=True)
        return canvas

    def update_coordinates(self,event=None):
        if (event is None or self.cursor is None or event.inaxes is not self.cursor.ax
                or event.xdata is None or event.ydata is None):
            if self.coordinates[0].get()!="—":
                for value in self.coordinates:
                    value.set("—")
            return
        self.coordinates[0].set(f"{event.xdata:.9g}")
        self.coordinates[1].set(f"{event.ydata:.8g}")

    def leave_plot(self,event):
        self.update_coordinates()
        if self.cursor:
            self.cursor.hide()

    def invalidate_plot(self,event=None):
        self.plot_background = None
        if self.cursor:
            self.cursor.background = None

    def cache_plot(self,event):
        # TkAgg copies the finished frame to Tk after draw_event. Paint the
        # interactive artists here, before the cursor captures its background.
        if event.canvas is not self.detail or event.canvas.is_saving() or not (self.cursor or self.handles):
            return
        self.plot_background = self.detail.copy_from_bbox(self.detail.figure.bbox)
        self.draw_overlays()

    def draw_overlays(self):
        ax = self.dots.axes
        if self.handles:
            for line,tag in self.handles:
                ax.draw_artist(line)
                ax.draw_artist(tag)
        elif self.dot_labels:
            ax.draw_artist(self.dots)
            for label in self.dot_labels:
                ax.draw_artist(label)

    def refresh_overlays(self):
        if self.plot_background is None:
            self.detail.draw_idle()
            return
        self.detail.restore_region(self.plot_background)
        self.draw_overlays()
        if self.cursor:
            # The next cursor move must restore the newly drawn markers.
            self.cursor.clear(None)
            self.cursor.hide()
            self.update_coordinates()
        self.detail.blit()

    def refresh_preview(self):
        if self.preview:
            self.plot(self.detail,self.preview_curves)

    def plot(self,canvas,curves=None):
        if canvas is self.detail:
            self.invalidate_plot()
            self.handles = []
            self.dragging = None
            if self.cursor:
                self.cursor.disconnect_events()
                self.cursor = None
        fig = canvas.figure
        fig.clear()
        ax = fig.subplots()
        ax.grid(color="#e0e9ef")
        ax.set_axisbelow(True)
        ax.spines[["top","right"]].set_visible(False)
        ax.set_xlabel("Wavenumber (cm⁻¹)" if self.wave else "Wavelength (nm)")
        ax.set_ylabel("Intensity / wavenumber²" if self.convert.get() else "Intensity")
        if canvas is self.overview:
            from matplotlib import colormaps
            for i,name in enumerate(self.names):
                ax.plot(self.full_x,self.full_y[:,i],lw=1,color=colormaps["viridis"](i/max(1,len(self.names)-1)),label=name)
            if len(self.names)<=10:
                ax.legend()
            ax.set_title(f"All spectra   ·   {len(self.names)} traces",loc="left")
        else:
            i = self.picker.current()
            self.update_coordinates()
            self.axis_labels[0].configure(text=ax.get_xlabel())
            self.axis_labels[1].configure(text=ax.get_ylabel())
            ax.set_title("Spectrum   "+self.names[i],loc="left",parse_math=False)
            editing = self.drag_mode.get()
            x,y = (self.full_x,self.full_y) if editing else (self.x,self.y)
            self.measured, = ax.plot(x,y[:,i],color="#23476a",lw=1.5,label="Measured")
            self.preview_curves = curves
            if curves:
                if len(curves)>1 and self.show_sum.get():
                    ax.plot(self.x,sum(curves),color="#db542d",lw=2,label="Total fit (sum)")
                for j,curve in enumerate(curves,1):
                    kind = self.peaks[j-1][0]
                    ax.plot(self.x,curve,"--",label=f"P{j} {kind}",lw=1.7)
                if len(curves)<=10:
                    ax.legend()
            self.preview = bool(curves)
            lo,hi = self.interval
            points = {j:m for j,m in enumerate(self.marks,1)
                      if m is not None and (editing or lo<=m[0]<=hi)}
            mx,my = zip(*points.values()) if points else ([],[])
            self.dots = ax.scatter(mx,my,s=54,animated=not editing,
                                   color="red",edgecolors="white",linewidths=.8,zorder=6)
            ax.autoscale_view()
            if not editing:
                ax.set_xlim(*self.interval)
            ax.set_autoscale_on(False)
            self.dot_labels = []
            for number,point in points.items():
                self.label_dot(number,point)
            if editing:
                for value,label,align in zip(self.interval,("Min","Max"),("right","left")):
                    line = ax.axvline(value,color=self.LIMIT_COLOR,lw=2.2,zorder=7,animated=True)
                    tag = ax.text(value,.98,label,transform=ax.get_xaxis_transform(),
                                  ha=align,va="top",color="white",fontsize=9,zorder=8,animated=True,
                                  bbox=dict(facecolor=self.LIMIT_COLOR,edgecolor="none",pad=2))
                    self.handles.append((line,tag))
            else:
                self.cursor = PeakCursor(ax,useblit=True,color="red",linewidth=.9)
        canvas.draw_idle()

    def label_dot(self,number,point):
        ax = self.dots.axes
        left = point[0] > np.mean(ax.get_xlim())
        label = ax.annotate(f"P{number}",point,xytext=(-8 if left else 8,0),
                            textcoords="offset points",va="center",animated=self.dots.get_animated(),
                            ha="right" if left else "left",fontsize=9,
                            color="#ae1821",fontweight="bold",zorder=9,
                            bbox=dict(facecolor="white",edgecolor="none",alpha=.85,pad=1))
        self.dot_labels.append(label)

    def load(self):
        path = filedialog.askopenfilename(filetypes=[("CSV","*.csv")])
        if path:
            try:
                self.open_file(path)
            except Exception as exc:
                messagebox.showerror("Import failed",str(exc))

    def open_file(self,path):
        headers,self.raw = read_csv(path)
        self.names = headers[1:]
        self.file.set(f"{Path(path).name}    /    {len(self.names)} spectra    /    {len(self.raw)} points each")
        self.picker.configure(values=self.names)
        self.picker.current(0)
        self.convert.set(False)
        self.baseline.set(False)
        label = headers[0].lower()
        self.unit.set("Wavenumber (cm⁻¹)" if "cm" in label or "wavenumber" in label else "Wavelength (nm)")
        self.units()

    def units(self):
        native = self.unit.get().startswith("Wavenumber")
        self.check.configure(state="disabled" if native else "normal")
        if native:
            self.convert.set(False)
        if self.raw is None:
            return
        try:
            self.full_x,self.full_y = transform(self.raw,self.convert.get(),self.baseline.get())
        except (ValueError,FloatingPointError) as exc:
            self.convert.set(False)
            messagebox.showerror("Conversion failed",str(exc))
            return
        self.wave = native or self.convert.get()
        self.interval = None
        self.drag_mode.set(False)
        self.dragging = None
        self.samples = np.unique(self.full_x)
        self.peaks.clear()
        self.marks.clear()
        self.reset_range()
        self.rebuild()
        self.plot(self.overview)

    def change_baseline(self):
        if self.raw is None:
            return
        self.full_x,self.full_y = transform(self.raw,self.convert.get(),self.baseline.get())
        lo,hi = self.interval
        start = self.full_x.searchsorted(lo)
        end = self.full_x.searchsorted(hi,side="right")
        self.y = self.full_y[start:end]
        self.preview = False
        self.changed()
        self.plot(self.overview)
        self.plot(self.detail)

    def reset_range(self):
        if self.raw is None:
            return
        for var,value in zip(self.limits,self.full_x[[0,-1]]):
            var.set(str(float(value)))
        self.apply_range()

    def apply_range(self):
        if self.raw is None:
            return False
        try:
            lo,hi = (float(var.get()) for var in self.limits)
            if not self.full_x[0] <= lo < hi <= self.full_x[-1]:
                raise ValueError
            start = self.full_x.searchsorted(lo)
            end = self.full_x.searchsorted(hi,side="right")
            if end-start < 2 or self.full_x[start]==self.full_x[end-1]:
                raise ValueError
        except ValueError:
            messagebox.showerror("Invalid fit range",
                f"Choose increasing limits between {self.full_x[0]} and {self.full_x[-1]} "
                "that include at least two distinct data points.")
            return False
        if self.interval != (lo,hi):
            self.interval = lo,hi
            self.x,self.y = self.full_x[start:end],self.full_y[start:end]
            had_preview = self.preview
            self.preview = False
            self.changed()
            if self.drag_mode.get() and self.handles and not had_preview:
                # The measured trace still spans the full axis in this mode.
                for (line,tag),value in zip(self.handles,self.interval):
                    line.set_xdata([value,value])
                    tag.set_x(value)
                self.refresh_overlays()
                # After resizing with an interior range, constrained layout may
                # need extra space once the Max label returns to the right edge.
                max_tag = self.handles[1][1]
                if max_tag.get_bbox_patch().get_window_extent().x1 > self.detail.figure.bbox.x1:
                    self.detail.draw_idle()
            else:
                self.plot(self.detail)
            self.note.set(f"Fit range includes {len(self.x)} points. Existing peak settings are preserved.")
        return True

    def show_fitted(self):
        result = self.fitted.get(self.picker.current())
        for j,label in enumerate(self.fitted_labels):
            if result is None:
                label.configure(text="—",foreground="#64748b")
            else:
                values,active = result
                label.configure(text=f"{values[j]:.8g}",
                                foreground="#c00000" if active[j] else "#16324b")

    def clear_preview_exports(self):
        self.preview_data = None
        self.preview_export.configure(state="disabled")
        self.png.configure(state="disabled")
        self.svg.configure(state="disabled")

    def select(self):
        self.show_fitted()
        self.clear_preview_exports()
        self.note.set("Choose a model and add peaks, then fit the preview.")
        if self.preview or self.drag_mode.get() or not self.cursor:
            self.plot(self.detail)
            return
        # Switching traces preserves the x range, marker positions and editor.
        self.invalidate_plot()
        self.cursor.hide()
        self.update_coordinates()
        i = self.picker.current()
        ax = self.measured.axes
        self.measured.set_ydata(self.y[:,i])
        ax.set_title("Spectrum   "+self.names[i],loc="left",parse_math=False)
        ax.relim(visible_only=True)
        # relim() skips scatter collections. Keep marks from other traces visible.
        if self.dot_labels:
            ax.update_datalim(self.dots.get_offsets())
        ax.set_autoscaley_on(True)
        ax.autoscale_view(scalex=False)
        ax.set_autoscaley_on(False)
        self.detail.draw_idle()

    def changed(self,*args):
        self.clear_preview_exports()
        self.clear_fitted()
        if self.rows:
            self.status.set("Inputs changed. Table and CSV show the last batch fit.")
        else:
            self.status.set("Set peaks in tab 2, then fit all spectra.")
        self.note.set("Fit preview to see the current model.")
        if self.preview:
            self.plot(self.detail)

    def clear_fitted(self):
        if self.fitted:
            self.fitted.clear()
            self.show_fitted()

    def update_columns(self):
        self.visible = [i for i,name in enumerate(self.headers)
                        if self.include_errors.get() or not (name.endswith("_SE") or name=="RMSE")]
        self.table.configure(displaycolumns=[self.headers[i] for i in self.visible])

    def set_limits(self):
        if not self.apply_range():
            return
        if not self.drag_mode.get():
            self.drag_mode.set(True)
            self.select()
        self.note.set("Drag either brown line. Click Apply range to zoom in and select peaks.")

    def finish_range(self):
        if self.apply_range() and self.drag_mode.get():
            self.drag_mode.set(False)
            self.detail.get_tk_widget().configure(cursor="")
            self.plot(self.detail,self.preview_curves)
            self.note.set(f"Fit range includes {len(self.x)} points. Existing peak settings are preserved.")

    def near_limit(self,event):
        distances = []
        for line,tag in self.handles:
            px = line.get_transform().transform((line.get_xdata()[0],0))[0]
            distances.append(0 if tag.contains(event)[0] else abs(event.x-px))
        return int(np.argmin(distances)) if min(distances)<=9 else None

    def move_limit(self,event):
        if not self.handles:
            return
        if self.dragging is None:
            cursor = "sb_h_double_arrow" if self.near_limit(event) is not None else ""
            widget = self.detail.get_tk_widget()
            if str(widget.cget("cursor"))!=cursor:
                widget.configure(cursor=cursor)
            return
        # Use pixel coordinates even when dragging beyond the axes.
        index = self.dragging
        line,tag = self.handles[index]
        x = line.axes.transData.inverted().transform((event.x,event.y))[0]
        samples = self.samples
        lo,hi = self.interval
        # Always keep two distinct samples between the inclusive limits.
        if index==0:
            high = samples.searchsorted(hi,side="right")-2
            value = np.clip(x,samples[0],samples[high])
        else:
            low = samples.searchsorted(lo)+1
            value = np.clip(x,samples[low],samples[-1])
        if value==line.get_xdata()[0]:
            return
        self.limits[index].set(str(float(value)))
        line.set_xdata([value,value])
        tag.set_x(value)
        self.refresh_overlays()

    def release_limit(self,event):
        if self.dragging is not None and event.button==1:
            self.dragging = None
            self.apply_range()

    def clicked(self,event):
        if self.drag_mode.get():
            if event.button==1:
                self.dragging = self.near_limit(event)
                if self.dragging is not None:
                    for var,value in zip(self.limits,self.interval):
                        var.set(str(value))
            return
        if (event.button==1 and event.dblclick and event.xdata is not None and self.raw is not None
                and self.x[0]<=event.xdata<=self.x[-1]):
            self.add(event.xdata,event.ydata)

    def add(self,center=None,click_y=None):
        if self.raw is None:
            return messagebox.showinfo("Data required","Open a CSV in Data import first.")
        if not self.apply_range() or (click_y is not None and not self.x[0]<=center<=self.x[-1]):
            return
        kind = self.kind.get()
        y = self.y[:,self.picker.current()]
        low,high = self.x[[0,-1]]
        width = (high-low)/8
        if center is None:
            weights = abs(y).copy()
            for _,fields in self.peaks:
                if "center" in fields:
                    try:
                        weights *= 1-np.exp(-((self.x-float(fields["center"][0].get()))/width)**2)
                    except ValueError:
                        pass
            center = self.x[weights.argmax()]
        center = np.clip(center,low,high)
        defaults = estimate(kind,self.x,self.y,self.picker.current(),center)
        fields = {}
        for name in MODELS[kind][1].split():
            vals = defaults[name]
            fields[name] = [tk.StringVar(value="" if v=="" else f"{v:.10g}") for v in vals]
            fields[name].append(tk.BooleanVar(value=False))
            for var in fields[name]:
                var.trace_add("write",self.changed)
        self.peaks.append((kind,fields))
        self.marks.append(None if click_y is None else (center,click_y))
        if self.preview or self.handles or (click_y is not None and
                not self.dots.axes.dataLim.ymin <= click_y <= self.dots.axes.dataLim.ymax):
            # Removing fit curves or expanding the vertical scale needs new axes.
            self.plot(self.detail)
        elif click_y is not None:
            self.dots.set_offsets(np.vstack((self.dots.get_offsets(),self.marks[-1])))
            self.label_dot(len(self.peaks),self.marks[-1])
            self.refresh_overlays()
        self.rebuild(append=True)
        self.editor.update_idletasks()
        self.view.yview_moveto(1)

    def remove(self,i):
        self.peaks.pop(i)
        self.marks.pop(i)
        self.plot(self.detail)
        self.rebuild()

    def remove_all_peaks(self):
        self.peaks.clear()
        self.marks.clear()
        self.plot(self.detail)
        self.rebuild()

    def rebuild(self,append=False):
        count = sum(kind not in ("Constant","Linear") for kind,_ in self.peaks)
        backgrounds = len(self.peaks)-count
        summary = f"{count} peak" + ("" if count==1 else "s")
        if backgrounds:
            summary += f" + {backgrounds} background" + ("" if backgrounds==1 else "s")
        self.peak_count.set(summary)
        self.remove_all_button.configure(state="normal" if self.peaks else "disabled")
        self.sum_control.configure(state="normal" if len(self.peaks)>1 else "disabled")
        if not append:
            self.fitted_labels.clear()
            for widget in self.editor.winfo_children():
                widget.destroy()
        start = len(self.peaks)-1 if append else 0
        for i in range(start,len(self.peaks)):
            kind,fields = self.peaks[i]
            hint = {"ORCA Gaussian":"   (area = peak height)", "Constant":"   (area = background level)"}.get(kind,"")
            card = ttk.LabelFrame(self.editor,text=f"P{i+1}   {kind}{hint}",padding=6,style="Peak.TLabelframe")
            card.pack(fill="x",pady=5)
            ttk.Button(card,text="Remove",command=lambda j=i:self.remove(j),width=8).grid(row=0,column=0)
            for k in range(2,5):
                card.columnconfigure(k,weight=1,uniform="values")
            for k,title in enumerate(["Fitted","Initial","Minimum","Maximum","Fix"],1):
                ttk.Label(card,text=title).grid(row=0,column=k)
            for j,(name,variables) in enumerate(fields.items(),1):
                ttk.Label(card,text=name).grid(row=j,column=0,sticky="w")
                fitted = ttk.Label(card,text="—",width=15,anchor="e",font=("Consolas",9),foreground="#64748b")
                fitted.grid(row=j,column=1,padx=(0,4))
                self.fitted_labels.append(fitted)
                initial,minimum,maximum,fixed = variables
                entries = []
                for k,var in enumerate((initial,minimum,maximum),2):
                    entry = ttk.Entry(card,textvariable=var,width=6)
                    entry.grid(row=j,column=k,padx=2,pady=2,sticky="ew")
                    entries.append(entry)
                def update_bounds(flag=fixed,bounds=entries[1:]):
                    for entry in bounds:
                        entry.configure(state="disabled" if flag.get() else "normal")
                ttk.Checkbutton(card,variable=fixed,command=update_bounds).grid(row=j,column=5)
                update_bounds()
        self.changed()

    def model(self):
        if not self.peaks:
            raise ValueError("Add at least one peak in Peak selector.")
        columns = ["Spectrum index"]
        model = []
        for i,(kind,fields) in enumerate(self.peaks,1):
            params = []
            for name,variables in fields.items():
                label = f"P{i}_{kind.replace(' ','_')}_{name}"
                columns.append(label)
                try:
                    initial,minimum,maximum,fixed = variables
                    v = float(initial.get())
                    if fixed.get():
                        l = h = v
                    else:
                        l = float(minimum.get().strip() or "-inf")
                        h = float(maximum.get().strip() or "inf")
                    if not np.isfinite(v) or not l<=v<=h:
                        raise ValueError
                except ValueError:
                    raise ValueError(f"{label} needs a finite initial value within its bounds.") from None
                if name.startswith("fwhm") or name in ("width","gamma"):
                    if l<=0:
                        raise ValueError(f"{label} requires a positive minimum.")
                params.append((v,l,h))
            model.append((MODELS[kind][0],params))
        return columns,model

    def run(self,batch):
        if self.busy:
            return
        if self.raw is not None and not self.apply_range():
            return
        try:
            columns,model = self.model()
        except ValueError as exc:
            return messagebox.showerror("Check the peak settings",str(exc))
        headers = columns+[name+"_SE" for name in columns[1:]]+["RMSE","Status"]
        if batch:
            self.clear_fitted()
            self.export.configure(state="disabled")
            self.rows.clear()
            self.table.delete(*self.table.get_children())
            self.table.configure(displaycolumns="#all")
            self.headers = headers
            self.table.configure(columns=self.headers)
            self.update_columns()
            for col in self.table["columns"]:
                self.table.heading(col,text=col)
                self.table.column(col,width=max(145,len(col)*9),stretch=False)
        else:
            self.clear_preview_exports()
        indices = range(len(self.names)) if batch else [self.picker.current()]
        x,y = self.x,self.y
        messages = queue.Queue()
        stop = threading.Event()
        def worker():
            for i in indices:
                if stop.is_set():
                    break
                try:
                    vals,curves,errors,active = fit(x,y[:,i],model)
                    hits = [f"{name} {'minimum' if side<0 else 'maximum'}"
                            for name,side in zip(columns[1:],active) if side]
                    rmse = np.sqrt(np.mean((sum(curves)-y[:,i])**2))
                    vals = list(vals)+errors+[rmse]
                    messages.put((i,vals,None if batch else curves,None,hits,active))
                except Exception as exc:
                    messages.put((i,None,None,str(exc) or "Fit failed",[],None))
            messages.put(None)

        self.busy = True
        popup = tk.Toplevel(self)
        popup.title("Fitting spectra")
        popup.transient(self)
        popup.protocol("WM_DELETE_WINDOW",stop.set)
        popup.geometry(f"+{self.winfo_rootx()+280}+{self.winfo_rooty()+190}")
        progress = ttk.Progressbar(popup,length=310,maximum=len(indices))
        progress.pack(padx=22,pady=18)
        ttk.Button(popup,text="Stop after current spectrum",command=stop.set).pack(pady=(0,12))
        popup.grab_set()
        def poll():
            while not messages.empty():
                msg = messages.get_nowait()
                if msg is None:
                    popup.destroy()
                    self.busy = False
                    if batch:
                        failures = len(self.table.tag_has("failed"))
                        warnings = len(self.table.tag_has("warning"))
                        self.status.set(f"{len(self.rows)} of {len(indices)} processed   ·   "
                                        f"{warnings} with limit warnings   ·   {failures} failed")
                        if self.rows:
                            self.export.configure(state="normal")
                    return
                i,values,curves,error,hits,active = msg
                if error:
                    self.fitted.pop(i,None)
                else:
                    self.fitted[i] = (values[:len(active)],active)
                if i==self.picker.current():
                    self.show_fitted()
                progress["value"] = i+1 if batch else 1
                tag,status = "ok","OK"
                if error:
                    tag,status = "failed","Failed — "+error
                elif hits:
                    tag,status = "warning","Warning — "+", ".join(hits)
                row = [self.names[i]]+ ([""]*(len(headers)-2) if error else values)+[status]
                if batch:
                    self.rows.append(row)
                    width = self.result_font.measure(status)+24
                    if width>self.table.column("Status","width"):
                        self.table.column("Status",width=width)
                    self.table.insert("","end",tags=(tag,),values=[row[0]]+[f"{v:.9g}" if v!="" else "" for v in row[1:-1]]+[status])
                elif error:
                    self.note.set(error)
                else:
                    self.plot(self.detail,curves)
                    self.png.configure(state="normal")
                    self.svg.configure(state="normal")
                    self.preview_data = headers,row
                    self.preview_export.configure(state="normal")
                    self.note.set(f"Preview RMSE   {values[-1]:.6g}     ·     Export preview CSV includes fitted values and standard errors.")
            self.after(40,poll)
        threading.Thread(target=worker,daemon=True).start()
        self.after(40,poll)

    def save_chart(self,fmt):
        path = filedialog.asksaveasfilename(defaultextension="."+fmt,filetypes=[(fmt.upper(),"*."+fmt)])
        if path:
            try:
                self.dots.set_visible(False)
                for label in self.dot_labels:
                    label.set_visible(False)
                self.cursor.lineh.set_visible(False)
                self.cursor.linev.set_visible(False)
                with rc_context({"svg.fonttype":"none"}):
                    self.detail.figure.savefig(path,format=fmt,dpi=220,bbox_inches="tight")
            except Exception as exc:
                messagebox.showerror(f"{fmt.upper()} export failed",str(exc))
            finally:
                self.dots.set_visible(True)
                for label in self.dot_labels:
                    label.set_visible(True)
                self.invalidate_plot()
                self.detail.draw_idle()

    def save_csv(self):
        self.write_csv(self.headers,self.rows,self.visible)

    def save_preview_csv(self):
        if self.preview_data:
            headers,row = self.preview_data
            self.write_csv(headers,[row],range(len(headers)))

    def write_csv(self,headers,rows,visible):
        path = filedialog.asksaveasfilename(defaultextension=".csv",filetypes=[("CSV","*.csv")])
        if path:
            try:
                with open(path,"w",encoding="utf-8-sig",newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow([headers[i] for i in visible])
                    for row in rows:
                        writer.writerow([row[i] for i in visible])
            except OSError as exc:
                messagebox.showerror("CSV export failed",str(exc))


if __name__=="__main__":
    App().mainloop()
