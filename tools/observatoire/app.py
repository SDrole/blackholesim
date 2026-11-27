"""Local BlackHoleSim scientific test monitor. Run with Python and Tk 8.6+."""
import argparse
from pathlib import Path
import queue
import subprocess
import threading
import time
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from measurements import LABEL, LIMITS, REGIONS, Record, number
from plots import FieldMap, Trace
from runner import DEFAULT_BUILD, EXTRA, NAMES, ROOT, Worker, discover


BG, PANEL, TEXT, MUTED = "#edf1ef", "#ffffff", "#173338", "#526b6c"
ACCENT, DARK = "#117660", "#112730"
ALL = "Campagne CTest complète"
STATUS = {"En attente":"○", "En cours":"●", "Réussi":"✓", "Échec":"×", "Interrompu":"■", "Non exécuté":"–"}


def label(parent,text="",size=10,color=TEXT,bg=PANEL,bold=False,**kw):
    return tk.Label(parent,text=text,bg=bg,fg=color,anchor="w",
                    font=("Segoe UI",size,"bold" if bold else "normal"),**kw)


def tree(parent,columns,widths):
    frame=ttk.Frame(parent)
    frame.pack(fill="both",expand=True)
    view=ttk.Treeview(frame,columns=columns,show="headings",selectmode="browse")
    for col,width in zip(columns,widths):
        view.heading(col,text=col)
        view.column(col,width=width,minwidth=45)
    scroll=ttk.Scrollbar(frame,command=view.yview)
    view.configure(yscrollcommand=scroll.set)
    scroll.pack(side="right",fill="y")
    view.pack(side="left",fill="both",expand=True)
    return view


def clock(seconds):
    m,s=divmod(int(max(0,seconds)),60)
    return f"{m:02d}:{s:02d}"


class Observatory:
    def __init__(self,root,build):
        self.root,self.build=root,build
        self.tests,self.env=discover(build)
        self.records={}
        self.events=queue.Queue()
        self.worker=None
        self.active=self.selected=""
        self.group_log=[]
        self.command=""
        self.last_draw=None
        self.auto_curve=True
        self.log_offset=0
        self.closing=False
        self.start_time=self.end_time=None
        self.follow=tk.BooleanVar(value=True)
        self.programs={ALL:list(self.tests)}
        for key in self.tests:
            self.programs[f"{key.split('_')[1].upper()}  ·  {NAMES.get(key,key)}"]=[key]
        if self.tests.get("grmhd_s7_loop_smoke"):
            self.programs.update({f"S7  ·  {NAMES[k]}":[k] for k in EXTRA})
        self.style()
        self.layout()
        self.plan()
        self.root.protocol("WM_DELETE_WINDOW",self.close)
        self.root.after(80,self.poll)

    def style(self):
        root=self.root
        root.title("BlackHoleSim · Observatoire GRMHD")
        root.configure(bg=BG)
        root.geometry(f"{min(1420,int(root.winfo_screenwidth()*.93))}x{min(890,int(root.winfo_screenheight()*.86))}")
        root.minsize(870,600)
        s=ttk.Style(root); s.theme_use("clam")
        s.configure(".",font=("Segoe UI",10),background=PANEL,foreground=TEXT)
        s.configure("TButton",padding=(11,6),borderwidth=1,background=PANEL)
        s.configure("Run.TButton",background=ACCENT,foreground="white",font=("Segoe UI",10,"bold"))
        s.map("Run.TButton",background=[("disabled","#afc6bd"),("active","#095e4e")])
        s.configure("TCombobox",padding=5,fieldbackground=PANEL)
        s.map("TCombobox",fieldbackground=[("readonly",PANEL)])
        s.configure("Treeview",background=PANEL,fieldbackground=PANEL,rowheight=25,borderwidth=0)
        s.map("Treeview",background=[("selected","#d8eee6")],foreground=[("selected",TEXT)])
        s.configure("Treeview.Heading",background="#f0f4f2",font=("Segoe UI",9,"bold"),padding=4)
        s.configure("TNotebook",background=BG,borderwidth=0)
        s.configure("TNotebook.Tab",padding=(14,7),background=BG)
        s.map("TNotebook.Tab",background=[("selected",PANEL)],foreground=[("selected",ACCENT)])
        s.configure("TProgressbar",background="#28ad88",troughcolor="#dce6e1",borderwidth=0)

    def layout(self):
        root=self.root
        head=tk.Frame(root,bg=DARK,padx=19,pady=10);head.pack(fill="x")
        mark=tk.Canvas(head,bg=DARK,highlightthickness=0,width=46,height=37);mark.pack(side="left")
        mark.create_oval(11,6,37,31,outline="#75dcc1",width=2)
        mark.create_line(3,24,13,24,23,19,34,14,44,14,fill="#ffb77e",width=3,smooth=True)
        label(head,"BlackHoleSim",18,"#f1f6f2",DARK,True).pack(side="left",padx=(5,17))
        label(head,"Observatoire GRMHD",12,"#a7c4c4",DARK).pack(side="left")
        label(head,"CPU LOCAL   /   CUDA OFF",9,"#8ce2cb",DARK,True).pack(side="right")

        tools=tk.Frame(root,bg=PANEL,padx=17,pady=10); tools.pack(fill="x")
        label(tools,"Essai",10,bold=True).pack(side="left",padx=(0,8))
        self.preset=ttk.Combobox(tools,values=list(self.programs),state="readonly",width=37)
        default=next((k for k,v in self.programs.items() if v==["grmhd_s7_loop_smoke"]),ALL)
        self.preset.set(default);self.preset.pack(side="left")
        self.preset.bind("<<ComboboxSelected>>",lambda _:self.plan())
        self.run_btn=ttk.Button(tools,text="▶  Lancer",style="Run.TButton",command=self.launch)
        self.run_btn.pack(side="left",padx=(8,4))
        self.stop_btn=ttk.Button(tools,text="Arrêter",command=self.stop,state="disabled")
        self.stop_btn.pack(side="left")
        ttk.Button(tools,text="Guide des mesures",command=self.guide).pack(side="right")

        body=ttk.Panedwindow(root,orient="horizontal");body.pack(fill="both",expand=True,padx=12,pady=10)
        left=tk.Frame(body,bg=PANEL,padx=8,pady=10)
        right=tk.Frame(body,bg=BG,padx=9)
        body.add(left,weight=0);body.add(right,weight=1)
        label(left,"Campagne",14,bold=True).pack(fill="x",padx=4)
        self.campaign=label(left,"",9,MUTED);self.campaign.pack(fill="x",padx=4,pady=(1,8))
        self.jobs=ttk.Treeview(left,show="tree",selectmode="browse",height=14)
        self.jobs.column("#0",width=230,minwidth=155,stretch=True)
        self.jobs.pack(fill="both",expand=True)
        for tag,color in (("En cours",ACCENT),("Réussi","#20806e"),("Échec","#bb4135"),("Interrompu","#af672f")):
            self.jobs.tag_configure(tag,foreground=color)
        self.jobs.bind("<<TreeviewSelect>>",self.pick)
        self.context=label(left,"",9,MUTED,wraplength=222,justify="left")
        self.context.pack(fill="x",padx=4,pady=6)
        ttk.Checkbutton(left,text="Suivre le test actif",variable=self.follow,command=self.follow_active).pack(anchor="w",pady=(9,4))
        ttk.Button(left,text="Exporter le journal…",command=self.export).pack(fill="x")

        bar=tk.Frame(right,bg=BG);bar.pack(fill="x")
        self.title=label(bar,"",17,bg=BG,bold=True);self.title.pack(side="left")
        self.state=label(bar,"",10,ACCENT,BG,True);self.state.pack(side="right")
        self.info=label(right,"",10,MUTED,BG);self.info.pack(fill="x",pady=(2,6))
        self.progress=ttk.Progressbar(right,maximum=100);self.progress.pack(fill="x")
        self.tabs=ttk.Notebook(right);self.tabs.pack(fill="both",expand=True,pady=(9,0))
        live=tk.Frame(self.tabs,bg=PANEL,padx=12,pady=9)
        self.data_tab=ttk.Frame(self.tabs,padding=8)
        self.check_tab=ttk.Frame(self.tabs,padding=8)
        log_tab=ttk.Frame(self.tabs,padding=8)
        for page,title in ((live,"Évolution"),(self.data_tab,"Mesures"),(self.check_tab,"Contrôles"),(log_tab,"Journal")):
            self.tabs.add(page,text=title)
        self.tabs.bind("<<NotebookTabChanged>>",lambda _:self.refresh(True))
        ctrl=tk.Frame(live,bg=PANEL);ctrl.pack(fill="x",pady=(0,6))
        label(ctrl,"Courbes",12,bold=True).pack(side="left",padx=(0,10))
        self.metric=ttk.Combobox(ctrl,state="readonly",width=30);self.metric.pack(side="left",fill="x",expand=True)
        self.metric.bind("<<ComboboxSelected>>",self.choose_curve)
        self.axis=label(ctrl,"",9,MUTED);self.axis.pack(side="right",padx=5)
        self.trace=Trace(live);self.trace.pack(fill="both",expand=True)
        self.hint=label(live,"",9,MUTED);self.hint.pack(fill="x",pady=(3,7))
        bottom=tk.Frame(live,bg=PANEL);bottom.pack(fill="both",expand=True)
        bottom.columnconfigure(0,weight=4,uniform="low");bottom.columnconfigure(1,weight=6,uniform="low")
        bottom.rowconfigure(1,weight=1)
        self.layer=ttk.Combobox(bottom,values=["Carte · densité","Carte · corrections cumulées"],state="readonly")
        self.layer.current(0);self.layer.grid(row=0,column=0,sticky="ew",padx=(0,7),pady=(0,4))
        self.layer.bind("<<ComboboxSelected>>",lambda _:self.refresh(True))
        label(bottom,"Régions du tore",12,bold=True).grid(row=0,column=1,sticky="w")
        self.map=FieldMap(bottom,lambda text:self.scale.config(text=text or self.scale_text))
        self.map.grid(row=1,column=0,sticky="nsew",padx=(0,7))
        reg=ttk.Frame(bottom);reg.grid(row=1,column=1,sticky="nsew")
        self.regions=tree(reg,("Région","ρ moyen","Planchers","Répar."),(80,77,70,65))
        self.scale=label(bottom,"",8,MUTED);self.scale.grid(row=2,column=0,columnspan=2,sticky="w",pady=3)
        self.scale_text=""

        search=ttk.Frame(self.data_tab);search.pack(fill="x",pady=(0,5))
        label(search,"Filtrer les mesures").pack(side="left",padx=(0,6))
        self.query=tk.StringVar()
        ttk.Entry(search,textvariable=self.query).pack(side="left",fill="x",expand=True)
        self.query.trace_add("write",lambda *_:self.refresh(True))
        self.values=tree(self.data_tab,("Grandeur","Valeur","Zone ou contexte","Grille","Abscisse"),(200,90,130,70,80))
        self.values.bind("<Double-1>",self.plot_value)
        self.checks=tree(self.check_tab,("État","Contrôle ou critère"),(95,540))
        scroll=ttk.Scrollbar(log_tab);scroll.pack(side="right",fill="y")
        self.log=tk.Text(log_tab,bg=DARK,fg="#d6e7e6",font=("Consolas",9),wrap="word",
                         state="disabled",relief="flat",padx=9,pady=8,yscrollcommand=scroll.set)
        self.log.pack(fill="both",expand=True);scroll.configure(command=self.log.yview)
        self.footer=label(root,"",9,MUTED,BG);self.footer.pack(fill="x",padx=16,pady=(0,6))

    def plan(self):
        if self.worker: return
        keys=self.programs[self.preset.get()]
        self.records={k:Record() for k in keys}
        self.jobs.delete(*self.jobs.get_children())
        for k in keys: self.jobs.insert("","end",iid=k,text=self.job_text(k))
        self.group_log=[];self.active="";self.command=""
        self.start_time=self.end_time=None
        self.select(keys[0]);self.footer.config(text=f"Build CPU   ·   {self.build}")

    def job_text(self,k):
        return f"{STATUS[self.records[k].status]}   {NAMES.get(k,k)}"

    def select(self,key):
        self.selected=key
        self.jobs.selection_set(key);self.jobs.see(key)
        self.metric.set("");self.auto_curve=True;self.last_draw=None
        if key in EXTRA or key in ("grmhd_s7_loop_smoke","grmhd_s7_repair_control"):
            policy=("Énergie de réparation doublée" if "repair" in key or "heat" in key or "half" in key else
                    ("Plancher thermique divisé par 10" if key!="torus_192" else "Politique nominale"))
            detail=f"Kerr · a/M = 0,9375\nPic de pression initial à 12 M\n{policy}"
        elif "bondi" in key: detail="Schwarzschild · a = 0\nPoint sonique à 8 M\nRéférence transsonique de Michel"
        elif "mri_column" in key: detail="Colonne locale périodique\nCroissance attendue : 0,75 Ω\nContre-test en rotation rigide"
        else: detail=""
        self.context.config(text=detail)
        self.refresh(True)

    def pick(self,_):
        selection=self.jobs.selection()
        if selection and selection[0]!=self.selected:
            self.follow.set(False);self.select(selection[0])

    def follow_active(self):
        if self.follow.get() and self.active: self.select(self.active)

    def launch(self):
        if self.worker: return
        self.plan()
        self.start_time=time.monotonic()
        self.worker=Worker(self.build,self.tests,self.env,list(self.records),self.events)
        self.run_btn.configure(state="disabled");self.preset.configure(state="disabled");self.stop_btn.configure(state="normal")
        threading.Thread(target=self.worker.run,daemon=True).start()

    def stop(self):
        if self.worker:
            self.stop_btn.configure(state="disabled")
            threading.Thread(target=self.worker.stop,daemon=True).start()

    def close(self):
        if self.worker:
            self.closing=True;self.stop()
        else: self.root.destroy()

    def poll(self):
        for _ in range(1200):
            try: kind,k,value,now=self.events.get_nowait()
            except queue.Empty: break
            rec=self.records.get(k)
            if kind=="notice": self.group_log.append(value);self.footer.config(text=value)
            elif kind=="command": self.command=value;self.group_log.append(value)
            elif kind=="begin" and rec:
                rec.start=now;rec.status="En cours";self.active=k
                if self.follow.get(): self.select(k)
            elif kind=="line":
                if rec: rec.consume(value,now)
                else: self.group_log.append(value)
            elif kind=="end" and rec:
                rec.finish=now;rec.status=value;self.active=""
            elif kind=="error":
                self.group_log.append(value);self.footer.config(text=value)
                if rec: rec.status="Échec";rec.consume(value)
            elif kind=="exit":
                self.group_log.append(f"Code de sortie : {value}")
                self.footer.config(text=f"Code de sortie {value}   ·   {self.build}")
            elif kind=="done":
                self.end_time=now
                for r in self.records.values():
                    if r.status in ("En attente","En cours"):
                        r.status="Interrompu" if value and r.start else ("Échec" if r.start else "Non exécuté")
                        r.finish=now
                self.worker=None;self.active=""
                self.run_btn.configure(state="normal");self.stop_btn.configure(state="disabled")
                self.preset.configure(state="readonly")
                if self.closing:
                    self.root.destroy();return
            if kind in ("begin","end","done","error"):
                for key,r in self.records.items(): self.jobs.item(key,text=self.job_text(key),tags=(r.status,))
        self.refresh()
        self.root.after(100,self.poll)

    def refresh(self,force=False):
        if not self.selected or self.selected not in self.records: return
        rec=self.records[self.selected]
        done=sum(r.status=="Réussi" for r in self.records.values())
        failed=sum(r.status=="Échec" for r in self.records.values())
        elapsed=(self.end_time or time.monotonic())-self.start_time if self.start_time else 0
        self.campaign.config(text=f"{done}/{len(self.records)} réussis   ·   {failed} échec(s)   ·   {clock(elapsed)}")
        self.title.config(text=NAMES.get(self.selected,self.selected))
        self.state.config(text=rec.status,fg="#a33e32" if rec.status=="Échec" else ACCENT)
        stage=f"Grille {rec.grid}    ·    {number(rec.x)} / {number(rec.end)} {rec.axis}" if rec.grid else self.selected
        age=(rec.finish or time.monotonic())-rec.start if rec.start else 0
        if rec.status=="En cours" and rec.timing and rec.timing[0]<rec.x<rec.end:
            x0,t0=rec.timing
            eta=(time.monotonic()-t0)*(rec.end-rec.x)/(rec.x-x0)
            stage+=f"    ·    Reste sur cette grille ≈ {clock(eta)}"
        self.info.config(text=f"{stage}    ·    Temps écoulé {clock(age)}")
        self.progress["value"]=100*rec.x/rec.end if rec.end else (100 if rec.status=="Réussi" else 0)
        tab=self.tabs.index("current")
        stamp=(self.selected,rec.version,rec.status,tab)
        if not force and self.last_draw==stamp: return
        prev=self.last_draw;self.last_draw=stamp
        if tab==0: self.draw_live(rec)
        elif tab==1:
            self.values.delete(*self.values.get_children())
            self.value_keys={}
            for (grid,axis,key,region),v in rec.values.items():
                name=LABEL.get(key,key)
                if self.query.get().casefold() not in f"{name} {key} {region}".casefold(): continue
                row=self.values.insert("","end",values=(name,number(v),region,grid,axis))
                self.value_keys[row]=f"{name} · {grid or region}"
        elif tab==2:
            self.checks.delete(*self.checks.get_children())
            if "loop" in self.selected or "repair_control" in self.selected or self.selected in EXTRA:
                for key,zone,limit in (("mass_residual","Global",1e-10),("energy_residual","Global",1e-10),
                                      ("div","Global",1e-10),("paired_rho_L1","Cœur",.01),
                                      ("paired_p_L1","Cœur",.01),("paired_velocity_rms","Cœur",.001)):
                    v=rec.values.get((rec.grid,rec.axis,key,zone))
                    if v is not None:
                        state="Dans le seuil" if abs(v)<limit else "Seuil franchi"
                        rule=f"{zone} · {LABEL[key]}   |{number(v)}| < {number(limit)}"
                        self.checks.insert("","end",values=(state,rule))
                self.checks.insert("","end",values=("Critère final","Pilote apparié 48×32 à T/8 : zéro correction thermique dans le cœur"))
            for status,desc in rec.checks: self.checks.insert("","end",values=(status,desc))
            self.checks.insert("","end",values=(rec.status,"Verdict du processus de test"))
        elif tab==3:
            reset=force or not prev or prev[0]!=self.selected or prev[3]!=3
            self.log.configure(state="normal")
            at_end=reset or self.log.yview()[1]>.99
            if reset: self.log.delete("1.0","end");self.log_offset=0
            for line in rec.lines[self.log_offset:]:
                self.log.insert("end",("Carte reçue · "+line.split(" ",3)[1]+" × "+line.split(" ",3)[2]
                                       if line.startswith("@map ") else line)+"\n")
            self.log_offset=len(rec.lines)
            if at_end: self.log.see("end")
            self.log.configure(state="disabled")

    def draw_live(self,rec):
        choices={}
        for key,points in rec.series.items():
            if not points: continue
            grid,axis,metric,scope=key
            title=LABEL.get(metric,metric)
            group=f"{title} · {grid}" if grid else f"{title} · {scope}"
            choices.setdefault(group,[]).append(key)
        if rec.grid:
            curves=[k for k in rec.series if k[0]==rec.grid and k[2] in ("poloidal","toroidal")]
            if curves: choices={"Énergies magnétiques · "+rec.grid:curves,**choices}
            mode=[k for k in rec.series if k[0]==rec.grid and k[2] in ("mode_gain","analytic_gain")]
            if len(mode)==2: choices={"Mode MRI et prédiction · "+rec.grid:mode,**choices}
        current=self.metric.get()
        self.metric.configure(values=list(choices))
        if self.auto_curve and rec.grid:
            current=next((name for name,keys in choices.items() if keys[0][0]==rec.grid),"")
            self.metric.set(current)
        if current not in choices:
            current=next(iter(choices),"");self.metric.set(current)
        keys=choices.get(current,[])
        axis=keys[0][1] if keys else ""
        self.axis.config(text={"T":"Temps / orbite","M":"Temps [M]","Omega.t":"Temps Ωt","t":"Temps du solveur",
                               "publication":"Ordre de publication"}.get(axis,""))
        curve=[(LABEL.get(k[2],k[2]) if k[3]=="Global" else k[3],rec.series[k]) for k in keys]
        if len(keys)==2 and {k[2] for k in keys}=={"poloidal","toroidal"}:
            curve=[("Poloïdale" if k[2]=="poloidal" else "Toroïdale",rec.series[k]) for k in keys]
        if len(keys)==2 and {k[2] for k in keys}=={"mode_gain","analytic_gain"}:
            curve=[("Mesure" if k[2]=="mode_gain" else "Prédiction",rec.series[k]) for k in keys]
        self.trace.show(curve,axis)
        hint=LIMITS.get(keys[0][2],"") if keys else ""
        if keys:
            latest="   ·   ".join(f"{name}  {number(points[-1][1])}" for name,points in curve)
            self.hint.config(text=latest+("   ·   "+hint if hint else ""))
        else:
            self.hint.config(text="Lancer l’essai pour suivre les mesures publiées." if not rec.start else
                             "Les contrôles textuels et les tableaux figurent dans le journal.")
        which=self.layer.current()
        self.map.show(rec.map,which)
        self.scale_text=(("ρ de 10⁻⁶ à 1" if which==0 else "Planchers + réparations de 0 à 10⁴")+
                         "   ·   sombre → clair   ·   θ ↓   ·   échelle logarithmique") if rec.map else ""
        self.scale.config(text=self.scale_text)
        self.regions.delete(*self.regions.get_children())
        for zone in REGIONS.values():
            vals=[rec.values.get((rec.grid,rec.axis,k,zone)) for k in ("rho_mean","floors","repairs")]
            if any(v is not None for v in vals):
                self.regions.insert("","end",values=(zone,*[number(v) if v is not None else "—" for v in vals]))

    def choose_curve(self,_):
        self.auto_curve=False
        self.refresh(True)

    def plot_value(self,event):
        row=self.values.identify_row(event.y)
        if row in self.value_keys:
            self.auto_curve=False
            self.metric.set(self.value_keys[row])
            self.tabs.select(0)
            self.refresh(True)

    def export(self):
        path=filedialog.asksaveasfilename(defaultextension=".log",initialfile="blackholesim-campagne.log",
                                          filetypes=[("Journal","*.log"),("Texte","*.txt")])
        if not path:return
        try:
            with open(path,"w",encoding="utf-8") as out:
                out.write(f"BlackHoleSim · {self.build}\n"+"\n".join(self.group_log)+"\n")
                for key,r in self.records.items():
                    out.write(f"\n[{key}] {r.status}\n"+"\n".join(r.lines)+"\n")
        except OSError as exc:messagebox.showerror("Export",str(exc))

    def guide(self):
        win=tk.Toplevel(self.root);win.title("Guide des mesures");win.geometry("820x620")
        view=tk.Text(win,wrap="word",font=("Segoe UI",11),padx=16,pady=12)
        scroll=ttk.Scrollbar(win,command=view.yview);scroll.pack(side="right",fill="y")
        view.configure(yscrollcommand=scroll.set);view.pack(fill="both",expand=True)
        text=(ROOT/"docs"/"LECTURE_DES_MESURES_GRMHD.md").read_text(encoding="utf-8")
        view.insert("end",text.split("## Annexe A")[0]);view.configure(state="disabled")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build",type=Path,default=DEFAULT_BUILD)
    parser.add_argument("--run",metavar="TEST",help="Démarrer un test enregistré, un préréglage long ou 'all'.")
    args=parser.parse_args()
    root=tk.Tk()
    try:
        app=Observatory(root,args.build.resolve())
        if args.run:
            chosen=ALL if args.run=="all" else next((name for name,keys in app.programs.items()
                                                    if keys==[args.run]),None)
            if not chosen: raise ValueError(f"Essai inconnu : {args.run}")
            app.preset.set(chosen)
            root.after(200,app.launch)
    except (OSError,ValueError,subprocess.SubprocessError) as exc:
        messagebox.showerror("Ouverture de l’observatoire",
                             f"{exc}\n\nVérifiez le build CPU et CTest. Voir docs/OBSERVATOIRE.md.",parent=root)
        root.destroy();return 1
    root.mainloop()
    return 0


if __name__=="__main__":
    raise SystemExit(main())
