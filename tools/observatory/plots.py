"""Small offline Tk plots for solver samples and the meridional grid."""
import math
from tkinter import Canvas, PhotoImage

from measurements import number

INK = "#112730"
GRID = "#344a52"
FAINT = "#adc1c3"
LINES = ("#6ce5c6", "#ffba74", "#8fbaff", "#f2e7a6")


class Trace(Canvas):
    def __init__(self, parent):
        super().__init__(parent, bg=INK, highlightthickness=0, height=190)
        self.curves, self.axis = [], ""
        self.bind("<Configure>", lambda _: self.paint())
        self.bind("<Motion>", self.inspect)
        self.bind("<Leave>", lambda _: self.delete("cursor"))

    def show(self, curves, axis):
        self.curves, self.axis = curves, axis
        self.paint()

    def paint(self):
        self.delete("all")
        w, h = self.winfo_width(), self.winfo_height()
        if w<50 or h<50:
            return
        if not self.curves:
            self.create_text(w/2,h/2,text="The curve will appear at the first measurement.",
                             fill=FAINT, font=("Segoe UI",10))
            return
        points = [p for _, series in self.curves for p in series]
        xmin,xmax = min(x for x,_ in points),max(x for x,_ in points)
        ymin,ymax = min(y for _,y in points),max(y for _,y in points)
        if xmax==xmin: xmax=xmin+1
        if ymax==ymin:
            pad=abs(ymin)*.08 or 1
            ymin,ymax=ymin-pad,ymax+pad
        left,right,top,bottom=78,w-20,20,h-52
        if right<=left or bottom<=top: return
        self.bounds=(xmin,xmax,left,right)
        for i in range(4):
            y=top+(bottom-top)*i/3
            self.create_line(left,y,right,y,fill=GRID,dash=(3,5))
            self.create_text(left-8,y,anchor="e",text=number(ymax-(ymax-ymin)*i/3),fill=FAINT,font=("Consolas",8))
        for i in range(5):
            x=left+(right-left)*i/4
            self.create_text(x,bottom+12,text=number(xmin+(xmax-xmin)*i/4),fill=FAINT,font=("Consolas",8),
                             anchor="w" if i==0 else ("e" if i==4 else "center"))
        labelx=left
        for i,(name, series) in enumerate(self.curves):
            color=LINES[i%len(LINES)]
            coords=[(left+(x-xmin)/(xmax-xmin)*(right-left),
                     bottom-(y-ymin)/(ymax-ymin)*(bottom-top)) for x,y in series]
            if len(coords)>1: self.create_line(coords,fill=color,width=2)
            x,y=coords[-1]
            self.create_oval(x-3,y-3,x+3,y+3,fill=color,outline="")
            self.create_line(labelx,h-12,labelx+12,h-12,fill=color,width=3)
            tag=self.create_text(labelx+18,h-12,anchor="w",text=name[:32],fill=FAINT,font=("Segoe UI",8))
            labelx=self.bbox(tag)[2]+12

    def inspect(self,event):
        self.delete("cursor")
        if not self.curves or not hasattr(self,"bounds"): return
        xmin,xmax,left,right=self.bounds
        if not left<=event.x<=right: return
        x=xmin+(event.x-left)/(right-left)*(xmax-xmin)
        labels=[]
        for name,series in self.curves:
            t,y=min(series,key=lambda p:abs(p[0]-x))
            labels.append(f"{name[:20]}  {number(y)}")
        self.create_line(event.x,12,event.x,self.winfo_height()-52,fill=FAINT,dash=(2,4),tags="cursor")
        self.create_text(event.x,3,text=f"{number(t)} {self.axis}   "+"   ".join(labels),
                         anchor="ne" if event.x>(right+left)/2 else "nw",fill="white",
                         font=("Segoe UI",8),tags="cursor")


class FieldMap(Canvas):
    def __init__(self,parent,readout):
        super().__init__(parent,bg=INK,highlightthickness=0,height=160)
        self.data=None
        self.which=0
        self.readout=readout
        self.bounds=None
        self.bind("<Configure>",lambda _:self.paint())
        self.bind("<Motion>",self.inspect)
        self.bind("<Leave>",lambda _:self.readout(""))

    def show(self,data,which):
        self.data,self.which=data,which
        self.paint()

    def paint(self):
        self.delete("all")
        self.bounds=None
        w,h=self.winfo_width(),self.winfo_height()
        if not self.data or w<80 or h<60:
            self.create_text(w/2,h/2,text="Map available for the magnetised torus.",fill=FAINT)
            return
        nr,nt,pairs=self.data
        left,top,right,bottom=42,12,w-15,h-29
        # Fixed logarithmic colour scales permit comparison between snapshots.
        stops=((21,36,53),(38,76,105),(34,135,143),(107,200,151),(255,214,128))
        def color(v):
            scale=(math.log10(max(1e-6,v))+6)/6 if self.which==0 else math.log10(1+v)/4
            idx=max(0.,min(1.,scale))*4
            i=min(3,int(idx)); f=idx-i
            return "#%02x%02x%02x"%tuple(round(a+(b-a)*f) for a,b in zip(stops[i],stops[i+1]))
        img=PhotoImage(master=self,width=nr,height=nt)
        img.put(" ".join("{"+" ".join(color(pairs[j*nr+i][self.which]) for i in range(nr))+"}"
                         for j in range(nt)))
        # Fill the available panel by replicating sample pixels.
        zx=max(1,(right-left)//nr); zy=max(1,(bottom-top)//nt)
        self.photo=img.zoom(zx,zy)
        width,height=nr*zx,nt*zy
        left+=(right-left-width)//2; top+=(bottom-top-height)//2
        self.bounds=left,top,zx,zy
        self.create_image(left,top,image=self.photo,anchor="nw")
        for j,label in ((0,"0"),(.5,"π/2"),(1,"π")):
            self.create_text(left-5,top+j*height,text=label,anchor="e",fill=FAINT,font=("Consolas",8))
        self.create_text(left,top+height+11,anchor="w",text="1,2 M",fill=FAINT,font=("Consolas",8))
        self.create_text(left+width,top+height+11,anchor="e",text="44 M",fill=FAINT,font=("Consolas",8))
        self.create_text(left+width/2,top+height+11,text="Radius →",fill=FAINT,font=("Segoe UI",8))

    def inspect(self,event):
        if not self.bounds or not self.data: return
        nr,nt,pairs=self.data
        left,top,zx,zy=self.bounds
        i,j=(event.x-left)//zx,(event.y-top)//zy
        if 0<=i<nr and 0<=j<nt:
            rho,count=pairs[j*nr+i]
            self.readout(f"Sample ({i+1}, {j+1})   ·   ρ = {number(rho)}   ·   cumulative corrections = {int(count)}")
        else: self.readout("")
