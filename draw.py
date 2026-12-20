from profile import series,H,gamma
from pathlib import Path
import sys
f=Path(sys.argv[1]).open('x',encoding='ascii')
def out(a):print(a,file=f)
out(r'\begin{tikzpicture}[x=1cm,y=1cm,font=\footnotesize]')
for j,(y,lo,hi,places,ticks,source,color) in enumerate([
    (.01,.70,1.55,2,[.75,1,1.25,1.50],r'1/100','teal!75!black'),
    (.25,.991,1.014,3,[.995,1,1.005,1.01],r'1/4','violet!85!black')]):
    out(r'\begin{scope}[xshift='+str(7.6*j)+'cm]')
    width=5.9
    def h(t):return 3.3*(t-lo)/(hi-lo)
    for v in ticks:
        style=r'black!50,densely dashed' if v==1 else 'black!14'
        out(r'\draw['+style+f'] (0,{h(v):.5f}) -- ({width},{h(v):.5f});')
        out(r'\node[left] at (0,'+str(h(v))+') {$'+f'{v:.{places}f}'+'$};')
    out(r'\draw (0,3.3) -- (0,0) -- ('+str(width)+',0);')
    for u in [0,.25,.5,.75,1]:
        out(r'\draw ('+str(u*width)+',0) -- ++(0,-.06) node[below] {$'+f'{u:g}'+'$};')
    out(r'\node at ('+str(width/2)+',3.62) {$y='+source+'$};')
    out(r'\node at ('+str(width/2)+',-.69) {$u$};')
    out(r'\draw[line width=.9pt,line join=round,'+color+'] plot coordinates {')
    for x,t in series(y):out(f'({width*x:.7f},{h(t):.7f})')
    out('};')
    out(r'\end{scope}')
out(r'\end{tikzpicture}')
f.close()
