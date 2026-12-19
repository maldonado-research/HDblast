from pathlib import Path

begin = r'\noindent\begin{tikzpicture}[x=1pt,y=-1pt,inner sep=0pt,outer sep=0pt,font=\small\sffamily,>=stealth]'+'\n'
end = r'\end{tikzpicture}'
def point(x,y):
    return f'({x:.3f},{y:.3f})'
def label(x,y,text,col='grey',anchor='center',opt=''):
    return rf'\node[anchor={anchor},text={col}{opt}] at {point(x,y)} {{{text}}};'+'\n'
def line(x,y,xx,yy,opt='mist,line width=.55pt'):
    return rf'\draw[{opt}] {point(x,y)} -- {point(xx,yy)};'+'\n'
def dot(x,y,col='tide',r=3.4):
    return rf'\filldraw[fill={col},draw=white,line width=.8pt] {point(x,y)} circle[radius={r}pt];'+'\n'
def curve(x,y,col,extra=''):
    return rf'\draw[{col},line join=round,line width=1.65pt{extra}] '+' -- '.join(point(xi,yi) for xi,yi in zip(x,y))+';\n'
bold = r',font=\small\sffamily\bfseries'
