"""Typeset the manuscript as searchable, paginated PDF with inline figures."""
import re
from matplotlib.figure import Figure
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.font_manager import FontProperties
import matplotlib.image as mpimg


def build(root,proofs=None):
    reports = root/'reports'
    blocks = (reports/'MANUSCRIPT.md').read_text(encoding='utf8').strip().split('\n\n')
    ink,blue,muted = '#162d42','#00657c','#506778'
    width,height = 595,842
    left,right,top,bottom = 61,54,70,62
    with PdfPages(reports/'MANUSCRIPT.pdf',metadata={'Title':blocks[0].lstrip('# '),'Author':'SPACECLONES'}) as pdf:
        page = 0
        def start():
            nonlocal page
            page += 1
            f = Figure(figsize=(width/72,height/72),dpi=72)
            FigureCanvasAgg(f)
            f.text(left/width,1-39/height,'S P A C E C L O N E S',color=blue,weight='bold',size=9)
            f.text(1-right/width,1-39/height,'INDEPENDENT BENCHMARK     /     RESEARCH DRAFT',color=muted,size=8,ha='right')
            f.add_artist(plt_line(left/width,1-right/width,1-49/height,f))
            f.text(left/width,31/height,'Analysis executed by an autonomous AI agent  ·  Pending human review',size=8,color=muted)
            f.text(1-right/width,31/height,str(page),size=9,color=blue,ha='right')
            return f,top
        def plt_line(x1,x2,y,f):
            from matplotlib.lines import Line2D
            return Line2D([x1,x2],[y,y],color='#9ab9c1',lw=.8,transform=f.transFigure)
        def finish():
            if proofs is not None:
                proofs.mkdir(exist_ok=True,parents=True)
                fig.savefig(proofs/f'page-{page:02d}.png',dpi=90)
            pdf.savefig(fig,dpi=240)
        def advance():
            finish()
            fig.clear()
            return start()
        fig,y = start()
        for i,block in enumerate(blocks):
            if block.startswith('!['):
                image = mpimg.imread(reports/block.split('](')[1][:-1])
                w = width-left-right
                h = min(565,w*image.shape[0]/image.shape[1])
                w = h*image.shape[1]/image.shape[0]
                if y+h+128>height-bottom:
                    fig,y = advance()
                ax=fig.add_axes([(width-w)/2/width,1-(y+h)/height,w/width,h/height])
                ax.imshow(image,interpolation='lanczos')
                ax.axis('off')
                y += h+10
                continue
            heading = block.startswith('#')
            cap = block.startswith(('**Figure','**Extended '))
            size = 21 if block.startswith('# ') else 16 if block.startswith('## ') else 12 if heading else 9 if cap else 10.5
            text = re.sub(r'\[([^]]+)\]\([^)]+\)',r'\1',block.lstrip('# ')).replace('*','')
            font = FontProperties(family='DejaVu Sans' if heading or cap else 'DejaVu Serif',
                                    size=size,weight='bold' if heading else 'normal')
            renderer = fig.canvas.get_renderer()
            lines,line = [],''
            for word in text.split():
                proposed = (line+' '+word).strip()
                if line and renderer.get_text_width_height_descent(proposed,font,False)[0] > width-left-right-6:
                    lines.append(line)
                    line=word
                else:
                    line=proposed
            lines.append(line)
            leading = size*1.39
            if heading:
                y+=6
            reserve = 60 if heading else 0
            if heading and i+1<len(blocks):
                following = blocks[i+1]
                reserve = min(300,max(reserve,15*(len(following)//78+2)))
                if following.startswith('#'):
                    reserve += 60
                if block.startswith('## ') and block!='## Abstract':
                    reserve = max(reserve,165)
            if block in ['## Methods','## References'] and y>top+95:
                fig,y = advance()
            if y+len(lines)*leading+reserve>height-bottom:
                fig,y = advance()
            for line in lines:
                if y+leading>height-bottom:
                    fig,y=advance()
                fig.text(left/width,1-y/height,line,va='top',fontproperties=font,
                         color=blue if heading and size<20 else muted if cap else ink,parse_math=False)
                y+=leading
            y+=10
        finish()
