"""Fixed-coordinate diagram drawn from the actual stationary solver. PNG to stdout."""
import io
import sys
import numpy as np
from PIL import Image,ImageFont,ImageDraw
from fused import gate
from model import TAU
from trials import alt
from fused_trials import ray


def render():
    S=3
    W,H=1152,816
    bg='#fafaf6'
    ink='#142f38'
    gray='#53666e'
    mid='#bac6c4'
    teal='#086862'
    amber='#bf451b'
    im=Image.new('RGB',(W*S,H*S),bg)
    d=ImageDraw.Draw(im)
    def label(x,y,msg,n=18,c=ink,bold=False,anchor='lm'):
        font=ImageFont.truetype(sys.argv[2 if bold else 1],n*S)
        box=d.textbbox((S*x,S*y),msg,font=font,anchor=anchor)
        assert 0<box[0]<box[2]<im.width and 0<box[1]<box[3]<im.height
        d.text((S*x,S*y),msg,font=font,anchor=anchor,fill=c)
    def point(z):
        return (round(z.real*S),round(z.imag*S))
    def dot(z,r,c,outline=None,lw=1):
        d.ellipse((point(z-r*(1+1j)),point(z+r*(1+1j))),fill=c,outline=outline,width=round(S*lw))
    def line(a,b,c,w=1):
        d.line((point(a),point(b)),fill=c,width=round(w*S))
    label(40,43,'How one moving arrow changes the answer',34,ink,True)
    label(41,89,'Each dot is the tip of an arrow. Follow the triangle in order. A turn around the black cross means 1.',20,gray)
    for pos,color,s in ((48,ink,'Fixed tips'),(225,amber,'Moving tip'),(405,teal,'Path around zero')):
        dot(pos+130j,6,color)
        label(pos+16,130,s,17,color,True)
    label(1111,130,'Same input mixer in both rows',18,gray,False,'rm')
    centers=[355,664,973]
    for x,s in zip(centers,['Input 00','Input 01 or 10','Input 11']):
        label(x,186,s,21,ink,True,'mm')
    for row,(ref,name) in enumerate([(5/12,'NAND'),(1/3,'NOR')]):
        y=332+295*row
        line(39+(y-118)*1j,1112+(y-118)*1j,mid,1)
        label(40,y-36,name,29,ink,True)
        label(41,y+4,str(round(ref*360))+'° reference',18,gray)
        label(41,y+35,'Same rule',17,gray)
        for x,(a,b) in zip(centers,[(0,0),(0,1),(1,1)]):
            o=x+1j*y
            z=gate(alt([a],3),alt([b],3),ref=np.exp(1j*TAU*ref))[0]
            bit=int(ray(z))
            assert bit==(1-a*b if row==0 else int(a+b==0))
            color=teal if bit else gray
            p=o+100*z.conj()
            dot(o,100,None,mid,1.2)
            if bit:
                d.polygon([point(q) for q in p],fill='#e1efea')
            for v,w in zip(p,np.roll(p,-1)):
                line(v,w,color,2.8)
                at=.42*v+.58*w
                t=(w-v)/abs(v-w)
                d.polygon([point(at+t*7),point(at+t*(-6+5j)),point(at+t*(-6-5j))],fill=color)
            for i,q in enumerate(p):
                dot(q,8,amber if i==1 else ink,bg,1.5)
            line(o-6,o+6,ink,2.2)
            line(o-6j,o+6j,ink,2.2)
            label(x,y+135,'1 turn' if bit else '0 turns',21,color,True,'mm')
    return _png(im.resize((W,H),Image.Resampling.LANCZOS))


def _png(im):
    buf=io.BytesIO()
    im.save(buf,format='PNG')
    return buf.getvalue()


if __name__=='__main__':
    if len(sys.argv) != 3:
        sys.exit('Usage: python3 -B diagram.py REGULAR.ttf BOLD.ttf > output.png')
    sys.stdout.buffer.write(render())
