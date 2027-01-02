"""Generate a self-contained timing figure from the five-site calculation."""
import sys
from ring_one_time import evaluate


def series():
    cut = 3.33154499895
    times = [i/20 for i in range(201)]
    a,b = (list(evaluate(5,s,times)) for s in (0,1))
    data = [(t,1e6*(y-x)) for t,x,y in zip(times,a,b)]
    data.insert(67,(cut,0))
    return data


def figure(data):
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="554" viewBox="0 0 1080 554" font-family="Arial,Helvetica,sans-serif" role="img" aria-labelledby="title desc">',
             '<title id="title">When does the second rule leave one survivor more often?</title>',
             '<desc id="desc">On the five-site ring, the chance difference per million is minus 14.67 at time 2, crosses zero near 3.331545, and reaches plus 12.51 at time 8.</desc>',
             '<rect width="1080" height="554" rx="24" fill="#0c1b30"/>']
    def label(x,y,s,size=21,color="#b9cee3",anchor="start",weight=400):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{color}" font-size="{size}" font-weight="{weight}">{s}</text>')
    def line(x,y,x1,y1,color="#28415b",width=1.5,extra=""):
        parts.append(f'<path d="M{x} {y}L{x1} {y1}" stroke="{color}" stroke-width="{width}" {extra}/>')
    ink,amber,cyan = "#f2f6fa","#ffbf75","#73e2d1"
    label(42,49,"One survivor by the deadline",34,ink,weight=700)
    label(43,85,"Expected difference per million launches  ·  second rule minus first",23)
    label(1031,47,"FIVE SITES",17,cyan,"end",700)
    for val in (-20,-10,0,10,20):
        y = 292-8*val
        line(103,y,1023,y,"#7c98b3" if val==0 else "#29425c",2 if val==0 else 1)
        label(82,y+7,("+" if val>0 else "")+str(val).replace("-","−"),20,anchor="end")
    for t in range(11):
        x = 103+92*t
        line(x,452,x,460,"#87a2be")
        label(x,485,str(t),20,anchor="middle")
    label(563,528,"Deadline in mean hop times",22,ink,"middle")
    def point(t,v):
        return f"{103+92*t:.2f} {292-8*v:.2f}"
    for group,color in ((data[:68],amber),(data[67:],cyan)):
        path = "M"+"L".join(point(t,v) for t,v in group)
        last = point(group[-1][0],0)
        parts.append(f'<path d="{path}L{last}Z" fill="{color}" fill-opacity=".11"/>')
        parts.append(f'<path d="{path}" stroke="{color}" stroke-width="4.5" stroke-linejoin="round" fill="none"/>')
    cx = round(103+92*data[67][0],2)
    line(cx,182,cx,452,"#a5b9cc",1.5,'stroke-dasharray="5 6"')
    label(cx,159,"Equal near 3.331545",22,ink,"middle",700)
    label(330,432,"−14.67",23,amber,"start",700)
    label(839,168,"+12.51",23,cyan,"middle",700)
    for i,color in ((40,amber),(67,ink),(161,cyan)):
        t,v = data[i]
        parts.append(f'<circle cx="{103+92*t:.2f}" cy="{292-8*v:.2f}" r="6.5" fill="{color}" stroke="#0c1b30" stroke-width="2"/>')
    return "\n".join(parts+["</svg>"])


if __name__=="__main__":
    d = series()
    if sys.argv[1:]==["--svg"]:
        print(figure(d))
    else:
        print("samples, marked values",len(d)-1,[(t,round(y,4)) for t,y in d if t in (2,8)])
