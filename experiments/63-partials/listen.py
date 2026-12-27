"""Write the checked major-third demonstration to one explicit new WAV path."""
import argparse
from io import BytesIO
from pathlib import Path
import wave

import numpy as np

from partials import PICKUP, modes

RATE=44100
NOTE=3*RATE
GAP=RATE//2
FADE=RATE//20


def tone(fundamental,t):
    k,a,f=modes(fundamental,0,12)
    return (a*np.sin(np.pi*k*PICKUP))[:,None]*np.cos(2*np.pi*np.outer(f,t))


def render():
    t=np.arange(NOTE)/RATE
    a=tone(220.,t)
    b=tone(275.,t)
    c=tone(220*2**(1/3),t)
    # Last two examples isolate and equalize just the selected partials.
    pairs=[(a+b).sum(axis=0),(a+c).sum(axis=0)]
    for upper in (b,c):
        pairs.append(a[4]/a[4,0]+upper[3]/upper[3,0])
    ramp=.5-.5*np.cos(np.pi*np.linspace(0,1,FADE))
    audio=np.zeros(4*NOTE+3*GAP)
    for j,pair in enumerate(pairs):
        pair[:FADE]*=ramp
        pair[-FADE:]*=ramp[::-1]
        first=j*(NOTE+GAP)
        audio[first:first+NOTE]=pair/np.sqrt(np.mean(pair**2))
    audio*=.45/np.max(abs(audio))
    samples=np.rint(32767*audio).astype("<i2")
    data=BytesIO()
    with wave.open(data,"wb") as out:
        out.setparams((1,2,RATE,len(samples),"NONE","not compressed"))
        out.writeframes(samples.tobytes())
    return data.getvalue()


def validate(blob):
    with wave.open(BytesIO(blob),"rb") as f:
        assert f.getnchannels()==1 and f.getframerate()==44100 and f.getsampwidth()==2
        assert f.getnframes()==int(13.5*RATE)
        data=np.frombuffer(f.readframes(f.getnframes()),dtype="<i2").astype(float)/32767
    assert .449<np.max(abs(data))<.451
    rms=[]
    detuned=880*2**(4/12)-1100
    for j in range(4):
        start=j*(NOTE+GAP)
        segment=data[start:start+NOTE]
        assert segment[0]==segment[-1]==0
        assert not np.any(data[start+NOTE:start+NOTE+GAP])
        rms.append(np.sqrt(np.mean(segment**2)))
        y=segment[2*FADE:-2*FADE]
        t=np.arange(len(y))/RATE
        window=np.hanning(len(y))
        def amplitude(hz):
            return 2*abs((y*window*np.exp(-2j*np.pi*hz*t)).sum())/window.sum()
        if j<2:
            assert amplitude(220)>.02 and amplitude(275 if j==0 else 220*2**(4/12))>.02
            assert amplitude(1100)>.0001
            assert (amplitude(1100+detuned)>.0001)==(j==1)
        else:
            # Recover pulses per second independently from squared PCM samples.
            assert amplitude(1100)>.02 and amplitude(220)<1e-5
            assert (amplitude(1100+detuned)>.02)==(j==3)
            power=y*y
            mean=(power*window).sum()/window.sum()
            n=2**20
            spectrum=2*abs(np.fft.rfft(window*(power-mean),n=n))/(mean*window.sum())
            band=np.arange(int(1*n/RATE),int(20*n/RATE))
            peak=band[np.argmax(spectrum[band])]
            if j==2:
                assert spectrum[peak]<.001
            else:
                assert .99<spectrum[peak]<1.01 and abs(peak*RATE/n-detuned)<.03
    assert np.ptp(rms)<1e-5


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O to retain verification")
    blob=render()
    validate(blob)
    with args.output.open("xb") as file:
        file.write(blob)
    print("Checked and wrote 13.5 s of mono 44.1 kHz PCM16 to",args.output)
