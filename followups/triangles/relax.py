"""Independent continuous relaxation of two gates. Explicit Euler, no stage decoding."""
from itertools import product
import numpy as np

T = 2*np.pi
U = np.exp(1j*T/3)
TAG = np.exp(1j*T/6)  # constant port rotation to keep canonical arrows off cut


def emitted(z):
    return z/np.maximum(1e-100,abs(z))


def local(z,x,y):
    goal = np.empty_like(z)
    tracks = []
    for k,port in enumerate((x,y)):
        i = k*7
        phase = np.where(abs(port)>0,(np.angle(TAG*port)/T)%1.,0.)
        edge = np.roll(phase,-1,axis=1)-phase
        # At a transient zero use direction zero in turns. At an exact
        # half-turn difference choose cut 0. Neither case is a valid input.
        rot = np.exp(-1j*T*np.rint(edge)/3)
        goal[i] = U.conjugate()*rot[:,0]
        goal[i+1] = z[i]*rot[:,1]
        goal[i+2] = z[i+1]*rot[:,2]
        goal[i+3] = z[i+2]
        goal[i+4] = z[i+3]
        goal[i+5] = z[i+3]
        goal[i+6] = z[i+4]*z[i+5]
        tracks.append(np.stack((np.ones_like(z[0]),z[i+5],z[i+6]),axis=1))
    a,b = tracks
    p = np.angle(a*np.roll(a,1,axis=1).conj())/T
    q = np.angle(b*np.roll(b,1,axis=1).conj())/T
    good = 3*abs(p*np.angle(b)-q*np.angle(a))/T < .5
    left = abs(p)>=abs(q)
    direction = np.where(left,p,q)
    fast = np.where(left,a,b)
    w = emitted(np.where(direction<0,fast.conj(),fast))
    goal[14:] = np.where(good,w,-1.+0j).T
    return goal


def canonical(bit):
    return np.exp(1j*T*np.asarray(bit)[:,None]*np.arange(3)/3)


def simulate(subdivisions):
    rng = np.random.default_rng(17101)
    n = 32
    bits = np.tile(list(product(range(2),repeat=3)),(4,1)).T
    state = (rng.random((2,17,n))**.5)*np.exp(1j*T*rng.random((2,17,n)))
    state[:,:,0] = 0.
    rates = rng.uniform(1.,2.,state.shape)
    rates[:,:,0] = 1.
    history = []
    for frame in range(3):
        # Consecutive frames without any clearing. Glitch the state on
        # entry to the third frame by replacing selected cells.
        if frame == 2:
            state[:,1::3] = -1
        a,b,c = np.roll(bits,frame+2*frame*frame,axis=1)
        x,y,v = [canonical(u)*np.exp(1j*T*(rng.random((n,1))
                          +rng.uniform(-.06,.06,(n,3)))) for u in (a,b,c)]
        trace = []
        for j in range(1,40*subdivisions+1):
            # Both layers observe only old arrows.
            first = local(state[0],x,y)
            second = local(state[1],state[0,14:].T,v)
            state += (rates/subdivisions)*(np.stack((first,second))-state)
            if j%subdivisions==0:
                trace.append(state[:,14:].copy())
        # Inspect only after the entire trajectory has been computed.
        actual = np.array(trace)
        goal = np.array([canonical(1-a*b).T,canonical(1-(1-a*b)*c).T])
        delta = abs(actual-goal).max(axis=(2,3))
        assert np.max(delta[19:,0]) < .046 and delta[-1,1] < .046
        assert np.max(abs(state)) <= 1+1e-12
        assert np.min(abs(actual[-1]))>0.
        history.append(actual)
        print("dt 1/%d frame %d first@20 %.3g final@10 %.3g final@20 %.3g final@40 %.3g" %
              (subdivisions,frame,delta[19,0],delta[9,1],delta[19,1],delta[-1,1]))
    return np.stack(history)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    a,b,c = [simulate(n) for n in (8,16,32)]
    for x,y in ((a,b),(b,c)):
        diff = abs(x-y)
        print("refinement difference any logged time %.4g endpoints %.4g" %
              (np.max(diff),np.max(diff[:,-1])))
