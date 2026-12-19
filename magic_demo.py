import numpy as np
from magicLAT import magicLAT

V = np.array([[x,y,0.] for y in range(5) for x in range(5)],dtype=float)
F = np.array([face for y in range(4) for x in range(4)
              for k in [5*y+x] for face in [[k,k+1,k+6],[k,k+6,k+5]]])
x,y = V[:,:2].T
boundary = (x==0)|(x==4)|(y==0)|(y==4)
idx = np.flatnonzero(boundary).tolist()
print('shape and counts', V.shape, F.shape, len(idx), (~boundary).sum())
def test(actual,threshold=50):
    out = magicLAT(V,F,idx,V[idx],actual[idx],edgeThreshold=threshold)
    out = np.asarray(out).ravel()
    assert out.size == len(V) and np.isfinite(out).all()
    assert np.array_equal(out[idx],actual[idx])
    print('true',actual[~boundary], 'estimated',out[~boundary].round(4))
    print('heldout MAE', np.abs(out[~boundary]-actual[~boundary]).mean())
    return out
plane=test(2*x+3*y)
reverse=test(20-2*x-3*y)
assert plane[6] < plane[12] < plane[18] and reverse[6] > reverse[12] > reverse[18]
step=np.where(x<3, -40., 40.)
test(step)
test(step, 100)
bump=2*x+3*y+np.where((x==2)&(y==2), 30., 0.)
with_bump=test(bump)
assert np.array_equal(plane, with_bump)
