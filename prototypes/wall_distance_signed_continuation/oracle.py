"""Measure model consistency on the actual native initial/analytic cube fields."""
import argparse
import numpy as np
from picard import SignedAD, residual

def main(n,prefix):
    p=SignedAD(n,prefix)
    ids=np.arange(n**3)
    x=np.stack((ids%n,ids//n%n,ids//(n*n)),axis=1)*p.h-.5
    exact=np.linalg.norm(np.maximum(np.maximum(-x,x-1),0),axis=1)/p.h
    if np.max(np.abs(exact[p.kind!=0]-p.q[p.kind!=0]))>1e-11:
        raise ValueError("fixed data differs from analytic cube")
    exact[p.kind!=0]=p.q[p.kind!=0]
    for label,q in [("initial",p.q),("analytic",exact)]:
        print(f"N={n} field={label} relative_l2={np.linalg.norm(q-exact)/np.linalg.norm(exact):.12g}")
        for direction in ("signed","face"):
            for diffusion in ("constant","distance"):
                r=np.max(np.abs(residual(p,q,direction,diffusion,.1)))
                print(f"  {direction} {diffusion} residual_inf={r:.12g}")

if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("n",type=int)
    a.add_argument("prefix")
    args=a.parse_args()
    main(args.n,args.prefix)
