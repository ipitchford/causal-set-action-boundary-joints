"""Independent quadrature for translated walls with curved profiles, Section 4."""
import numpy as np
from numpy.polynomial.legendre import leggauss

def gauss(order,limit):
    nodes,weights=leggauss(order)
    return (nodes+1)*limit/2,weights*limit/2

def evaluate(density,order):
    u,wu=gauss(order,1.)
    r,wr=gauss(16,1.)
    def slope(z):
        return (1+z**2*(1-z)**2)**(-4)
    def averaged_slope(h):
        base=(1-h[:,None])*u[None,:]
        return slope(base[:,:,None]+h[:,None,None]*r[None,None,:])@wr
    # For 2*g_h(z), x=sqrt(density)*h. Beyond x=12 its exponential tail
    # is smaller than the displayed numerical precision.
    x,wx=gauss(order,min(np.sqrt(density),12))
    h=x/np.sqrt(density)
    avg=averaged_slope(h)
    positive=2*np.sqrt(density)*wx@((1-h)*x**2*((avg**2*np.exp(-x[:,None]**2*avg))@wu))
    # For g_h(z+width), subtract its leading integrand before multiplying
    # by density to avoid cancellation against the one-point term.
    width=2.
    z,wz=gauss(order,min(density*width,70))
    h=z/(density*width)
    shift=h[:,None]*averaged_slope(h)/width
    difference=np.expm1(np.log1p(-h[:,None])+2*np.log1p(shift)-z[:,None]*shift)
    negative=-density*width*wz@(np.exp(-z)*(difference@wu))
    leading=np.sqrt(density*np.pi)*(np.sqrt(slope(u))@wu)
    return np.sqrt(density)*(2*(positive+negative)-leading)

if __name__=="__main__":
    print("density scaled_residual_order_72 scaled_residual_order_90")
    for density in [100,1000,10000,100000,1000000,10000000]:
        print(density,evaluate(density,72),evaluate(density,90))
    print("Limit",-np.sqrt(np.pi)/70)
