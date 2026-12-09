# First-order finite-size prediction: tail level shifted by (1/2)log(pi n t/2)/beta (local CLT prefactor, parity lattice)
import math
def pred(n,K,z=1.,b=2.,a=6.,nt=400,ny=800,Y=12.):
    s=0.
    for i in range(nt):
        t=(i+.5)/nt; c=math.log(math.pi*n*t/2)/(2*b*K)
        for j in range(ny):
            y=-Y+(j+.5)*2*Y/ny
            s+=(1+(z+y*y/(2*t))/b+c)**(-a)*(2*Y/ny)/nt
    return s/2
I=math.sqrt(4)/3*math.exp(math.lgamma(.5)+math.lgamma(5.5)-math.lgamma(6))*1.5**(-5.5)
# observed: exact sums (data/exactsum.out, code/exactsum.cpp) for K<=50, midpoint quadrature (data/const2.out) for K>=100
# lin: linearised prediction I - c*(log n + log(pi/2) - 2/3)/K with c=(2*alpha-1)*I/(4*(beta+z))
c=(2*6-1)*I/(4*(2+1))
for K,obs in [(5.0396842,0.025240),(8,0.028843),(12.699208,0.033216),(20.158737,0.037644),(50,0.045040),(100,0.049025),(200,0.051599),(400,0.053217)]:
    n=round(K**3); p=pred(n,K); lin=I-c*(math.log(n)+math.log(math.pi/2)-2/3)/K
    print(f"K={K:.4g} n={n} observed={obs:.6f} first-order-pred={p:.6f} rel.diff={100*(p-obs)/obs:+.3f}% linearised={lin:.6f} I={I:.6f}")
