"""Third, independent integer certificate for alpha=99/100.
Use direct Taylor term fractions (not recurrence-rounded), Machin proof of pi,
coarser 16384 monotone rectangles and rational Bernoulli exponential bounds.
No imported research code, no floating point."""
from math import factorial
from fractions import Fraction as Q
S=10**22
PI=31415926535897932384626
N=16384
# Machin identity and alternating remainders.
def atan_interval(n):
    z=sum(((-1)**k*Q(1,(2*k+1)*n**(2*k+1)) for k in range(40)),Q(0))
    return z,z+Q(1,81*n**81)
l,h=atan_interval(5); ll,hh=atan_interval(239)
assert Q(PI,S)<16*l-4*hh<16*h-4*ll<Q(PI+1,S)
# enclosure of sin at exact rational multiple of pi, q in [0,1].
def sine(j):
    x=PI*j//(100*N)
    # true argument in [x/S,(x+2)/S]. Lipschitz error <=2/S.
    # Direct Taylor term fractions. Last degree 37, alternating remainder.
    terms=[S*x**(2*k+1)//(S**(2*k+1)*factorial(2*k+1)) for k in range(19)]
    z=sum(((-1)**k)*a for k,a in enumerate(terms))
    # 19 floors (<19/S) and tail <1/S (proved with x<4).
    return z-22,z+22
assert Q(4**39,factorial(39))<Q(1,S)
def ceil(a,b):return (a+b-1)//b
def expneg(num,den,hi):
    # Evaluate bound on exp(-num/den) using (1+u/m)^(-m) above,
    # (1-u/m)^m below. Fixed-point rounding outward at every squaring.
    m=1<<34
    if hi:
        z=ceil(S*m*den,m*den+num)
        for k in range(34):z=ceil(z*z,S)
    else:
        z=max(0,S*(m*den-num)//(m*den))
        for k in range(34):z=z*z//S
    return z
sums=[[0,S] for _ in range(3)]
for j in range(1,N):
    a0,a1=sine(99*j); b0,b1=sine(j); c0,c1=sine(100*j)
    assert min(a0,b0,c0)>0
    for i,y in enumerate((101,106,111)):
        sums[i][0]+=expneg((100*a1)**99*b1,(y*c0)**99*c0,False)
        sums[i][1]+=expneg((100*a0)**99*b0,(y*c1)**99*c1,True)
# Compare CDF at sample points with Cauchy CDF at rational thresholds.
# To prove H1>1.357, H2<2.826, H3>4.307.
for i,cut in enumerate((1357,2826,4307)):
    v=Q(1000,cut)
    low=sum(((-1)**k*v**(2*k+1)/ (2*k+1) for k in range(100)),Q(0))
    high=low+v**201/201
    cauchyL=1-high*Q(S,PI)
    cauchyH=1-low*Q(S,PI+1)
    lo,hi=Q(sums[i][0],N*S),Q(sums[i][1],N*S)
    assert lo>cauchyH if i!=1 else hi<cauchyL
    print(i, "CDF rational bounds times 10^6:", lo*10**6//1,ceil((hi*10**6).numerator,(hi*10**6).denominator))
assert 1357+4307>2*2826
print("PASS: H(1.01)>1.357, H(1.06)<2.826, H(1.11)>4.307")
