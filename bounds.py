"""Exact monitoring bounds for a point-sampled Lipschitz mass flow."""
from fractions import Fraction as F


def sweep(times, values, speed, cap=None):
    a=list(values)
    if cap is not None:
        a=[min(x,cap) for x in a]
    for i in range(1,len(a)):
        a[i]=min(a[i],a[i-1]+speed*(times[i]-times[i-1]))
    for i in range(len(a)-2,-1,-1):
        a[i]=min(a[i],a[i+1]+speed*(times[i+1]-times[i]))
    return a


def area(times, upper, speed, cap):
    total=F(0)
    for i,(a,b) in enumerate(zip(upper,upper[1:])):
        dt=times[i+1]-times[i]
        extra=F(0)
        if speed:
            peak=(a+b+speed*dt)/2
            extra=(peak-a)*(peak-b)/speed
            if cap is not None and peak>cap:
                extra-=(peak-cap)**2/speed
        total+=(a+b)*dt/2+extra
    return total


def mass_bounds(samples, speed, cap=None):
    rows=[tuple(F(str(v)) for v in row) for row in samples]
    if len(rows)<2:
        raise ValueError("provide both endpoint samples")
    times,lo,hi=zip(*rows)
    k=F(str(speed))
    c=None if cap is None else F(str(cap))
    if (times[0]!=0 or any(a>=b for a,b in zip(times,times[1:]))
        or any(a<0 or a>b for a,b in zip(lo,hi)) or k<0 or (c is not None and c<0)):
        raise ValueError("invalid sample intervals, times, or physical bounds")
    upper=sweep(times,hi,k,c)
    if any(u<l for u,l in zip(upper,lo)):
        raise ValueError("incompatible samples and physical bounds")
    neg_lower=sweep(times,[-x for x in lo],k,F(0))
    return -area(times,neg_lower,k,F(0)),area(times,upper,k,c)


if __name__=="__main__":
    for label,times in [("even",range(0,25,6)),("clustered",[0,1,2,3,24]),
                        ("denser",range(0,25,3))]:
        l,u=mass_bounds([(t,0,".1") for t in times],".4")
        print(f"{label}: [{float(l):.3f}, {float(u):.3f}] kg")
