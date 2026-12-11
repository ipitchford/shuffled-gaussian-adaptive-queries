"""One-epoch zero-out refinement. For details see Appendix B of the manuscript."""
from math import factorial
from finite import Interval as I, Phi, exp, log, call, clip, bennett, require, E, D

# 1/sqrt(2*pi) < .399
def upper(T,s,t,H,alpha,z,G,reverse,lam=E):
    m=T-1
    v,w=(s/2,s) if reverse else (s,s/2)
    a=alpha/H
    x=m*(lam*(1-t)-1)+1
    require((x-z-H).lo>0 and H.lo>1 and a.lo>0 and z.lo>0 and t.lo>0 and t.hi<1,'guards')
    p,d,var=clip(v,H)
    # Capped moment generating function evaluated with a geometric remainder.
    n=54
    require(alpha.hi<n+1,'series ratio')
    U=1+a*(1-d)
    r=log(H)/v
    for j in range(2,n+1):
        moment=exp(I(j*(j-1)//2)*v**2)*Phi(r-(I(j)-I('.5'))*v)+p*H**j
        term=moment*a**j/factorial(j)
        U+=term if j<n else term/(1-alpha/(n+1))
    u=log(U)-a
    def cost(b,y):
        return exp(b*u-a*y)/(E*a)
    y=x-z
    density=I('.399')*exp(-(log(y)/v+v/2)**2/2)/(v*y)
    curvature=density*((m-1)*var+((m-1)*d)**2)/2
    positive=cost(m,x-1)/m+call(v,x)+curvature+p*cost(m-1,z)+(m-1)*p*d
    _,d2,v2=clip(w,G)
    return (positive+bennett(m,v2,t-d2,1-d2))/(1-t)


cases=[
(1000,'1.438',('.12','840','10','.34','6'),('.39','134','4','.38','867')),
(10000,'1.117',('.053','5200','9.1','.43','2158'),('.215','2800','10','.22','799')),
(100000,'.931',('.022','51500','9.5','.466','3657'),('.143','12350','14.8','.09','715')),
(1000000,'.806',('.009','508500','9.7','.447','348'),('.178','229000','8.8','.201','4603')),
]
if __name__=='__main__':
    print('One fresh epoch. Zero-out adjacency. Unit radius and epsilon 1.')
    for T,value,forward,reverse in cases:
        for rev,params in enumerate((forward,reverse)):
            t,H,alpha,ratio,G=map(I,params)
            bound=upper(T,2/I(value),t,H,alpha,ratio*(T-1),G,rev)
            print('T',T,'sigma',value,'direction',('forward','reverse')[rev],
                  'upper expression',bound.display(16))
            require(bound.hi<D('1e-6'),'target exceeded')
