"""High-precision diagnostics for the identities used in both directions."""
from mpmath import mp as m
m.dps=65
tol=m.mpf("1e-48")
P=lambda z:3*z**6-4*z**3+5*z+2
for X in [m.mpf(-2),m.mpf(3)]:
    for z in [m.mpc('0.7','0.27'),m.mpc('-0.3','-0.07'),m.mpf(6)]:
        # s=sin^2(theta) regularizes the beta weight.
        def integrate(f):
            return m.quad(lambda t:2*m.cos(t)**2*f(X*m.sin(t)**2)/(z-X*m.sin(t)**2),
                          [0,m.pi/6,m.pi/3,m.pi/2])
        value=P(z)-X/m.pi*integrate(lambda q:P(z)-P(q))
        err=value-P(z)*m.sqrt(1-X/z)
        assert abs(err-X/m.pi*integrate(P))<tol
        assert abs(err+X/m.pi*integrate(P))>m.mpf("1e-9")
        # Directly retain the polynomial part of the Laurent series at infinity.
        coefficients=[2,5,0,-4,0,0,3]
        direct=sum(a*sum(m.binomial(m.mpf('.5'),i)*(-X)**i*z**(k-i)
                         for i in range(k+1)) for k,a in enumerate(coefficients))
        assert abs(value-direct)<tol
print("Six divided-difference integrals match Laurent truncation and signed residuals.")
d=m.mpf(1)/16
rho=lambda x:1/(1+m.exp(-x/d))
dens=lambda x:rho(x)*(1-rho(x))/d
for u in [m.mpf(1)/20,m.mpf(1)/4,m.mpf(3)/4]:
    direct=m.quad(lambda s:rho(u-s*s),[0,m.sqrt(u),1,2,m.inf])
    expected=m.quad(lambda y:2*y*y*dens(u-y*y),[0,m.sqrt(u),1,2,m.inf])
    split=m.quad(lambda v:rho(v)/m.sqrt(u-v),[-m.inf,0])/2
    split+=m.sqrt(u)*m.quad(lambda t:rho(u*(1-t*t)),[0,1])
    assert abs(direct-expected)<tol and abs(direct-split)<tol
print("Three logistic averages match the defining integral and its continuation.")
# Check E by differentiating the entire first-channel expression in a different variable.
# Q(t)=(1-t)^j, A*Q = beta(j+1,1/2) (1-t)^(j+1/2).
e=lambda v:d*m.log1p(m.exp(-v/d))
for j in (0,4,9):
    beta=m.beta(j+1,m.mpf('.5'))
    B=lambda v:beta*(1-v)**j
    def EBprime(v):
        return m.diff(lambda t:e(t)*B(t),v)
    for u in [m.mpf(0),m.mpf(1)/5,m.mpf(7)/8]:
        # Direct derivative and t=1-(1-u)cos^2(theta).
        def integrand(theta):
            t=1-(1-u)*m.cos(theta)**2
            return (e(t)*B(t)-2*(1-t)*EBprime(t))/m.pi
        direct=m.quad(integrand,[0,m.pi/4,m.pi/2])
        # Alternative via (A*J)' with J(1)=0, scaling t=u+(1-u)s.
        def integrated(z):
            return 2*beta*(1-z)**(j+1)*m.quad(
                lambda t:e(z+(1-z)*m.sin(t)**2)*m.cos(t)**(2*j+2),[0,m.pi/2])
        other=-m.diff(integrated,u)/m.pi
        assert abs(direct-other)<tol
print("Nine smooth Abel correction tests match differentiation after integration.")
