"""Optional floating-point replay by integration in radius and three-component Bloch evolution."""
from mpmath import mp
mp.dps=58
V=mp.mpf(1)/8
def test(b):
  b=mp.mpf(b)
  B=1+V
  step=(4/b**4)/(B+mp.sqrt(V*(2+V)+8/b**4-1/b**2))
  def time(a):
    r=V+step*(b/a)**4
    return 1/(a*a*mp.sqrt(r*(r+2)-1/a**2))
  t=mp.quad(time,[b,6])
  g=mp.matrix([[-1,1,-2],[1,-1,2],[4,-4,-2]])
  f=mp.expm(t*g)*mp.matrix([1,0,0])
  return f[1]*step*(b/6)**4
b=mp.findroot(lambda b:mp.diff(test,b), ('2.24','2.28'),tol=mp.mpf('1e-33'))
p=test(b)
r=test('2.265')/test(4)
print(b,p,r,sep='\n')
assert mp.mpf('2.26522182557')<b<mp.mpf('2.26522182559')
assert mp.mpf('0.001074636593724281')<p<mp.mpf('0.001074636593724282')
assert mp.mpf('2.46695320258')<r<mp.mpf('2.46695320260')
